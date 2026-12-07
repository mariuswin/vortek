//! The 3D view: the geometry drawn with wgpu into a texture of its own,
//! which egui shows as an image. Drag to turn, right- or middle-drag to
//! move, scroll to zoom, click to pick a part, double-click to fit.

use eframe::egui;
use eframe::egui_wgpu::{RenderState, wgpu};
use glam::{Mat4, Vec3, Vec4Swizzles};
use wgpu::util::DeviceExt;

use crate::scene::Scene;

const MSAA: u32 = 4;
pub const MAX_PARTS: usize = 256;
const COLOR: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;
/// The same bytes, as egui reads them.
const SHOWN: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8Unorm;
const DEPTH: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;

const SHADER: &str = r#"
struct Uniforms {
    view_proj: mat4x4<f32>,
    eye: vec4<f32>,
    colors: array<vec4<f32>, 256>,
};
@group(0) @binding(0) var<uniform> u: Uniforms;

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) normal: vec3<f32>,
    @location(1) world: vec3<f32>,
    @location(2) @interpolate(flat) part: u32,
};

@vertex
fn vs(@location(0) pos: vec3<f32>, @location(1) normal: vec3<f32>, @location(2) part: u32) -> VsOut {
    var o: VsOut;
    o.clip = u.view_proj * vec4<f32>(pos, 1.0);
    o.normal = normal;
    o.world = pos;
    o.part = part;
    return o;
}

@fragment
fn fs(i: VsOut, @builtin(front_facing) front: bool) -> @location(0) vec4<f32> {
    // Alpha says how the part is drawn: 1 whole, 0.5 only its far side
    // (an enclosure, cut away), 0 not at all.
    let c = u.colors[min(i.part, 255u)];
    if (c.a < 0.25 || (c.a < 0.75 && front)) {
        discard;
    }
    // A light at the eye: every face the camera sees is lit, front or back.
    let n = normalize(i.normal);
    let v = normalize(u.eye.xyz - i.world);
    let lambert = abs(dot(n, v));
    let base = c.rgb;
    let rim = pow(1.0 - lambert, 4.0) * 0.12;
    return vec4<f32>(base * (0.28 + 0.72 * lambert) + vec3<f32>(rim), 1.0);
}

@vertex
fn vs_line(@location(0) pos: vec3<f32>) -> @builtin(position) vec4<f32> {
    return u.view_proj * vec4<f32>(pos, 1.0);
}

@fragment
fn fs_line() -> @location(0) vec4<f32> {
    return vec4<f32>(0.42, 0.47, 0.55, 1.0);
}
"#;

/// An orbit camera round a target, z up.
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub target: Vec3,
    pub distance: f32,
    pub yaw: f32,
    pub pitch: f32,
    pub fov: f32,
}

impl Camera {
    pub fn fit(scene: &Scene) -> Camera {
        let fov = 35f32.to_radians();
        Camera {
            target: scene.centre(),
            distance: scene.radius() / (0.5 * fov).tan() * 1.15,
            yaw: -2.2,
            pitch: 0.45,
            fov,
        }
    }

    pub fn eye(&self) -> Vec3 {
        let (cp, sp) = (self.pitch.cos(), self.pitch.sin());
        self.target + self.distance * Vec3::new(cp * self.yaw.cos(), cp * self.yaw.sin(), sp)
    }

    pub fn view_proj(&self, aspect: f32, extent: f32) -> Mat4 {
        let near = (self.distance - 2.0 * extent).max(self.distance * 1e-3);
        let far = self.distance + 4.0 * extent;
        // wgpu's clip space: depth from 0 to 1, y up, as in Direct3D.
        glam::camera::rh::proj::directx::perspective(self.fov, aspect.max(1e-3), near, far)
            * glam::camera::rh::view::look_at_mat4(self.eye(), self.target, Vec3::Z)
    }
}

struct Target {
    size: [u32; 2],
    msaa: wgpu::TextureView,
    _resolve: wgpu::Texture,
    resolve_view: wgpu::TextureView,
    depth: wgpu::TextureView,
}

/// What the user did in the view this frame.
#[derive(Default)]
pub struct Interaction {
    /// A click: on a part, or on nothing (`Some(None)`).
    pub clicked: Option<Option<usize>>,
    pub hovered: Option<usize>,
}

pub struct Viewport {
    pipeline: wgpu::RenderPipeline,
    lines: wgpu::RenderPipeline,
    uniforms: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    mesh: Option<(wgpu::Buffer, u32)>,
    box_lines: Option<(wgpu::Buffer, u32)>,
    target: Option<Target>,
    texture: Option<egui::TextureId>,
    pub camera: Option<Camera>,
    /// Background, linear RGB.
    pub background: [f64; 3],
}

fn floats_to_bytes(f: &[f32]) -> Vec<u8> {
    f.iter().flat_map(|x| x.to_le_bytes()).collect()
}

impl Viewport {
    pub fn new(rs: &RenderState) -> Viewport {
        let device = &rs.device;
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("vortek viewport"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let uniforms = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("viewport uniforms"),
            size: (16 + 4 + 4 * MAX_PARTS as u64) * 4,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: None,
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });
        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &layout,
            entries: &[wgpu::BindGroupEntry { binding: 0, resource: uniforms.as_entire_binding() }],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[&layout],
            push_constant_ranges: &[],
        });
        let depth = |write: bool| wgpu::DepthStencilState {
            format: DEPTH,
            depth_write_enabled: write,
            depth_compare: wgpu::CompareFunction::LessEqual,
            stencil: Default::default(),
            bias: Default::default(),
        };
        let make = |vs: &str, fs: &str, buffers: &[wgpu::VertexBufferLayout], topology: wgpu::PrimitiveTopology| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(vs),
                layout: Some(&pipeline_layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(vs),
                    buffers,
                    compilation_options: Default::default(),
                },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fs),
                    targets: &[Some(wgpu::ColorTargetState {
                        format: COLOR,
                        blend: None,
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                    compilation_options: Default::default(),
                }),
                primitive: wgpu::PrimitiveState { topology, cull_mode: None, ..Default::default() },
                depth_stencil: Some(depth(topology == wgpu::PrimitiveTopology::TriangleList)),
                multisample: wgpu::MultisampleState { count: MSAA, ..Default::default() },
                multiview: None,
                cache: None,
            })
        };
        let tri_layout = wgpu::VertexBufferLayout {
            array_stride: 28,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Uint32],
        };
        let line_layout = wgpu::VertexBufferLayout {
            array_stride: 12,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3],
        };
        Viewport {
            pipeline: make("vs", "fs", &[tri_layout], wgpu::PrimitiveTopology::TriangleList),
            lines: make("vs_line", "fs_line", &[line_layout], wgpu::PrimitiveTopology::LineList),
            uniforms,
            bind_group,
            mesh: None,
            box_lines: None,
            target: None,
            texture: None,
            camera: None,
            // sRGB (30, 33, 40), as linear.
            // The window's background (28, 28, 30), in linear light.
            background: [0.0116, 0.0116, 0.0130],
        }
    }

    /// Uploads the scene's triangles (once per scene).
    pub fn set_scene(&mut self, rs: &RenderState, scene: &Scene) {
        let mut data: Vec<u8> = Vec::with_capacity(scene.corners.len() * 3 * 28);
        for (tri, &part) in scene.corners.iter().zip(&scene.part) {
            let n = (tri[1] - tri[0]).cross(tri[2] - tri[0]).normalize_or_zero();
            for c in tri {
                data.extend(floats_to_bytes(&[c.x, c.y, c.z, n.x, n.y, n.z]));
                data.extend(part.min(MAX_PARTS as u32 - 1).to_le_bytes());
            }
        }
        let buffer = rs.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("scene"),
            contents: &data,
            usage: wgpu::BufferUsages::VERTEX,
        });
        self.mesh = Some((buffer, (scene.corners.len() * 3) as u32));
        self.box_lines = scene.domain_box.map(|(lo, hi)| {
            let c = |i: usize| {
                [
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                ]
            };
            let edges =
                [(0, 1), (2, 3), (4, 5), (6, 7), (0, 2), (1, 3), (4, 6), (5, 7), (0, 4), (1, 5), (2, 6), (3, 7)];
            let pts: Vec<f32> = edges.iter().flat_map(|&(a, b)| c(a).into_iter().chain(c(b))).collect();
            let buffer = rs.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("box"),
                contents: &floats_to_bytes(&pts),
                usage: wgpu::BufferUsages::VERTEX,
            });
            (buffer, 24)
        });
        self.camera = Some(Camera::fit(scene));
    }

    fn ensure_target(&mut self, rs: &RenderState, size: [u32; 2]) {
        if self.target.as_ref().is_some_and(|t| t.size == size) {
            return;
        }
        let device = &rs.device;
        let tex = |label, samples, format, usage, view_formats: &[wgpu::TextureFormat]| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d { width: size[0], height: size[1], depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: samples,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage,
                view_formats,
            })
        };
        let msaa = tex("viewport msaa", MSAA, COLOR, wgpu::TextureUsages::RENDER_ATTACHMENT, &[]);
        // Rendered into as sRGB (the shader works in linear light), read by
        // egui as the plain bytes: its shader expects textures that are not
        // sRGB-aware, and would otherwise decode them a second time, too dark.
        let resolve = tex(
            "viewport",
            1,
            COLOR,
            wgpu::TextureUsages::RENDER_ATTACHMENT
                | wgpu::TextureUsages::TEXTURE_BINDING
                | wgpu::TextureUsages::COPY_SRC,
            &[SHOWN],
        );
        let depth = tex("viewport depth", MSAA, DEPTH, wgpu::TextureUsages::RENDER_ATTACHMENT, &[]);
        let resolve_view = resolve.create_view(&Default::default());
        let shown = resolve.create_view(&wgpu::TextureViewDescriptor { format: Some(SHOWN), ..Default::default() });
        let mut renderer = rs.renderer.write();
        match self.texture {
            Some(id) => renderer.update_egui_texture_from_wgpu_texture(device, &shown, wgpu::FilterMode::Linear, id),
            None => self.texture = Some(renderer.register_native_texture(device, &shown, wgpu::FilterMode::Linear)),
        }
        self.target = Some(Target {
            size,
            msaa: msaa.create_view(&Default::default()),
            _resolve: resolve,
            resolve_view,
            depth: depth.create_view(&Default::default()),
        });
    }

    fn render(&mut self, rs: &RenderState, scene: &Scene, colors: &[[f32; 4]]) {
        let (Some(t), Some(cam)) = (&self.target, self.camera) else { return };
        let aspect = t.size[0] as f32 / t.size[1] as f32;
        let mut u: Vec<f32> = cam.view_proj(aspect, scene.extent()).to_cols_array().to_vec();
        let eye = cam.eye();
        u.extend([eye.x, eye.y, eye.z, 1.0]);
        for i in 0..MAX_PARTS {
            let c = colors.get(i).copied().unwrap_or([0.6, 0.6, 0.6, 1.0]);
            u.extend(c);
        }
        rs.queue.write_buffer(&self.uniforms, 0, &floats_to_bytes(&u));
        let mut encoder = rs.device.create_command_encoder(&Default::default());
        {
            let [r, g, b] = self.background;
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("viewport"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &t.msaa,
                    depth_slice: None,
                    resolve_target: Some(&t.resolve_view),
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color { r, g, b, a: 1.0 }),
                        store: wgpu::StoreOp::Discard,
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &t.depth,
                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(1.0), store: wgpu::StoreOp::Discard }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
            });
            pass.set_bind_group(0, &self.bind_group, &[]);
            if let Some((buf, n)) = &self.mesh {
                pass.set_pipeline(&self.pipeline);
                pass.set_vertex_buffer(0, buf.slice(..));
                pass.draw(0..*n, 0..1);
            }
            if let Some((buf, n)) = &self.box_lines {
                pass.set_pipeline(&self.lines);
                pass.set_vertex_buffer(0, buf.slice(..));
                pass.draw(0..*n, 0..1);
            }
        }
        rs.queue.submit([encoder.finish()]);
    }

    /// Draws the view into the rest of `ui` and handles the mouse.
    /// `colors`: linear RGB of each part, and how it is drawn in alpha (1
    /// whole, 0.5 far side only, 0 hidden).
    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        rs: &RenderState,
        scene: &Scene,
        colors: &[[f32; 4]],
        show: &[crate::scene::Show],
    ) -> Interaction {
        let mut out = Interaction::default();
        let rect = ui.available_rect_before_wrap();
        let ppp = ui.ctx().pixels_per_point();
        let size = [((rect.width() * ppp) as u32).max(1), ((rect.height() * ppp) as u32).max(1)];
        let response = ui.allocate_rect(rect, egui::Sense::click_and_drag());
        if self.camera.is_none() {
            self.camera = Some(Camera::fit(scene));
        }
        // Camera.
        if let Some(cam) = &mut self.camera {
            let d = response.drag_delta();
            if response.dragged_by(egui::PointerButton::Primary) {
                cam.yaw -= d.x * 0.008;
                cam.pitch = (cam.pitch + d.y * 0.008).clamp(-1.55, 1.55);
            } else if response.dragged_by(egui::PointerButton::Secondary)
                || response.dragged_by(egui::PointerButton::Middle)
            {
                let fwd = (cam.target - cam.eye()).normalize();
                let right = fwd.cross(Vec3::Z).normalize_or_zero();
                let up = right.cross(fwd);
                let per_pixel = 2.0 * cam.distance * (0.5 * cam.fov).tan() / rect.height();
                cam.target += (-d.x * right + d.y * up) * per_pixel;
            }
            if response.hovered() {
                let scroll = ui.input(|i| i.smooth_scroll_delta.y);
                if scroll != 0.0 {
                    cam.distance *= (-scroll * 0.0015).exp();
                }
            }
            if response.double_clicked() {
                *cam = Camera::fit(scene);
            }
        }
        // Picking.
        let ray = |pos: egui::Pos2| {
            let cam = self.camera?;
            let ndc = glam::Vec2::new(
                (pos.x - rect.left()) / rect.width() * 2.0 - 1.0,
                1.0 - (pos.y - rect.top()) / rect.height() * 2.0,
            );
            let inv = cam.view_proj(rect.width() / rect.height(), scene.extent()).inverse();
            let near = inv * glam::Vec4::new(ndc.x, ndc.y, 0.0, 1.0);
            let far = inv * glam::Vec4::new(ndc.x, ndc.y, 1.0, 1.0);
            let (a, b) = (near.xyz() / near.w, far.xyz() / far.w);
            Some((a, (b - a).normalize()))
        };
        if response.clicked() {
            out.clicked = Some(
                response.interact_pointer_pos().and_then(ray).and_then(|(o, d)| scene.pick(o, d, show)).map(|(p, _)| p),
            );
        }
        if let Some(pos) = response.hover_pos()
            && !response.dragged()
        {
            out.hovered = ray(pos).and_then(|(o, d)| scene.pick(o, d, show)).map(|(p, _)| p);
        }

        self.ensure_target(rs, size);
        self.render(rs, scene, colors);
        if let Some(id) = self.texture {
            ui.painter().image(
                id,
                rect,
                egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
                egui::Color32::WHITE,
            );
        }
        out
    }
}
