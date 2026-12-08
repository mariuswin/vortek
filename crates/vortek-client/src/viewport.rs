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
    // The key light's direction (towards it), world space.
    key: vec4<f32>,
    // Distances from the eye at which the scene starts and ends.
    depth: vec4<f32>,
    // What a cut removes: where dot(xyz, p) + w > 0 (nothing when zero).
    clip: vec4<f32>,
    colors: array<vec4<f32>, 256>,
};

fn clipped(p: vec3<f32>) -> bool {
    return dot(u.clip.xyz, p) + u.clip.w > 0.0;
}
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
    if (c.a < 0.25 || (c.a < 0.75 && front) || clipped(i.world)) {
        discard;
    }
    // Lit as a surface facing the eye, whichever way the triangle is wound.
    let v = normalize(u.eye.xyz - i.world);
    var n = normalize(i.normal);
    if (dot(n, v) < 0.0) {
        n = -n;
    }
    return vec4<f32>(shade(c.rgb, n, v, i.world), 1.0);
}

// A key light from above and to the left of the eye, a sky above and the
// ground below: the eye takes light to come from above, so it can tell the
// inside of a box from its outside, which a light at the eye cannot.
fn shade(base: vec3<f32>, n: vec3<f32>, v: vec3<f32>, world: vec3<f32>) -> vec3<f32> {
    let l = u.key.xyz;
    let diffuse = max(dot(n, l), 0.0);
    let fill = max(dot(n, normalize(v - l)), 0.0);
    let sky = mix(0.16, 0.34, 0.5 + 0.5 * n.z);
    let h = normalize(l + v);
    let spec = pow(max(dot(n, h), 0.0), 48.0) * 0.18;
    let lit = base * (sky + 0.62 * diffuse + 0.14 * fill) + vec3<f32>(spec);
    // Farther is a little darker, nearer stands out.
    let d = clamp((distance(u.eye.xyz, world) - u.depth.x) / max(u.depth.y - u.depth.x, 1e-6), 0.0, 1.0);
    return lit * (1.0 - 0.3 * d);
}

struct EdgeOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) world: vec3<f32>,
};

fn edge_out(pos: vec3<f32>, n1: vec3<f32>, n2: vec3<f32>, part: u32) -> EdgeOut {
    var o: EdgeOut;
    let a = u.colors[min(part, 255u)].a;
    let to_eye = u.eye.xyz - pos;
    let far_side = dot(n1, to_eye) < 0.0 || dot(n2, to_eye) < 0.0;
    o.world = pos;
    if (a < 0.25 || (a < 0.75 && !far_side)) {
        o.clip = vec4<f32>(2.0, 2.0, 2.0, 1.0);
        return o;
    }
    o.clip = u.view_proj * vec4<f32>(pos, 1.0);
    return o;
}

// An edge worth seeing: a crease, a border, where parts meet. Drawn where
// its part is: not at all for a hidden part, and for one cut away only
// where a face of the far side, the side shown, meets it.
@vertex
fn vs_edge(@location(0) pos: vec3<f32>, @location(1) n1: vec3<f32>, @location(2) n2: vec3<f32>, @location(3) part: u32) -> EdgeOut {
    return edge_out(pos, n1, n2, part);
}

// The mesh's face edges: the normal of one face they bound, packed.
@vertex
fn vs_mesh_edge(@location(0) pos: vec3<f32>, @location(1) n: vec4<f32>, @location(2) part: u32) -> EdgeOut {
    return edge_out(pos, n.xyz, n.xyz, part);
}

@fragment
fn fs_edge(i: EdgeOut) -> @location(0) vec4<f32> {
    if (clipped(i.world)) {
        discard;
    }
    return vec4<f32>(0.008, 0.008, 0.010, 1.0);
}

// A cut: cells flat in their colour, outlined.
struct CutOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) color: vec4<f32>,
};

@vertex
fn vs_cut(@location(0) pos: vec3<f32>, @location(1) color: vec4<f32>) -> CutOut {
    var o: CutOut;
    o.clip = u.view_proj * vec4<f32>(pos, 1.0);
    o.color = color;
    return o;
}

@fragment
fn fs_cut(i: CutOut) -> @location(0) vec4<f32> {
    return vec4<f32>(i.color.rgb, 1.0);
}

// Mesh lines are see-through: crisp when the cells are large on screen,
// a darker tint rather than black where there are more lines than pixels.
@fragment
fn fs_cut_line() -> @location(0) vec4<f32> {
    return vec4<f32>(0.006, 0.006, 0.008, 0.6);
}

@fragment
fn fs_mesh_edge(i: EdgeOut) -> @location(0) vec4<f32> {
    if (clipped(i.world)) {
        discard;
    }
    return vec4<f32>(0.006, 0.006, 0.008, 0.4);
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

/// A vertex buffer of `bytes`, `stride` to a vertex; none when empty.
fn upload(rs: &RenderState, label: &str, bytes: &[u8], stride: usize) -> Option<(wgpu::Buffer, u32)> {
    (!bytes.is_empty()).then(|| {
        let buffer = rs.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some(label),
            contents: bytes,
            usage: wgpu::BufferUsages::VERTEX,
        });
        (buffer, (bytes.len() / stride) as u32)
    })
}

/// How far along the view the box from `lo` to `hi` lies, from the eye at
/// `eye` looking along `forward`: the nearest and farthest of its corners.
fn depth_span(eye: Vec3, forward: Vec3, lo: Vec3, hi: Vec3) -> (f32, f32) {
    let mut span = (f32::INFINITY, f32::NEG_INFINITY);
    for i in 0..8 {
        let c = Vec3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        );
        let d = (c - eye).dot(forward);
        span = (span.0.min(d), span.1.max(d));
    }
    span
}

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

    /// Near and far plane: a margin round the scene's box, and a near
    /// plane close to the eye when the eye is inside the box.
    pub fn depth_range(&self, scene: &Scene) -> (f32, f32) {
        let eye = self.eye();
        let forward = (self.target - eye).normalize_or_zero();
        let (lo, hi) = match scene.domain_box {
            Some((a, b)) => (a.min(scene.min), b.max(scene.max)),
            None => (scene.min, scene.max),
        };
        let (dmin, dmax) = depth_span(eye, forward, lo, hi);
        let pad = 0.02 * (hi - lo).length().max(1e-6);
        let far = (dmax + pad).max(1e-6);
        let near = (dmin - pad).max(far * 1e-5);
        (near, far)
    }

    pub fn eye(&self) -> Vec3 {
        let (cp, sp) = (self.pitch.cos(), self.pitch.sin());
        self.target + self.distance * Vec3::new(cp * self.yaw.cos(), cp * self.yaw.sin(), sp)
    }

    /// Projection and view. The depth range is what the scene's box spans
    /// in front of the eye, wherever the camera was turned, moved or
    /// zoomed to, so nothing of it is cut off by the near or far plane.
    pub fn view_proj(&self, aspect: f32, scene: &Scene) -> Mat4 {
        let (near, far) = self.depth_range(scene);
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
    edge_pipeline: wgpu::RenderPipeline,
    mesh_edge_pipeline: wgpu::RenderPipeline,
    cut_pipeline: wgpu::RenderPipeline,
    cut_line_pipeline: wgpu::RenderPipeline,
    uniforms: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    mesh: Option<(wgpu::Buffer, u32)>,
    /// The scene's feature edges.
    edges: Option<(wgpu::Buffer, u32)>,
    box_lines: Option<(wgpu::Buffer, u32)>,
    /// The mesh's boundary faces and their edges, and a cut through its
    /// cells: filled, and outlined.
    mesh_faces: Option<(wgpu::Buffer, u32)>,
    mesh_edges: Option<(wgpu::Buffer, u32)>,
    cut_faces: Option<(wgpu::Buffer, u32)>,
    cut_edges: Option<(wgpu::Buffer, u32)>,
    /// Draw the mesh's boundary rather than the geometry.
    pub mesh_mode: bool,
    /// The cut, by axis and position: the side of it towards the eye is
    /// left out.
    pub clip: Option<(usize, f32)>,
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
            size: (16 + 4 + 4 + 4 + 4 + 4 * MAX_PARTS as u64) * 4,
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
        // Triangles pushed back a little, so that edges lying on them win.
        let depth = |write: bool| wgpu::DepthStencilState {
            format: DEPTH,
            depth_write_enabled: write,
            depth_compare: wgpu::CompareFunction::LessEqual,
            stencil: Default::default(),
            bias: if write {
                wgpu::DepthBiasState { constant: 2, slope_scale: 1.5, clamp: 0.0 }
            } else {
                Default::default()
            },
        };
        let make = |vs: &str,
                    fs: &str,
                    buffers: &[wgpu::VertexBufferLayout],
                    topology: wgpu::PrimitiveTopology,
                    blend: Option<wgpu::BlendState>| {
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
                        blend,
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
        let mesh_edge_layout = wgpu::VertexBufferLayout {
            array_stride: 20,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Snorm8x4, 2 => Uint32],
        };
        let cut_layout = wgpu::VertexBufferLayout {
            array_stride: 16,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Unorm8x4],
        };
        let edge_layout = wgpu::VertexBufferLayout {
            array_stride: 40,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Float32x3, 3 => Uint32],
        };
        Viewport {
            pipeline: make("vs", "fs", &[tri_layout], wgpu::PrimitiveTopology::TriangleList, None),
            lines: make(
                "vs_line",
                "fs_line",
                std::slice::from_ref(&line_layout),
                wgpu::PrimitiveTopology::LineList,
                None,
            ),
            edge_pipeline: make("vs_edge", "fs_edge", &[edge_layout], wgpu::PrimitiveTopology::LineList, None),
            mesh_edge_pipeline: make(
                "vs_mesh_edge",
                "fs_mesh_edge",
                &[mesh_edge_layout],
                wgpu::PrimitiveTopology::LineList,
                Some(wgpu::BlendState::ALPHA_BLENDING),
            ),
            cut_pipeline: make("vs_cut", "fs_cut", &[cut_layout], wgpu::PrimitiveTopology::TriangleList, None),
            cut_line_pipeline: make(
                "vs_line",
                "fs_cut_line",
                std::slice::from_ref(&line_layout),
                wgpu::PrimitiveTopology::LineList,
                Some(wgpu::BlendState::ALPHA_BLENDING),
            ),
            uniforms,
            bind_group,
            mesh: None,
            edges: None,
            box_lines: None,
            mesh_faces: None,
            mesh_edges: None,
            cut_faces: None,
            cut_edges: None,
            mesh_mode: false,
            clip: None,
            target: None,
            texture: None,
            camera: None,
            // The window's background (28, 28, 30), in linear light.
            background: [0.0116, 0.0116, 0.0130],
        }
    }

    /// Uploads the mesh's boundary: its faces as fans round their centres,
    /// shaded flat, and their edges, each once.
    pub fn set_mesh(&mut self, rs: &RenderState, m: &vortek_protocol::MeshSurface) {
        let p = |i: u32| Vec3::from_array(m.points[i as usize]);
        let (mut faces, mut edges) = (Vec::new(), Vec::new());
        let mut seen = std::collections::HashSet::new();
        for (f, w) in m.face_start.windows(2).enumerate() {
            let ids = &m.face_points[w[0] as usize..w[1] as usize];
            if ids.len() < 3 {
                continue;
            }
            let part = m.face_patch[f].min(MAX_PARTS as u32 - 1);
            let centre = ids.iter().map(|&i| p(i)).sum::<Vec3>() / ids.len() as f32;
            // Newell's normal: right for any polygon, flat or not.
            let mut n = Vec3::ZERO;
            for k in 0..ids.len() {
                let (a, b) = (p(ids[k]), p(ids[(k + 1) % ids.len()]));
                n += (a - centre).cross(b - centre);
            }
            let n = n.normalize_or_zero();
            let packed = [n.x, n.y, n.z, 0.0].map(|x| (x * 127.0).round() as i8 as u8);
            for k in 0..ids.len() {
                let (a, b) = (ids[k], ids[(k + 1) % ids.len()]);
                for c in [centre, p(a), p(b)] {
                    faces.extend(floats_to_bytes(&[c.x, c.y, c.z, n.x, n.y, n.z]));
                    faces.extend(part.to_le_bytes());
                }
                if seen.insert((a.min(b), a.max(b))) {
                    for c in [p(a), p(b)] {
                        edges.extend(floats_to_bytes(&[c.x, c.y, c.z]));
                        edges.extend(packed);
                        edges.extend(part.to_le_bytes());
                    }
                }
            }
        }
        self.mesh_faces = upload(rs, "mesh faces", &faces, 28);
        self.mesh_edges = upload(rs, "mesh edges", &edges, 20);
    }

    /// Uploads a cut: each cell as a fan from the middle of its segments,
    /// in its colour (linear RGB, by `color_of` its kind), and the segments
    /// as lines.
    pub fn set_cut(&mut self, rs: &RenderState, cut: Option<&vortek_protocol::Cut>, color_of: impl Fn(u8) -> [f32; 3]) {
        let Some(cut) = cut else {
            (self.cut_faces, self.cut_edges) = (None, None);
            return;
        };
        let axis = (cut.axis as usize).min(2);
        let at = cut.position as f32;
        let to3 = |q: [f32; 2]| {
            let mut v = [0.0f32; 3];
            v[axis] = at;
            v[(axis + 1) % 3] = q[0];
            v[(axis + 2) % 3] = q[1];
            v
        };
        let (mut faces, mut edges) = (Vec::new(), Vec::new());
        for (c, w) in cut.cell_start.windows(2).enumerate() {
            let segs = &cut.segments[w[0] as usize..w[1] as usize];
            let mut mid = [0.0f32; 2];
            for s in segs {
                for &i in s {
                    let q = cut.points[i as usize];
                    mid = [mid[0] + q[0], mid[1] + q[1]];
                }
            }
            let k = (2 * segs.len()).max(1) as f32;
            let mid = to3([mid[0] / k, mid[1] / k]);
            let color = color_of(cut.cell_kind[c]).map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8);
            for s in segs {
                let (a, b) = (to3(cut.points[s[0] as usize]), to3(cut.points[s[1] as usize]));
                for v in [mid, a, b] {
                    faces.extend(floats_to_bytes(&v));
                    faces.extend([color[0], color[1], color[2], 255]);
                }
                edges.extend(floats_to_bytes(&a));
                edges.extend(floats_to_bytes(&b));
            }
        }
        self.cut_faces = upload(rs, "cut faces", &faces, 16);
        self.cut_edges = upload(rs, "cut edges", &edges, 12);
    }

    /// Lets go of the mesh and the cut.
    pub fn clear_mesh(&mut self) {
        (self.mesh_faces, self.mesh_edges, self.cut_faces, self.cut_edges) = (None, None, None, None);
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
        let edges = scene.feature_edges();
        let mut data: Vec<u8> = Vec::with_capacity(edges.len() * 2 * 40);
        for e in &edges {
            for p in [e.a, e.b] {
                data.extend(floats_to_bytes(&[p.x, p.y, p.z, e.n1.x, e.n1.y, e.n1.z, e.n2.x, e.n2.y, e.n2.z]));
                data.extend(e.part.min(MAX_PARTS as u32 - 1).to_le_bytes());
            }
        }
        self.edges = (!edges.is_empty()).then(|| {
            let buffer = rs.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("edges"),
                contents: &data,
                usage: wgpu::BufferUsages::VERTEX,
            });
            (buffer, (edges.len() * 2) as u32)
        });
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
        let mut u: Vec<f32> = cam.view_proj(aspect, scene).to_cols_array().to_vec();
        let eye = cam.eye();
        u.extend([eye.x, eye.y, eye.z, 1.0]);
        // The key light: up and to the left of the eye, from in front.
        let back = (eye - cam.target).normalize_or_zero();
        let right = Vec3::Z.cross(back).normalize_or_zero();
        let up = back.cross(right);
        let key = (-0.55 * right + 0.75 * up + 0.6 * back).normalize_or_zero();
        u.extend([key.x, key.y, key.z, 0.0]);
        let to_centre = (scene.centre() - eye).length();
        let r = scene.radius();
        u.extend([(to_centre - r).max(0.0), to_centre + r, 0.0, 0.0]);
        // The half towards the eye goes, and a hair more, so that boundary
        // faces lying in the plane go too rather than flicker with the cut.
        match self.clip.filter(|_| self.mesh_mode) {
            Some((axis, at)) => {
                let side = if eye[axis] > at { 1.0 } else { -1.0 };
                let mut n = [0.0f32; 3];
                n[axis] = side;
                let hair = 1e-5 * (scene.max - scene.min).length();
                u.extend([n[0], n[1], n[2], -side * at + hair]);
            }
            None => u.extend([0.0; 4]),
        }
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
            let mut draw = |pipeline: &wgpu::RenderPipeline, what: &Option<(wgpu::Buffer, u32)>| {
                if let Some((buf, n)) = what {
                    pass.set_pipeline(pipeline);
                    pass.set_vertex_buffer(0, buf.slice(..));
                    pass.draw(0..*n, 0..1);
                }
            };
            if self.mesh_mode && self.mesh_faces.is_some() {
                draw(&self.pipeline, &self.mesh_faces);
                draw(&self.mesh_edge_pipeline, &self.mesh_edges);
                if self.clip.is_some() {
                    draw(&self.cut_pipeline, &self.cut_faces);
                    draw(&self.cut_line_pipeline, &self.cut_edges);
                }
            } else {
                draw(&self.pipeline, &self.mesh);
                draw(&self.edge_pipeline, &self.edges);
                draw(&self.lines, &self.box_lines);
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
            let inv = cam.view_proj(rect.width() / rect.height(), scene).inverse();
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

#[cfg(test)]
mod tests {
    use super::*;
    use vortek_protocol::Geometry;

    #[test]
    fn nothing_of_the_scene_is_cut_off_however_the_camera_moved() {
        // Two triangles spanning a 10 x 2 x 2 box.
        let g = Geometry {
            parts: vec!["body".into()],
            points: vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 2.0, 2.0], [0.0, 2.0, 2.0]],
            triangles: vec![[0, 1, 2], [0, 2, 3]],
            triangle_part: vec![0, 0],
            domain_box: None,
        };
        let scene = Scene::new(&g);
        let corners: Vec<Vec3> = (0..8)
            .map(|i| {
                Vec3::new(
                    if i & 1 == 0 { 0.0 } else { 10.0 },
                    if i & 2 == 0 { 0.0 } else { 2.0 },
                    if i & 4 == 0 { 0.0 } else { 2.0 },
                )
            })
            .collect();
        let mut cam = Camera::fit(&scene);
        for (target, distance, yaw, pitch) in [
            (scene.centre(), cam.distance, -2.2, 0.45),
            // Moved to the side, then turned back towards the body: it lies
            // between the eye and the point turned round, all of it nearer
            // than the old near plane (distance less twice the size).
            (scene.centre() + Vec3::new(0.0, 40.0, 0.0), 60.0, -std::f32::consts::FRAC_PI_2, 0.0),
            // Moved and zoomed out.
            (scene.centre() + Vec3::new(0.0, 40.0, 0.0), 60.0, 1.0, 0.2),
            // Looking straight down, from close.
            (scene.centre(), 3.0, 0.0, 1.5),
            // The eye inside the box.
            (Vec3::new(5.0, 1.0, 1.0), 0.5, 0.3, 0.1),
        ] {
            (cam.target, cam.distance, cam.yaw, cam.pitch) = (target, distance, yaw, pitch);
            let (near, far) = cam.depth_range(&scene);
            let forward = (cam.target - cam.eye()).normalize();
            assert!(near > 0.0 && near < far);
            for c in &corners {
                let d = (*c - cam.eye()).dot(forward);
                assert!(d <= far, "{d} beyond the far plane {far}");
                assert!(d < 0.0 || d >= near, "{d} before the near plane {near}");
            }
        }
    }
}
