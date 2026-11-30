//! The look: dark slate, one accent, quiet borders, a colour per kind of
//! boundary condition that the view and the lists share.

use eframe::egui::{self, Color32, CornerRadius, FontFamily, FontId, Stroke, TextStyle, vec2};
use vortek_case::Boundary;

pub const ACCENT: Color32 = Color32::from_rgb(54, 197, 214);
pub const DIM: Color32 = Color32::from_rgb(128, 135, 148);
pub const ERROR: Color32 = Color32::from_rgb(240, 110, 100);
pub const GOOD: Color32 = Color32::from_rgb(110, 200, 140);
pub const WARN: Color32 = Color32::from_rgb(230, 180, 90);

const BG: Color32 = Color32::from_rgb(20, 22, 27);
const PANEL: Color32 = Color32::from_rgb(24, 26, 32);
const FIELD: Color32 = Color32::from_rgb(15, 16, 20);
const WIDGET: Color32 = Color32::from_rgb(36, 40, 48);
const HOVER: Color32 = Color32::from_rgb(46, 51, 62);
const LINE: Color32 = Color32::from_rgb(40, 44, 53);
const TEXT: Color32 = Color32::from_rgb(208, 212, 220);

pub fn apply(ctx: &egui::Context) {
    let mut style = (*ctx.style()).clone();
    let mut v = egui::Visuals::dark();
    v.panel_fill = PANEL;
    v.window_fill = PANEL;
    v.extreme_bg_color = FIELD;
    v.faint_bg_color = BG;
    v.window_stroke = Stroke::new(1.0, LINE);
    v.window_corner_radius = CornerRadius::same(6);
    v.menu_corner_radius = CornerRadius::same(6);
    v.hyperlink_color = ACCENT;
    v.selection.bg_fill = Color32::from_rgb(22, 84, 94);
    v.selection.stroke = Stroke::new(1.0, ACCENT);
    for (w, fill) in [
        (&mut v.widgets.noninteractive, PANEL),
        (&mut v.widgets.inactive, WIDGET),
        (&mut v.widgets.hovered, HOVER),
        (&mut v.widgets.active, Color32::from_rgb(28, 108, 120)),
        (&mut v.widgets.open, HOVER),
    ] {
        w.bg_fill = fill;
        w.weak_bg_fill = fill;
        w.corner_radius = CornerRadius::same(4);
        w.bg_stroke = Stroke::new(1.0, if fill == PANEL { LINE } else { fill });
    }
    v.widgets.noninteractive.fg_stroke = Stroke::new(1.0, TEXT);
    v.widgets.inactive.fg_stroke = Stroke::new(1.0, TEXT);
    v.widgets.hovered.bg_stroke = Stroke::new(1.0, Color32::from_rgb(70, 78, 92));
    style.visuals = v;
    style.spacing.item_spacing = vec2(8.0, 6.0);
    style.spacing.button_padding = vec2(10.0, 4.0);
    style.spacing.interact_size.y = 24.0;
    for (s, size, family) in [
        (TextStyle::Body, 13.5, FontFamily::Proportional),
        (TextStyle::Button, 13.5, FontFamily::Proportional),
        (TextStyle::Heading, 15.0, FontFamily::Proportional),
        (TextStyle::Small, 11.5, FontFamily::Proportional),
        (TextStyle::Monospace, 12.5, FontFamily::Monospace),
    ] {
        style.text_styles.insert(s, FontId::new(size, family));
    }
    ctx.set_style(style);
}

/// The colour of a kind of boundary condition (or of none).
pub fn boundary_color(b: Option<&Boundary>) -> Color32 {
    match b {
        Some(Boundary::Wall) => Color32::from_rgb(176, 181, 190),
        Some(Boundary::Slip) => Color32::from_rgb(112, 132, 160),
        Some(Boundary::Symmetry) => Color32::from_rgb(86, 168, 138),
        Some(Boundary::VelocityInlet { .. }) => Color32::from_rgb(70, 138, 232),
        Some(Boundary::PressureOutlet { .. }) => Color32::from_rgb(232, 122, 78),
        Some(Boundary::Freestream { .. }) => Color32::from_rgb(158, 118, 222),
        None => Color32::from_rgb(236, 188, 58),
    }
}

/// An sRGB colour as the linear RGB the 3D view's shader works in.
pub fn linear(c: Color32) -> [f32; 3] {
    let l = |x: u8| {
        let x = f32::from(x) / 255.0;
        if x <= 0.04045 { x / 12.92 } else { ((x + 0.055) / 1.055).powf(2.4) }
    };
    [l(c.r()), l(c.g()), l(c.b())]
}

/// `c` lighter by `f` (0 none, 1 white).
pub fn lighten(c: Color32, f: f32) -> Color32 {
    let m = |x: u8| (f32::from(x) + (255.0 - f32::from(x)) * f) as u8;
    Color32::from_rgb(m(c.r()), m(c.g()), m(c.b()))
}

/// Halfway between `a` and `b`.
pub fn mix(a: Color32, b: Color32, f: f32) -> Color32 {
    let m = |x: u8, y: u8| (f32::from(x) * (1.0 - f) + f32::from(y) * f) as u8;
    Color32::from_rgb(m(a.r(), b.r()), m(a.g(), b.g()), m(a.b(), b.b()))
}
