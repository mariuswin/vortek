//! The look: dark slate, one accent, quiet borders, a colour per kind of
//! boundary condition that the view and the lists share.

use eframe::egui::{self, Color32, CornerRadius, FontFamily, FontId, Stroke, TextStyle, vec2};
use vortek_case::Boundary;

pub const ACCENT: Color32 = Color32::from_rgb(54, 197, 214);
/// Secondary text: labels of values, captions.
pub const DIM: Color32 = Color32::from_rgb(142, 142, 147);
pub const OK: Color32 = Color32::from_rgb(76, 199, 128);
pub const ERROR: Color32 = Color32::from_rgb(255, 105, 97);
pub const WARN: Color32 = Color32::from_rgb(255, 179, 64);
/// The primary text.
pub const TEXT: Color32 = Color32::from_rgb(235, 235, 240);
/// The window behind the panels, the sidebar, the toolbar.
pub const WINDOW: Color32 = Color32::from_rgb(28, 28, 30);
pub const SIDEBAR: Color32 = Color32::from_rgb(36, 36, 38);
pub const TOOLBAR: Color32 = Color32::from_rgb(44, 44, 46);
/// A selected row, a hovered one.
pub const SELECTED: Color32 = Color32::from_rgb(58, 58, 62);
pub const ROW_HOVER: Color32 = Color32::from_rgb(46, 46, 50);

const FIELD: Color32 = Color32::from_rgb(24, 24, 26);
const CONTROL: Color32 = Color32::from_rgb(58, 58, 60);
const CONTROL_HOVER: Color32 = Color32::from_rgb(72, 72, 74);
const LINE: Color32 = Color32::from_rgb(52, 52, 56);

pub fn apply(ctx: &egui::Context) {
    let mut style = (*ctx.style()).clone();
    let mut v = egui::Visuals::dark();
    v.panel_fill = SIDEBAR;
    v.window_fill = TOOLBAR;
    v.extreme_bg_color = FIELD;
    v.faint_bg_color = WINDOW;
    v.window_stroke = Stroke::new(1.0, LINE);
    v.window_corner_radius = CornerRadius::same(10);
    v.menu_corner_radius = CornerRadius::same(8);
    v.window_shadow = egui::Shadow { offset: [0, 6], blur: 20, spread: 0, color: Color32::from_black_alpha(90) };
    v.popup_shadow = v.window_shadow;
    v.hyperlink_color = ACCENT;
    v.selection.bg_fill = Color32::from_rgb(24, 92, 102);
    v.selection.stroke = Stroke::new(1.0, ACCENT);
    // Flat controls: a fill, no border; only text fields have a hairline.
    for (w, fill) in [
        (&mut v.widgets.noninteractive, SIDEBAR),
        (&mut v.widgets.inactive, CONTROL),
        (&mut v.widgets.hovered, CONTROL_HOVER),
        (&mut v.widgets.active, Color32::from_rgb(84, 84, 88)),
        (&mut v.widgets.open, CONTROL_HOVER),
    ] {
        w.bg_fill = fill;
        w.weak_bg_fill = fill;
        w.corner_radius = CornerRadius::same(6);
        w.bg_stroke = Stroke::NONE;
        w.expansion = 0.0;
    }
    // The line between panels, and text fields' border.
    v.widgets.noninteractive.bg_stroke = Stroke::new(1.0, LINE);
    v.widgets.inactive.bg_stroke = Stroke::new(1.0, LINE);
    v.widgets.noninteractive.fg_stroke = Stroke::new(1.0, TEXT);
    v.widgets.inactive.fg_stroke = Stroke::new(1.0, TEXT);
    v.widgets.hovered.fg_stroke = Stroke::new(1.0, TEXT);
    v.widgets.active.fg_stroke = Stroke::new(1.0, TEXT);
    style.visuals = v;
    style.spacing.item_spacing = vec2(8.0, 7.0);
    style.spacing.button_padding = vec2(12.0, 5.0);
    style.spacing.interact_size.y = 26.0;
    style.spacing.menu_margin = egui::Margin::same(6);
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
