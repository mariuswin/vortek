//! `vortek-studio [case folder]`

use eframe::egui;

fn main() -> eframe::Result {
    let dir = std::env::args().nth(1).map_or_else(|| std::path::PathBuf::from("."), std::path::PathBuf::from);
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_title("Vortek").with_inner_size([1480.0, 920.0]),
        renderer: eframe::Renderer::Wgpu,
        ..Default::default()
    };
    eframe::run_native("vortek", options, Box::new(|cc| Ok(Box::new(vortek_client::App::new(cc, dir)))))
}
