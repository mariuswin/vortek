//! Pictures of the window on a real case, rendered without a screen:
//!
//!     VORTEK_SCREEN_CASE=<case folder> VORTEK_SCREENS=<folder> cargo test -p vortek-client --test screens
//!
//! Skipped without VORTEK_SCREEN_CASE. Needs a wgpu adapter; a software one
//! (Mesa's lavapipe) does.

use eframe::egui;
use egui_kittest::Harness;

#[test]
fn screens() {
    let Some(case) = std::env::var_os("VORTEK_SCREEN_CASE") else {
        eprintln!("skipped: VORTEK_SCREEN_CASE is not set");
        return;
    };
    let out = std::path::PathBuf::from(std::env::var("VORTEK_SCREENS").unwrap_or_else(|_| "target/screens".into()));
    std::fs::create_dir_all(&out).unwrap();
    let case = std::path::PathBuf::from(case);
    let mut h = Harness::builder()
        .with_size(egui::vec2(1480.0, 920.0))
        .wgpu()
        .build_eframe(|cc| vortek_client::App::new(cc, case.clone()));
    // The engine answers on a thread of its own.
    h.state_mut().wait_loaded(std::time::Duration::from_secs(60));
    h.run_steps(4);
    h.render().unwrap().save(out.join("main.png")).unwrap();
    if let Ok(part) = std::env::var("VORTEK_SCREEN_SELECT") {
        h.state_mut().select(&part);
        h.run_steps(4);
        h.render().unwrap().save(out.join("selected.png")).unwrap();
    }
}
