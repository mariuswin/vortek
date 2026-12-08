//! Pictures of the window on a real case, rendered without a screen:
//!
//!     VORTEK_SCREEN_CASE=<case folder> VORTEK_SCREENS=<folder> cargo test -p vortek-client --test screens
//!
//! Skipped without VORTEK_SCREEN_CASE. Needs a wgpu adapter; a software one
//! (Mesa's lavapipe) does.

use eframe::egui;
use egui_kittest::Harness;
use egui_kittest::kittest::Queryable;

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
    // The mesh, cut through the middle along VORTEK_SCREEN_CUT (x, y or z),
    // and the worst face.
    if let Ok(axis) = std::env::var("VORTEK_SCREEN_CUT") {
        let axis = ["x", "y", "z"].iter().position(|a| *a == axis);
        h.state_mut().show_mesh(axis, 0.5, std::time::Duration::from_secs(60));
        h.run_steps(4);
        h.render().unwrap().save(out.join("mesh.png")).unwrap();
        h.state_mut().show_next_bad_face(std::time::Duration::from_secs(60));
        h.run_steps(4);
        h.render().unwrap().save(out.join("bad.png")).unwrap();
    }
}

/// A case made in the window: an empty folder, an STL dropped on it, the
/// form filled, "Create case". Skipped without VORTEK_SCREEN_STL.
#[test]
fn new_case() {
    let Some(stl) = std::env::var_os("VORTEK_SCREEN_STL") else {
        eprintln!("skipped: VORTEK_SCREEN_STL is not set");
        return;
    };
    let out = std::path::PathBuf::from(std::env::var("VORTEK_SCREENS").unwrap_or_else(|_| "target/screens".into()));
    std::fs::create_dir_all(&out).unwrap();
    let dir = std::env::temp_dir().join(format!("vortek-screen-new-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut h = Harness::builder()
        .with_size(egui::vec2(1480.0, 920.0))
        .wgpu()
        .build_eframe(|cc| vortek_client::App::new(cc, dir.clone()));
    h.state_mut().wait_loaded(std::time::Duration::from_secs(10));
    h.run_steps(4);
    h.render().unwrap().save(out.join("new-empty.png")).unwrap();
    h.input_mut().dropped_files.push(egui::DroppedFile { path: Some(stl.into()), ..Default::default() });
    h.run_steps(4);
    h.render().unwrap().save(out.join("new-files.png")).unwrap();
    h.get_by_label("Create").click();
    // The form stays until the engine answers.
    let t = std::time::Instant::now();
    while t.elapsed() < std::time::Duration::from_secs(5) {
        h.run_steps(1);
        std::thread::sleep(std::time::Duration::from_millis(50));
    }
    h.state_mut().wait_loaded(std::time::Duration::from_secs(60));
    h.run_steps(6);
    h.render().unwrap().save(out.join("new-created.png")).unwrap();
    assert!(dir.join("case.toml").is_file(), "the case was made");
    let _ = std::fs::remove_dir_all(&dir);
}
