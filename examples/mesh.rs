//! The mesher, for development: the same program as `hexcoremesher`
//! (`src/bin/hexcoremesher.rs`, see there and `--help`), but cases go to
//! `tests/output/<name>/`, where the scripts and docs look for them.
//!
//!     cargo run --release --example mesh -- <geometry> [first_layer_height] [options]

#[allow(dead_code)]
#[path = "../src/bin/hexcoremesher.rs"]
mod cli;

fn main() {
    if let Err(e) = cli::run(&std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/output")) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
