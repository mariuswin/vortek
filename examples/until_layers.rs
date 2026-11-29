//! Meshes up to a stage (the layers, unless another is named) and stops.
//!
//!     cargo run --release --example until_layers -- surface.stl FIRST MAX_CELL PART[,PART...] [STAGE]
//!
//! Flow inside the surface; layers only on the parts named.

use hexcoremesher::pipeline::{self, MeshInput, Observer, Stage};
use std::time::Duration;

struct UntilLayers {
    stage: Stage,
    done: bool,
}

impl Observer for UntilLayers {
    fn step(&mut self, stage: Stage, elapsed: Duration, detail: &str) {
        println!("{:>10}  {elapsed:>7.2?}  {detail}", stage.name());
        if stage == self.stage {
            self.done = true;
        }
    }
    fn log(&mut self, line: &str) {
        println!("{line}");
    }
    fn cancelled(&self) -> bool {
        self.done
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (surface, loaded) = hexcoremesher::stl::read_stl_file(&a[1]).expect("an STL");
    let mut input = MeshInput::new("until_layers", surface, loaded);
    input.options.first_layer_height = Some(a[2].parse().unwrap());
    input.options.max_cell_size = Some(a[3].parse().unwrap());
    input.layer_parts = Some(a[4].split(',').map(String::from).collect());
    let work = std::env::temp_dir().join("until_layers");
    let stage = match a.get(5).map(String::as_str) {
        Some("polyhedra") => Stage::Polyhedra,
        Some("gap") => Stage::GapFill,
        _ => Stage::Layers,
    };
    match pipeline::mesh(input, &work, &mut UntilLayers { stage, done: false }) {
        Err(pipeline::MeshError::Cancelled) => {}
        Err(e) => println!("error: {e}"),
        Ok(_) => {}
    }
}
