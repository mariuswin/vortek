//! Prints what a field file holds: `cargo run --example read_field -- <file>...`

use vortek_foam::field::{Values, read_field};

fn main() {
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        match read_field(&bytes) {
            Err(e) => println!("{path}: {e}"),
            Ok(f) => {
                let describe = |v: &Values| match v {
                    Values::Uniform(x) => format!("uniform {x:?}"),
                    Values::List(x) => {
                        let (lo, hi) =
                            x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &y| (a.min(y), b.max(y)));
                        format!("{} values, from {lo:.4e} to {hi:.4e}", x.len() / f.components)
                    }
                };
                println!("{path}: {} components, internal {}", f.components, describe(&f.internal));
                for (name, v) in &f.patches {
                    println!("    {name}: {}", v.as_ref().map_or("no value".into(), describe));
                }
            }
        }
    }
}
