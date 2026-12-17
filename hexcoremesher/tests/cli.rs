//! The `hexcoremesher` command: options and errors. None of these get as
//! far as the tet fill.

use std::process::Command;

fn run(args: &[&str]) -> (i32, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_hexcoremesher")).args(args).output().unwrap();
    (out.status.code().unwrap_or(-1), String::from_utf8_lossy(&out.stdout).into(), String::from_utf8_lossy(&out.stderr).into())
}

#[test]
fn version() {
    let (code, out, _) = run(&["--version"]);
    assert_eq!(code, 0);
    assert_eq!(out.trim(), format!("hexcoremesher {}", env!("CARGO_PKG_VERSION")));
}

#[test]
fn help_lists_the_options() {
    let (code, out, _) = run(&["--help"]);
    assert_eq!(code, 0);
    for opt in ["--output", "--inside", "--layers", "--layer-offset", "--noisy-surface", "--refine-from"] {
        assert!(out.contains(opt), "--help does not mention {opt}");
    }
}

#[test]
fn no_arguments_prints_usage() {
    let (code, _, err) = run(&[]);
    assert_eq!(code, 2);
    assert!(err.starts_with("usage: hexcoremesher"), "{err}");
}

#[test]
fn unknown_option_is_an_error() {
    let (code, _, err) = run(&["body.stl", "--fast"]);
    assert_eq!(code, 1);
    assert_eq!(err.trim(), "error: unknown option --fast; see --help");
}

#[test]
fn missing_file_is_an_error() {
    let (code, _, err) = run(&["/no/such/body.stl"]);
    assert_eq!(code, 1);
    assert_eq!(err.trim(), "error: /no/such/body.stl: no such file");
}

#[test]
fn bad_number_is_an_error() {
    let (code, _, err) = run(&["body.stl", "--inside", "1,2"]);
    assert_eq!(code, 1);
    assert!(err.contains("--inside wants three numbers"), "{err}");
}
