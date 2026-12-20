// Written for solidcorex. Apache-2.0.
//! The pin runs as the mode does (row PF5984): Prove with "Certify geometry" on, Sample with it
//! off, as SolidCraft's fast mode runs the kernel; the comparison says which, and which faces
//! a run with it off left unproved.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::process::Command;

use scx_lab::json::Json;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::compare_point;

fn script(name: &str) -> (String, String) {
    let path = format!(
        "{}/../scx-lab/cases/{name}.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    (std::fs::read_to_string(&path).unwrap(), path)
}

fn pin_part(line: &str) -> (bool, Vec<u64>) {
    let j = Json::parse(line).unwrap();
    let pin = j.get("pin").unwrap();
    let certified = pin.get("certified").unwrap().boolean().unwrap();
    let unchecked = pin
        .get("unchecked_faces")
        .unwrap()
        .items()
        .iter()
        .map(|f| f.count().unwrap() as u64)
        .collect();
    (certified, unchecked)
}

/// The library: Sample builds the case's blend uncertified and marks its face unproved; Prove
/// certifies and leaves nothing unproved. (Not every blend is left unproved with the setting
/// off: the sphere and box case's fillet is proved at build either way.)
#[test]
fn sample_runs_the_pin_uncertified_and_prove_certified() {
    let (source, _) = script("two_cylinders");
    for (mode, certified) in [(Mode::Sample, false), (Mode::Prove, true)] {
        let line = compare_point(&source, &Point::new(), mode, Scope::Feature, &|| 0.0)
            .unwrap()
            .json(false)
            .line();
        let (got, unchecked) = pin_part(&line);
        assert_eq!(got, certified, "{}", mode.name());
        assert_eq!(
            unchecked.is_empty(),
            certified,
            "{}: {unchecked:?}",
            mode.name()
        );
    }
}

/// The program (the server route and a private build run it): the same, by `--mode`.
#[test]
fn the_program_runs_the_pin_as_its_mode_does() {
    let (_, file) = script("sphere_box_fillet");
    for (mode, certified) in [("sample", false), ("prove", true)] {
        let out = Command::new(env!("CARGO_BIN_EXE_scx-lab-pin"))
            .args(["run", &file, "--mode", mode])
            .output()
            .unwrap();
        let line = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            pin_part(line.lines().next().unwrap()).0,
            certified,
            "{mode}"
        );
    }
}
