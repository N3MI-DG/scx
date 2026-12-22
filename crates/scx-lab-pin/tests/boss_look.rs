// Written for solidcorex. Apache-2.0.
//! Prints the points of `boss_over_edge` as the pin and scx answer them.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::process::Command;

#[test]
fn the_points_are_printed() {
    let dir = std::env::temp_dir().join(format!("scx-boss-look-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let points = dir.join("boss_over_edge.points");
    let case = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../scx-lab/cases/boss_over_edge.rhai"
    );
    let mut said = String::new();
    for (name, r) in [("foot_2", "r=2"), ("foot_0_5", "r=0.5"), ("foot_4", "r=4")] {
        let out = Command::new(env!("CARGO_BIN_EXE_scx-lab-pin"))
            .args(["points", "add", case])
            .arg(&points)
            .args([
                name,
                r,
                "--note",
                "NOTE",
                "--mode",
                "sample",
                "--pin",
                "784a872481",
            ])
            .output()
            .unwrap();
        said += &String::from_utf8_lossy(&out.stdout);
        said += &String::from_utf8_lossy(&out.stderr);
    }
    let text = std::fs::read_to_string(&points).unwrap_or_default();
    let _ = std::fs::remove_dir_all(&dir);
    panic!("POINTS\n{said}\n{text}");
}
