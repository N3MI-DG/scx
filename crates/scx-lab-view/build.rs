// Written for solidcorex. Apache-2.0.
//! Bundles the lab's case scripts (`crates/scx-lab/cases/*.rhai`) into the viewer, sorted by
//! name, so a new case appears in the picker without a change here.

use std::fmt::Write as _;
use std::path::PathBuf;
use std::{env, fs};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let here = PathBuf::from(env::var("CARGO_MANIFEST_DIR")?);
    let dir = here.join("../scx-lab/cases");
    println!("cargo::rerun-if-changed={}", dir.display());
    let mut cases = Vec::new();
    for entry in fs::read_dir(&dir)? {
        let path = entry?.path();
        if path.extension().is_some_and(|e| e == "rhai") {
            let name = path
                .file_stem()
                .and_then(|s| s.to_str())
                .ok_or("a case file's name is not text")?
                .to_string();
            println!("cargo::rerun-if-changed={}", path.display());
            cases.push((name, fs::canonicalize(&path)?));
        }
    }
    cases.sort();
    let mut out = String::from("/// The bundled cases: file name and script, by name.\n");
    out.push_str("pub const CASES: &[(&str, &str)] = &[\n");
    for (name, path) in &cases {
        writeln!(
            out,
            "    ({name:?}, include_str!({:?})),",
            path.display().to_string()
        )?;
    }
    out.push_str("];\n");
    fs::write(PathBuf::from(env::var("OUT_DIR")?).join("cases.rs"), out)?;
    Ok(())
}
