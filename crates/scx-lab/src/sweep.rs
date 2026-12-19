// Written for solidcorex. Apache-2.0.
//! Grid sweeps, the points a script proposes for pinning, and pinning: recording an
//! approved point's body and comparing a rebuild with it.

use std::path::Path;

use crate::case::Point;
use crate::pin::{Comparison, Pin, compare};
use crate::run::{self, Mode, PointReport, shown_body};
use crate::script::{ScriptError, load};

/// Runs `source` at `point` under `modes`.
///
/// # Errors
///
/// The script's, at that point.
pub fn point(source: &str, point: &Point, modes: &[Mode]) -> Result<PointReport, ScriptError> {
    let case = load(source, point)?;
    Ok(run::run(&case, modes))
}

/// The points of the sweep named `name` (the first declared when `None`).
///
/// # Errors
///
/// The script's at its defaults, or no such sweep.
pub fn grid_points(source: &str, name: Option<&str>) -> Result<Vec<Point>, ScriptError> {
    let case = load(source, &Point::new())?;
    let sweep = case
        .sweeps
        .iter()
        .find(|s| name.is_none_or(|n| s.name == n))
        .ok_or_else(|| ScriptError {
            message: format!("no sweep {}", name.unwrap_or("declared")),
            line: None,
            column: None,
        })?;
    Ok(sweep.points())
}

/// The points the script proposes for pinning (`gate(...)`), at its defaults.
///
/// # Errors
///
/// The script's at its defaults.
pub fn gate_points(source: &str) -> Result<Vec<Point>, ScriptError> {
    Ok(load(source, &Point::new())?.gates)
}

/// A point's key: every parameter's value, by name.
#[must_use]
pub fn key(point: &Point) -> String {
    point
        .iter()
        .map(|(k, v)| format!("{k}={}", v.text()))
        .collect::<Vec<_>>()
        .join(",")
}

/// What a pin records: `source` (at `script`, from the lab crate) built at `point` under
/// `mode`, with every parameter's value, the kernel's `sha`, who `approved` it and any extra
/// `allowance` (mm) later rebuilds are given over the resolutions.
///
/// # Errors
///
/// The script's, or the shape not made (by its error's name).
pub fn record(
    source: &str,
    script: &str,
    point: &Point,
    mode: Mode,
    sha: &str,
    approved: &str,
    allowance: f64,
) -> Result<Pin, String> {
    let case = load(source, point).map_err(|e| e.to_string())?;
    let body =
        shown_body(&case, mode).map_err(|e| format!("node {}: {} {}", e.node, e.kind, e.name))?;
    Ok(Pin {
        case: case.name,
        script: script.to_string(),
        point: case.point,
        mode,
        sha: sha.to_string(),
        allowance,
        approved: approved.to_string(),
        body,
    })
}

/// `pin` rebuilt from its script (read from under `root`, the lab crate) at its point and
/// mode, and compared with its body.
///
/// # Errors
///
/// The script unread or failing, or the shape not made: each a failure of the pin.
pub fn rebuild(root: &Path, pin: &Pin) -> Result<Comparison, String> {
    let path = root.join(&pin.script);
    let source = std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let case = load(&source, &pin.point).map_err(|e| e.to_string())?;
    let body = shown_body(&case, pin.mode)
        .map_err(|e| format!("not made: node {} {} {}", e.node, e.kind, e.name))?;
    Ok(compare(&pin.body, &body, pin.allowance))
}

/// Every pin file (`*.pin`) under `dir`, sorted, searched one level of folders deep.
#[must_use]
pub fn pin_files(dir: &Path) -> Vec<std::path::PathBuf> {
    let mut out = Vec::new();
    let mut dirs = vec![(dir.to_path_buf(), 0)];
    while let Some((d, depth)) = dirs.pop() {
        let Ok(entries) = std::fs::read_dir(&d) else {
            continue;
        };
        for p in entries.filter_map(Result::ok).map(|e| e.path()) {
            if p.is_dir() && depth < 1 {
                dirs.push((p, depth + 1));
            } else if p.extension().is_some_and(|e| e == "pin") {
                out.push(p);
            }
        }
    }
    out.sort();
    out
}
