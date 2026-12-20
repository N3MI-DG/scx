// Written for solidcorex. Apache-2.0.
//! Brett's picked cases of 12-20 (PF5978): each runs on scx at its default point and gives
//! what its points file records. The pin's answers are in the points files (taken by
//! `scx-lab-pin points add`); tests/points.rs judges every point against them.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The case `name` at `values`, run in Sample: its one mode's report.
fn sample(name: &str, values: &[(&str, Value)]) -> scx_lab::run::ModeReport {
    let path = format!("{}/cases/{name}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let case = load(&source, &at(values)).unwrap_or_default();
    assert_eq!(case.name, name);
    let r = run(&case, &[Mode::Sample]);
    r.modes
        .into_iter()
        .next()
        .unwrap_or_else(|| panic!("{name}: no mode"))
}

/// Each picked case is published and has its points file beside it.
#[test]
fn the_picked_cases_are_published_with_points() {
    let dir = format!("{}/cases", env!("CARGO_MANIFEST_DIR"));
    let published = std::fs::read_to_string(format!("{dir}/published.txt")).unwrap_or_default();
    for name in [
        "post_cross_cut_seam",
        "crossed_bores",
        "wedge_dimple_notch",
        "groove_tip_in_sphere",
    ] {
        assert!(published.lines().any(|l| l.trim() == name), "{name}");
        assert!(
            std::path::Path::new(&format!("{dir}/{name}.points")).exists(),
            "{name}"
        );
    }
}

/// The unblended bodies: each made, with the faces its shapes give.
#[test]
fn the_picked_cases_bodies_are_made_clean() {
    // post: its wall, top and bottom, and the cut's wall
    let m = sample("post_cross_cut_seam", &[("blend", text("none"))]);
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    assert_eq!(m.counts.map(|c| c[0]), Some(4), "{m:?}");
    // cube: six planes (at rb 5.5 the bores' crossing is traced sampled: rank 3, owed)
    let m = sample("crossed_bores", &[("blend", text("none"))]);
    assert!(m.outcome.rank >= 3 && m.unmet.is_empty(), "{m:?}");
    assert_eq!(m.surfaces.get("plane"), Some(&6), "{m:?}");
    // the sphere's two walls and the ball (expected 3 faces by the case itself)
    let m = sample("groove_tip_in_sphere", &[("blend", text("none"))]);
    assert_eq!(m.outcome.rank, 4, "{m:?}");
    assert!(m.unmet.is_empty(), "{m:?}");
    let m = sample("wedge_dimple_notch", &[("blend", text("none"))]);
    assert_eq!(m.outcome.rank, 4, "{m:?}");
    assert_eq!(m.surfaces.get("sphere"), Some(&1), "{m:?}");
}

/// The default points: each blended and made (the viewer shows them). The equal crossed
/// bores, rounded 0.5, are refused (`blend_via_setback`, PF5982: g1093 built it).
#[test]
fn the_picked_cases_default_points() {
    for name in [
        "post_cross_cut_seam",
        "crossed_bores",
        "wedge_dimple_notch",
        "groove_tip_in_sphere",
    ] {
        let m = sample(name, &[]);
        assert!(m.not_made.is_none(), "{name}: {m:?}");
        assert!(m.outcome.rank >= 3, "{name}: {m:?}");
    }
    let m = sample(
        "crossed_bores",
        &[("rb", Value::Num(6.0)), ("r", Value::Num(0.5))],
    );
    assert_eq!(
        m.not_made.as_ref().map(|n| n.name.as_str()),
        Some("blend_via_setback"),
        "{m:?}"
    );
}
