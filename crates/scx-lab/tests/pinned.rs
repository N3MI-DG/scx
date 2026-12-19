// Written for solidcorex. Apache-2.0.
//! Pinned cases: the gate over every pin a person approved (`baselines/`), and recording and
//! comparing with bodies built here (no pin is committed until one is approved in the viewer).

use std::path::Path;

use scx_brep::Brep;
use scx_lab::case::Value;
use scx_lab::pin::{Comparison, Pin, compare};
use scx_lab::run::{Mode, shown_body};
use scx_lab::{Point, load, sweep};

const CASE: &str = include_str!("../cases/two_cylinders.rhai");

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn union_at(rb: f64) -> Point {
    at(&[
        ("blend", Value::Text("none".into())),
        ("rb", Value::Num(rb)),
    ])
}

/// The gate: every pinned case rebuilt and each edge within reach of its recorded body.
#[test]
fn every_pin_holds() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut failed = Vec::new();
    for path in sweep::pin_files(&root.join("baselines")) {
        let text = std::fs::read_to_string(&path).unwrap_or_default();
        match Pin::parse(&text)
            .map_err(|e| e.to_string())
            .and_then(|p| sweep::rebuild(root, &p))
        {
            Ok(c) if c.holds() => {}
            Ok(c) => failed.push(format!("{}: {}", path.display(), c.json().line())),
            Err(e) => failed.push(format!("{}: {e}", path.display())),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_pin_reads_back_and_its_rebuild_holds_exactly() {
    let pin = sweep::record(
        CASE,
        "cases/two_cylinders.rhai",
        &union_at(0.5),
        Mode::Sample,
        "0000000000",
        "a test",
        0.0,
    );
    let pin = pin.and_then(|p| p.to_text().map_err(|e| e.to_string()));
    let back = pin
        .as_ref()
        .map_err(Clone::clone)
        .and_then(|t| Pin::parse(t).map_err(|e| e.to_string()));
    let Ok(back) = back else {
        panic!("{back:?}");
    };
    // Every parameter is recorded, defaults too.
    assert_eq!(back.point.len(), 4);
    assert_eq!(back.point.get("lean"), Some(&Value::Num(90.0)));
    // The record keeps every bit: written again, the same text.
    assert_eq!(back.to_text().ok(), pin.ok());
    let c = sweep::rebuild(Path::new(env!("CARGO_MANIFEST_DIR")), &back);
    assert!(
        c.as_ref().is_ok_and(|c| c.holds() && c.worst == 0.0),
        "{c:?}"
    );
}

fn body(rb: f64) -> Brep {
    let b = load(CASE, &union_at(rb))
        .ok()
        .and_then(|c| shown_body(&c, Mode::Prove).ok());
    let Some(b) = b else {
        panic!("not built at rb {rb}");
    };
    b
}

/// The union at rb 0.5 against a rebuild at `rb`.
fn against(rb: f64) -> Comparison {
    compare(&body(0.5), &body(rb), 0.0)
}

#[test]
fn a_deviation_inside_twice_the_resolution_holds() {
    // B's edges move by 1e-5 mm: inside the two bodies' resolutions summed (each 1e-5).
    let c = against(0.500_01);
    assert_eq!(c.reach, 2.0 * c.resolutions[0], "{c:?}");
    assert!(c.reach > 1e-5, "{c:?}");
    assert!(c.holds(), "{}", c.json().line());
    assert!(c.worst > 0.0, "{c:?}");
}

#[test]
fn a_moved_edge_fails_and_is_named_with_its_distance() {
    // 3e-5 mm: just past twice the resolution.
    let c = against(0.500_03);
    assert!(!c.holds(), "{c:?}");
    // The same topology: only B's edges moved.
    assert_eq!(c.counts[0], c.counts[1]);
    // B's top rim and the joint moved by about the change of radius, past the reach; A's
    // edges stayed where they were.
    assert!(
        !c.moved.is_empty() && c.moved.len() < c.counts[0][1],
        "{c:?}"
    );
    assert!(
        c.moved
            .iter()
            .all(|d| d.distance > c.reach && d.distance < 1e-4 && d.nearest.is_some()),
        "{c:?}"
    );
    // With an allowance past the move it holds.
    assert!(compare(&body(0.5), &body(0.500_03), 1e-4).holds());
}
