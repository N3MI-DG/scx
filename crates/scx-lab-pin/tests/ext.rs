// Written for solidcorex. Apache-2.0.
//! Brett's picked cases (PF5977) built on scx and on the pin side by side: a smoke test per
//! case at its default point and at the gates that show where the kernels stand. The pin's
//! answers here were recorded on the pin 64e7045992 (12-20).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_lab::case::Value;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::{SideBySide, Standing, compare_point};

fn case(name: &str, at: &[(&str, Value)]) -> SideBySide {
    let path = format!(
        "{}/../scx-lab/cases/{name}.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let point: Point = at
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    compare_point(&source, &point, Mode::Sample, Scope::Full, &|| 0.0).unwrap()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// Both kernels' volumes of the shown body.
fn volumes(s: &SideBySide) -> (f64, f64) {
    (
        s.scx.modes[0].volume.unwrap().0,
        s.pin.volume.clone().unwrap().unwrap(),
    )
}

/// G, `box_sphere_cap` at its default (the 24 arcs rounded 1): both build the same body, 38
/// faces, 7895.887372 mm^3.
#[test]
fn box_sphere_cap_rounded_arcs_agree() {
    let s = case("box_sphere_cap", &[]);
    assert_eq!(s.pin.outcome.name, "valid", "{}", s.json(false).line());
    assert_eq!(s.pin.counts.map(|c| c[0]), Some(38));
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(38));
    let (a, b) = volumes(&s);
    assert!((a - b).abs() <= 1e-6 * b, "{a} {b}");
    assert!((b - 7895.887372).abs() <= 1e-5, "{b}");
}

/// G, chamfer 2: wider than the arcs' corners allow; both kernels refuse it (an expected
/// refusal on both, not a kernel row).
#[test]
fn box_sphere_cap_chamfer_two_is_refused_by_both() {
    let s = case(
        "box_sphere_cap",
        &[("blend", text("chamfer")), ("s", Value::Num(2.0))],
    );
    assert_eq!(s.standing, Standing::Neither, "{}", s.json(false).line());
}
