// Written for solidcorex. Apache-2.0.
//! Brett's picked cases (PF5977) and the lab extensions they need, on scx: each case loads and
//! builds, checked against values derived apart from the build (closed forms, or the pin's
//! answer where no closed form is derived).

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The volume and face count of the shown body under Sample, which must be built and clean
/// (rank 4, or 3 owing only sampled bounds).
fn built(source: &str, point: &[(&str, Value)]) -> (f64, usize) {
    let case = load(source, &at(point)).unwrap_or_else(|e| unreachable!("{e}"));
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
    assert!(
        m.outcome.rank == 4 || (m.outcome.rank == 3 && m.warnings.is_empty()),
        "{m:?}"
    );
    let v = m.volume.unwrap_or_else(|| unreachable!("{m:?}")).0;
    let faces = m
        .counts
        .and_then(|c| c.first().copied())
        .unwrap_or_else(|| unreachable!("{m:?}"));
    (v, faces)
}

/// Composite Simpson over `[a, b]` with `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

const BOX_SPHERE_CAP: &str = include_str!("../cases/box_sphere_cap.rhai");

/// G, `box_sphere_cap`: the cube of side 2a and the sphere of radius R (a sqrt 2 < R < a sqrt 3)
/// in common is the ball less six caps of height R - a, with the twelve lens-shaped
/// regions two caps share added back (no point lies beyond three faces):
/// V = 4/3 pi R^3 - 6 pi h^2 (3R - h) / 3 + 12 D, D = the ball's part with x > a, y > a,
/// integrated in y in closed form and in x by Simpson. 14 faces: 6 planes and 8 sphere
/// triangles.
#[test]
fn box_sphere_cap_unblended_is_the_ball_less_six_caps() {
    let (a, r) = (10.0_f64, 15.0_f64);
    let pi = core::f64::consts::PI;
    let h = r - a;
    // the ball's part over y in [a, c], c = sqrt(R^2 - x^2): the integral of 2 sqrt(c^2 - y^2)
    let column = |x: f64| {
        let c2 = r * r - x * x;
        let c = c2.sqrt();
        c2 * pi / 2.0 - (a * (c2 - a * a).max(0.0).sqrt() + c2 * fmath::asin((a / c).min(1.0)))
    };
    let d = simpson(column, a, (r * r - a * a).sqrt(), 200_000);
    let v = 4.0 / 3.0 * pi * r * r * r - 6.0 * pi * h * h * (3.0 * r - h) / 3.0 + 12.0 * d;
    let (got, faces) = built(BOX_SPHERE_CAP, &[("blend", text("none"))]);
    assert!((got - v).abs() <= 1e-7 * v, "{got} {v}");
    assert_eq!(faces, 14);
}

/// G at its default (round 1 of the 24 arcs): the pin's answer, 7895.887372 mm^3 and 38 faces
/// (the case's header; scx and the pin agree to 1e-9).
#[test]
fn box_sphere_cap_rounded_arcs_match_the_pin() {
    let (got, faces) = built(BOX_SPHERE_CAP, &[]);
    assert!((got - 7895.887372).abs() <= 1e-5, "{got}");
    assert_eq!(faces, 38);
}
