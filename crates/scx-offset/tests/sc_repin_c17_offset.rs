//! Offsets from SolidCraft's tests in the pin's repin-c17 range (a04dce878a), as geometry
//! checks.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::Document;
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::acos;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, offset_sheet};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The regular tetrahedron of edge `6 √2` on alternate corners of the cube `[-3, 3]^3`:
/// volume 72.
fn tetrahedron() -> Brep {
    let corners = [
        Point3::new(3.0, 3.0, 3.0),
        Point3::new(3.0, -3.0, -3.0),
        Point3::new(-3.0, 3.0, -3.0),
        Point3::new(-3.0, -3.0, 3.0),
    ];
    let rings: [[usize; 3]; 4] = [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]];
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// SolidCraft's `a_tetrahedron_pocket_saved_by_0_67_1_at_a_small_gap_reopens_at_steiners_volume`
/// (#35121, on the pin's #34716 corner balls), its kernel half: a regular tetrahedron of edge
/// `e = 6 √2` grown by `d` with round joins is Steiner's parallel body,
/// `72 + 72 √3 d + 3 e θ d^2 + 4/3 π d^3`, `θ = π - acos(1/3)` the turn across each edge (the
/// faces' area `√3 e^2`, six edges each rounded through `θ`, four corner balls making one
/// whole ball). At the saved design's gap, 0.03, and at 1.
#[test]
fn a_regular_tetrahedron_grown_round_is_steiners_body() {
    let e = 6.0 * 2.0_f64.sqrt();
    let th = PI - acos(1.0 / 3.0);
    let t = tetrahedron();
    assert!((vol(&t) - 72.0).abs() <= 1e-10, "{}", vol(&t));
    for d in [0.03, 1.0] {
        let want = 72.0 + 72.0 * 3.0_f64.sqrt() * d + 3.0 * e * th * d * d + 4.0 * PI * d * d * d / 3.0;
        let grown = with_cx(|cx| offset_sheet(&t, Length::from_mm(d), Join::Round, cx))
            .unwrap_or_else(|err| panic!("{d}: {err:?}"))
            .body;
        let class = with_cx(|cx| scx_check::check(&grown, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{d}");
        let got = vol(&grown);
        assert!((got - want).abs() <= 1e-9 * want, "{d}: {got} vs {want}");
    }
}
