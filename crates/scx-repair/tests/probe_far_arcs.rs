// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own case of #25720 (solidcraft's Repair Part
//! of short edges and zero-length UV trims), `heal_tolerance_defects_squeezes_far_origin_arc_
//! edges_on_cylinder_and_plane`. A cylinder (radius 25, height 7, its base centre at
//! (120, 110, 125), far from the origin) cut to its half by a box and then by a box turned 45
//! degrees whose side passes 3.2e-4 mm from the half's end at (120, 135): two tiny (about
//! 3.2e-4 mm) circular-arc edges are left where the full-turn cylinder meets the vertical and
//! the cap planes, while every neighbouring edge stays at least 3 mm long. The pin raises the
//! accuracy of every vertex and edge to 9e-4 mm so the arcs are short edges its check reports and
//! its heal squeezes away. scx refuses to finish that body (`EdgeTooShort`: an edge shorter than
//! its accuracy), so the state cannot be formed; the cut itself is held: clean, nothing to heal.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Findings, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{OnItemFailure, heal, items};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn check(b: &Brep) -> Findings {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap())
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn block(corner: Point3, x: Vec3, z: Vec3, size: [f64; 3]) -> Brep {
    let f = Frame::new(corner, z, x).unwrap();
    with_cx(|cx| {
        scx_make::block(&f, [mm(size[0]), mm(size[1]), mm(size[2])], cx)
            .unwrap()
            .body
    })
}

/// The far cylinder cut to its half and then by the 45 degree step, and its volume.
fn defective() -> (Brep, f64) {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let ex = Vec3::new(1.0, 0.0, 0.0);
    let f = Frame::new(Point3::new(120.0, 110.0, 125.0), up, ex).unwrap();
    let cylinder = with_cx(|cx| scx_make::cylinder(&f, mm(25.0), mm(7.0), cx).unwrap().body);
    let half_cut = block(Point3::new(120.0, 80.0, 124.0), ex, up, [30.0, 60.0, 9.0]);
    let half = with_cx(|cx| {
        boolean(&cylinder, &half_cut, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // the box [-5, 5] x [0, 10] x [0, 9] of the placement at (120 - 3.2e-4, 135, 124) with z
    // along (s, s, 0) and x along (-s, s, 0)
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let origin = Point3::new(120.0 - 3.2e-4, 135.0, 124.0);
    let (x, z) = (Vec3::new(-s, s, 0.0), Vec3::new(s, s, 0.0));
    let corner = origin + x * -5.0;
    let step = block(corner, x, z, [10.0, 10.0, 9.0]);
    let cut = with_cx(|cx| boolean(&half, &step, BooleanOp::Subtract, cx).unwrap().body);
    let v0 = volume(&cut);
    (cut, v0)
}

/// Pin `heal_tolerance_defects_squeezes_far_origin_arc_edges_on_cylinder_and_plane` (#25720):
/// scx cannot form the state the pin heals (the accuracy raised past the arcs' length is refused
/// at finish), so the cut itself is held: clean, nothing to heal, the volume kept.
#[test]
fn the_far_origin_arcs_leave_nothing_to_heal() {
    let (b, v0) = defective();
    // scx cannot form the pin's defective state: finishing a body whose edges (3.2e-4 mm
    // arcs) are shorter than the 9e-4 mm accuracy asked of them is refused (`EdgeTooShort`),
    // so the cut's own accuracies stand and its short arcs are clean.
    let before = check(&b);
    assert!(before.is_clean(), "{:?}", before.list);
    assert!(items(&b).is_empty(), "heal items on the clean cut");
    let done =
        with_cx(|cx| heal(&b, OnItemFailure::Collect, cx)).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(done.report.is_clean(), "{:?}", done.report);
    let h = &done.body;
    assert!(check(h).is_clean());
    let v1 = volume(h);
    assert!((v1 - v0).abs() < 1e-3, "volume drifted: {v0} -> {v1}");
}
