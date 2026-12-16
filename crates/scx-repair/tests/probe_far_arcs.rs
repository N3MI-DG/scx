// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own case of #25720 (solidcraft's Repair Part
//! of short edges and zero-length UV trims), `heal_tolerance_defects_squeezes_far_origin_arc_
//! edges_on_cylinder_and_plane`. A cylinder (radius 25, height 7, its base centre at
//! (120, 110, 125), far from the origin) cut to its half by a box and then by a box turned 45
//! degrees whose side passes 3.2e-4 mm from the half's end at (120, 135): two tiny (about
//! 3.2e-4 mm) circular-arc edges are left where the full-turn cylinder meets the vertical and
//! the cap planes, while every neighbouring edge stays at least 3 mm long. With the accuracy of
//! every vertex and edge raised to 9e-4 mm the arcs are short edges the check reports (the
//! pin's `SmEdge::Test #7` and `SmEdgeuse::Test #11`); the heal squeezes them away: no refusal,
//! a clean check, the body closed, its volume within 1e-3 of what it was, no accuracy grown.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Findings, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{OnItemFailure, heal, items};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn recorded(v: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(v)).unwrap(),
        basis: Basis::Measured,
    }))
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

/// The far cylinder cut to its half and then by the 45 degree step, every vertex's and edge's
/// accuracy raised to `9e-4`, and the body's volume before that.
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
    let doc = Document::default();
    let vertices: Vec<_> = cut.vertices().map(|v| v.id()).collect();
    let edges: Vec<_> = cut.edges().map(|e| e.id()).collect();
    let mut d = cut.into_draft();
    for v in vertices {
        d.vertex_mut(v).unwrap().accuracy = recorded(9.0e-4);
    }
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = recorded(9.0e-4);
    }
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, v0)
}

/// Pin `heal_tolerance_defects_squeezes_far_origin_arc_edges_on_cylinder_and_plane` (#25720):
/// the two tiny arcs are found, healed, and the body stays a closed solid of its volume to 1e-3
/// with no accuracy grown.
#[test]
fn the_heal_squeezes_far_origin_arc_edges_on_a_cylinder_and_a_plane() {
    let (b, v0) = defective();
    let before = check(&b);
    assert!(
        !before.is_clean(),
        "expected the short arcs to be found before the heal: {:?}",
        before.list
    );
    assert!(!items(&b).is_empty(), "no heal item for the short arcs");
    let done =
        with_cx(|cx| heal(&b, OnItemFailure::Collect, cx)).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(done.report.is_clean(), "{:?}", done.report);
    let h = &done.body;
    let after = check(h);
    assert!(after.is_clean(), "{:?} {:?}", after.list, after.undecided);
    let v1 = volume(h);
    assert!((v1 - v0).abs() < 1e-3, "volume drifted: {v0} -> {v1}");
    // no accuracy grew
    let mm = |r: Option<&Recorded>| r.map(|r| r.acc.length().mm());
    for v in h.vertices() {
        let was = mm(b.vertex(v.id()).unwrap().accuracy());
        assert!(
            mm(v.accuracy()) <= was,
            "vertex {}: {:?} > {was:?}",
            v.id(),
            v.accuracy()
        );
    }
    for e in h.edges() {
        let was = mm(b.edge(e.id()).unwrap().accuracy());
        assert!(
            mm(e.accuracy()) <= was,
            "edge {}: {:?} > {was:?}",
            e.id(),
            e.accuracy()
        );
    }
}
