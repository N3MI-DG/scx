// Written for solidcorex. Apache-2.0.
//! A rounded through cut whose arc ends on a groove's knife edge (pin PR #30694, the
//! solidcore issue it fixes: a block less a groove less a corner cutter).
//!
//! Pin test: `solidcore/tests/boolean_api.rs::a_corner_cut_whose_arc_ends_on_a_grooves_knife_edge_cuts`.
//! The block `[-10, 10] x [-25, 25] x [0, 150]` less a groove of radius 15 across its side
//! `y = 25`, the cylinder about the line `y = 25, z = 135` along x (length 20, from x = -10).
//! The groove reaches the top `z = 150` at `y = 25` tangent to it, so the block ends there in a
//! knife edge. The tool is the block's corner `x` in `[0, 10]`, `y` in `[15, 25]` outside the
//! circle of radius 10 about `(0, 15)`, swept through the block's height; its arc is tangent to
//! its side `y = 25` at `(0, 25)` on the knife edge. For tool heights 150 and 151, each swept
//! down from the top and up from the bottom, the pin builds the cut with `[faces, edges,
//! vertices] = [9, 21, 14]`, one shell in its material regions, three cylindrical faces (the
//! groove and two of the cutter's wall), a vertex at the groove corner `(0, 25, 150)`, a clean
//! Level2 check, and the volume `150000 - pi 225 / 2 20 - (100 - 25 pi) 150 + overlap`, the
//! overlap `integral over [0, pi/2] of F(h) 10 cos t dt`, `h = 10 (1 - cos t)`, `F(h) = h
//! sqrt(225 - h^2) + 225 asin(h / 15)` (Simpson, 2000 panels), to 1e-6 relative.
//! Swept up from `z = 0` the pin's wall curve on the groove ended at `x = 0.033`, 5.4e-5 off the
//! knife edge, and every face was deleted ("every region of it is void").
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Span, block, cylinder, extrude};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

use crate::probe3_b2_support::{frame, full_clean, mm, run, simpson, volume};

/// The block less the groove, less the corner cutter of the given height swept either way.
fn knife_corner_cut(swept_down: bool, height: f64) -> Brep {
    let doc = Document::default();
    let blk = block(
        &frame([-10.0, -25.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(20.0), mm(50.0), mm(150.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The groove's axis along x, its seam towards +y.
    let groove = cylinder(
        &frame([-10.0, 25.0, 135.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(15.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let blk = run(&blk, &groove, BooleanOp::Subtract, "groove");
    let p = Point2::new;
    let corner = Region::new(
        vec![
            Segment::arc(p(0.0, 15.0), p(10.0, 15.0), p(0.0, 25.0), Sense::Forward),
            Segment::line(p(0.0, 25.0), p(10.0, 25.0)),
            Segment::line(p(10.0, 25.0), p(10.0, 15.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // Swept down: the profile on the top cap, running to z = 0; up: on z = 0 running up.
    let span = if swept_down {
        Span::new(mm(height), mm(0.0))
    } else {
        Span::new(mm(0.0), mm(height))
    };
    let tool = extrude(
        &corner,
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        span,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    run(&blk, &tool, BooleanOp::Subtract, "corner cut")
}

/// The volume of the cut (the pin's closed form).
fn knife_corner_cut_volume() -> f64 {
    let inner = |h: f64| h * (225.0 - h * h).sqrt() + 225.0 * (h / 15.0).asin();
    let f = |t: f64| inner(10.0 * (1.0 - t.cos())) * 10.0 * t.cos();
    let overlap = simpson(f, 0.0, PI / 2.0, 2000);
    150_000.0 - PI * 225.0 / 2.0 * 20.0 - (100.0 - 25.0 * PI) * 150.0 + overlap
}

#[test]
fn probe3_a_corner_cut_whose_arc_ends_on_a_grooves_knife_edge_cuts() {
    let want = knife_corner_cut_volume();
    // At 151 the cutter's cap lies beyond the corner of the groove.
    for (height, swept_down) in [(150.0, true), (150.0, false), (151.0, true), (151.0, false)] {
        let case = format!("tool height {height}, swept down {swept_down}");
        let result = knife_corner_cut(swept_down, height);
        full_clean(&result, &case);
        assert_eq!(
            [
                result.faces().len(),
                result.edges().len(),
                result.vertices().len()
            ],
            [9, 21, 14],
            "{case}"
        );
        assert_eq!(
            result.lumps().count(),
            1,
            "{case}: one shell in the material"
        );
        let corner = Point3::new(0.0, 25.0, 150.0);
        assert!(
            result
                .vertices()
                .any(|v| v.point().distance(corner) <= 1e-5),
            "{case}: the groove corner has no vertex"
        );
        let got = volume(&result);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{case}: volume {got} vs {want}"
        );
    }
}
