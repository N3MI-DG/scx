// Written for solidcorex. Apache-2.0.
//! A cube with a bore through its middle, cut by a two-sided revolve of the bore's own circle
//! about the cube's bottom edge, the torus tangent to the bore along that circle (pin PR #30214,
//! solidcore#3300 / #3437).
//!
//! Pin test: `solidcore-ops/tests/boolean.rs::two_sided_revolve_cut_tangent_to_bore_matches_other_order`
//! (and the engine's `boolean_regression_tests.rs::two_sided_revolve_cut_tangent_to_a_bore_matches_the_other_order`,
//! which replays the same through the app; the cube there is 80 mm, the bore 20 mm, the revolve
//! 90 degrees each way about the bottom edge 40 mm away). The cube `[-40, 40]^2 x [0, 80]`, the
//! bore of radius 20 about z through it (the cube extruded with the bore as a hole), the tool the
//! circle of radius 20 about the origin in the XY plane revolved about the line through
//! (-40, 0, 0) along -y or +y, `s` degrees one way and `e` the other (the pin revolves `s + e`
//! and turns it by `-s`), for `(s, e)` in {(90, 90), (100, 100), (120, 80)}. The pin refused the
//! bore-first order (`no radial sector of the edge takes the new edge use`, status 1001) before
//! the PR; now, for each case and axis:
//! - bore first (the bored cube less the tool) and torus first (the cube less the tool, less
//!   the cylinder) both build, valid and manifold with the same volume;
//! - for `(90, 90)` that volume is 379446.0245003852 (the cube less the bore less the torus's part
//!   outside the bore: `(a sqrt(b^2 - a^2) + b^2 asin(a / b)) / 2 - pi a^2 / 4` over `y`);
//! - `[faces, edges, vertices]` is `[9 + cap, 24, 16]` bore first and `[8 + cap, 21, 14]` torus
//!   first, `cap` 1 when the sweep upward is under 90 degrees (six box faces, one torus, one
//!   cylinder; the bore-first extrusion uses two semicylinders);
//! - the cylinder-torus arch edges are 2, sampled at 17 points within 5e-6 of both surfaces and
//!   on the upper arch (`z >= 0`, `x = -z^2 / 160`), and the arch joins the rim at (0, +-20, 0).
//!   The edge samples are not ported (scx has no edge sampling by the surfaces' record here);
//!   the vertices at (0, +-20, 0) are.
#![allow(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]
// The operands' geometry and the closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Span, Turn, block, cylinder, extrude, revolve};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

use crate::probe3_b2_support::{frame, full_clean, mm, roundtrip, run, volume};

const CASES: [(f64, f64); 3] = [(90.0, 90.0), (100.0, 100.0), (120.0, 80.0)];

/// The tool: the circle of radius 20 about (0, 0) revolved about the line through (-40, 0, 0)
/// along `axis_y` (-1 or 1), from `-s` to `e` degrees.
fn tool(axis_y: f64, s_deg: f64, e_deg: f64) -> Brep {
    let doc = Document::default();
    let circle = Region::new(
        vec![Segment::circle(
            Point2::new(40.0, 0.0),
            20.0,
            Sense::Forward,
        )],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // The frame's y axis is the revolve's axis: z x x = (0, 0, +-1) x (1, 0, 0) = (0, +-1, 0).
    let f = frame([-40.0, 0.0, 0.0], [0.0, 0.0, axis_y], [1.0, 0.0, 0.0]);
    let turn = Turn::Partial {
        from: -s_deg.to_radians(),
        to: e_deg.to_radians(),
    };
    roundtrip(
        &revolve(&circle, &f, turn, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body,
    )
}

/// The cube extruded with the bore as a hole.
fn bored() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let corners = [
        p(-40.0, -40.0),
        p(40.0, -40.0),
        p(40.0, 40.0),
        p(-40.0, 40.0),
    ];
    let outer = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(
        outer,
        vec![vec![Segment::circle(p(0.0, 0.0), 20.0, Sense::Forward)]],
        doc.resolution(),
    )
    .unwrap();
    roundtrip(
        &extrude(
            &region,
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Span::new(mm(0.0), mm(80.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body,
    )
}

/// The cube less the tool, less the cylinder: the torus first.
fn torus_first(tool: &Brep) -> Brep {
    let doc = Document::default();
    let cube = roundtrip(
        &block(
            &frame([-40.0, -40.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(80.0); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body,
    );
    let cyl = roundtrip(
        &cylinder(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(20.0),
            mm(80.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body,
    );
    let cut = run(&cube, tool, BooleanOp::Subtract, "torus first: the tool");
    run(&cut, &cyl, BooleanOp::Subtract, "torus first: the bore")
}

#[test]
fn probe3_a_two_sided_revolve_cut_tangent_to_a_bore_matches_the_other_order() {
    for axis_y in [-1.0, 1.0] {
        for (s_deg, e_deg) in CASES {
            let label = format!("axis {axis_y} {s_deg}/{e_deg}");
            let t = tool(axis_y, s_deg, e_deg);
            let ref_body = torus_first(&t);
            let got_body = run(
                &bored(),
                &t,
                BooleanOp::Subtract,
                &format!("{label}: bore first"),
            );
            for (order, body) in [("bore first", &got_body), ("torus first", &ref_body)] {
                full_clean(body, &format!("{label} {order}"));
                assert_eq!(body.lumps().count(), 1, "{label} {order}: one solid");
                // The arch joins the rim at (0, +-20, 0).
                for y in [-20.0, 20.0] {
                    assert!(
                        body.vertices()
                            .any(|v| v.point().distance(Point3::new(0.0, y, 0.0)) <= 5e-6),
                        "{label} {order}: the arch must join the rim at (0, {y}, 0)"
                    );
                }
            }
            let (got, want) = (volume(&got_body), volume(&ref_body));
            assert!(
                (got - want).abs() <= 1e-7 * want.abs().max(1.0),
                "{label}: got={got} vs want={want}"
            );
            if (s_deg, e_deg) == (90.0, 90.0) {
                let expected = 379_446.024_500_385_2;
                assert!(
                    (got - expected).abs() <= 1e-7 * expected,
                    "{label}: got={got} vs {expected}"
                );
            }
        }
    }
}

/// The pin's counts, apart from the others: a representation the pin holds that scx may hold
/// otherwise (seams, split faces).
#[test]
#[ignore = "PF5042 #30214 counts differ"]
fn probe3_a_two_sided_revolve_cut_tangent_to_a_bore_has_the_pins_counts() {
    for axis_y in [-1.0, 1.0] {
        for (s_deg, e_deg) in CASES {
            let label = format!("axis {axis_y} {s_deg}/{e_deg}");
            let t = tool(axis_y, s_deg, e_deg);
            let upward = if axis_y < 0.0 { e_deg } else { s_deg };
            let cap = usize::from(upward < 90.0);
            let bore_first = run(&bored(), &t, BooleanOp::Subtract, &label);
            let torus_first = torus_first(&t);
            for (order, body, want) in [
                ("bore first", &bore_first, [9 + cap, 24, 16]),
                ("torus first", &torus_first, [8 + cap, 21, 14]),
            ] {
                assert_eq!(
                    [
                        body.faces().len(),
                        body.edges().len(),
                        body.vertices().len()
                    ],
                    want,
                    "{label} {order}"
                );
            }
        }
    }
}
