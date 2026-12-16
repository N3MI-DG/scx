// Written for solidcorex. Apache-2.0.
//! A round groove whose tube seam lies along a flat ring of the hub it cuts (pin PR #30838,
//! solidcraft#4280: "check 36, Face Near missing Seam").
//!
//! Pin test: `solidcore-ops/tests/boolean.rs::a_groove_whose_tube_seam_lies_along_a_flat_ring_is_cut`.
//! The hub: the section `(0, -10)`, `(60, -10)`, `(60, 0)`, `(50, 0)`, the arc of radius 50
//! about `(50, 0, 50)` clockwise from `(50, 0)` to `(10, 20)`, `(0, 20)` back to `(0, -10)`
//! (x, z), revolved about z through a whole turn: a flat ring (z = 0, r 50 to 60) that runs
//! tangent into the arc. The groove: a tube of radius 2, the circle about (7, 0, 24) with the
//! axis (0.6, 0, -0.8) and its seam towards +y, swept along the lead-in line from (7, 0, 24) to
//! (10, 0, 20) (along the arc's tangent there), the arc of radius 50 from (10, 0, 20) down to
//! (50, 0, 0), and the ring's line to (66, 0, 0). The tube's profile starts on +y, square to
//! the path's plane, so the seam of every wall lies along the hub's surface: in the ring's
//! plane along the ring. Where the ring ends at r 50 the groove's edge on the ring runs 1.6e-5
//! beside the seam of the tube's torus wall, within the tolerance, and the pin's cut was
//! refused (test 36). The pin's asserts: the cut is Full-clean; the same tube from two half
//! circles, its walls split along +y and -y, cuts to the same volume (1e-7 relative) and is
//! Full-clean; the cut and the hub's common part with the tube make up the hub (1e-7); the hub
//! is Pappus's `2 pi (10 60^2 / 2 + x2 / 2)` to 1e-6 relative (`x2` the integral of the
//! section's `x^2` over `u = z - 50` in `[-50, -30]`, `5000 20 - (50^3 - 30^3) / 3 - 100 s`, `s
//! = [u sqrt(2500 - u^2) / 2 + 1250 asin(u / 50)]` from -50 to -30); and the common part is
//! positive and under the tube's volume `4 pi (5 + 50 (-pi/2 - top) + 16)`, `top = atan2(-30, -40)`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{PathFrame, Shape, Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep, tag: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut scx_brep::op::PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{tag}: {r:?}");
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> Brep {
    run(|cx| boolean(a, b, op, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body
}

#[test]
#[ignore = "PF5040 #30838 SsiRefused"]
fn probe3_a_groove_whose_tube_seam_lies_along_a_flat_ring_is_cut() {
    let p = Point2::new;
    let res = Document::default().resolution();
    // The section in the (x, z) plane, revolved about z: the frame's y axis is the global z.
    let hub = {
        let section = Region::new(
            vec![
                Segment::line(p(0.0, -10.0), p(60.0, -10.0)),
                Segment::line(p(60.0, -10.0), p(60.0, 0.0)),
                Segment::line(p(60.0, 0.0), p(50.0, 0.0)),
                Segment::arc(p(50.0, 50.0), p(50.0, 0.0), p(10.0, 20.0), Sense::Reversed),
                Segment::line(p(10.0, 20.0), p(0.0, 20.0)),
                Segment::line(p(0.0, 20.0), p(0.0, -10.0)),
            ],
            vec![],
            res,
        )
        .unwrap();
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        run(|cx| revolve(&section, &f, Turn::Full, cx))
            .unwrap()
            .body
    };
    let top = (-30.0_f64).atan2(-40.0);
    // The lead-in comes down along the arc's tangent at (10, 20): (0.6, 0, -0.8).
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            PathSeg::Line {
                a: Point3::new(7.0, 0.0, 24.0),
                b: Point3::new(10.0, 0.0, 20.0),
            },
            PathSeg::Arc {
                a: Point3::new(10.0, 0.0, 20.0),
                centre: Point3::new(50.0, 0.0, 50.0),
                axis: Vec3::new(0.0, -1.0, 0.0),
                angle: -FRAC_PI_2 - top,
            },
            PathSeg::Line {
                a: Point3::new(50.0, 0.0, 0.0),
                b: Point3::new(66.0, 0.0, 0.0),
            },
        ])],
    };
    // The profile's plane: through (7, 0, 24), square to the lead-in, its x axis (the seam) +y.
    let plane = Frame::new(
        Point3::new(7.0, 0.0, 24.0),
        Vec3::new(0.6, 0.0, -0.8),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let tube = |segs: Vec<Segment>| {
        let profile = Region::new(segs, vec![], res).unwrap();
        run(|cx| {
            sweep_point_path(
                &profile,
                &plane,
                &path,
                &PathFrame::Shaped(Shape::PLAIN),
                cx,
                &mut Budget::unlimited(),
            )
        })
        .unwrap()
        .body
    };
    let whole = tube(vec![Segment::circle(p(0.0, 0.0), 2.0, Sense::Forward)]);
    let halves = tube(vec![
        Segment::arc(p(0.0, 0.0), p(2.0, 0.0), p(-2.0, 0.0), Sense::Forward),
        Segment::arc(p(0.0, 0.0), p(-2.0, 0.0), p(2.0, 0.0), Sense::Forward),
    ]);
    let cut_whole = cut(&hub, &whole, BooleanOp::Subtract, "cut by the tube");
    full_clean(&cut_whole, "cut by the tube");
    let split = cut(&hub, &halves, BooleanOp::Subtract, "cut by the split tube");
    full_clean(&split, "cut by the split tube");
    let common = cut(&hub, &whole, BooleanOp::Intersect, "common part");
    let (v, v_split, v_common, v_hub) = (
        volume(&cut_whole),
        volume(&split),
        volume(&common),
        volume(&hub),
    );
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-7 * b.abs().max(1.0);
    assert!(
        near(v, v_split),
        "the cut {v}, the cut by the split tube {v_split}"
    );
    assert!(
        near(v + v_common, v_hub),
        "the cut {v} and the common part {v_common}: the hub {v_hub}"
    );
    // The hub by Pappus.
    let s_int = (-30.0 * 40.0 / 2.0 + 1250.0 * (-0.6_f64).asin()) - 1250.0 * (-1.0_f64).asin();
    let x2_int = 5000.0 * 20.0 - (125_000.0 - 27_000.0) / 3.0 - 100.0 * s_int;
    let want_hub = TAU * (10.0 * 60.0 * 60.0 / 2.0 + x2_int / 2.0);
    assert!(
        (v_hub - want_hub).abs() <= 1e-6 * want_hub,
        "the hub {v_hub}, by Pappus {want_hub}"
    );
    let tube_volume = PI * 4.0 * (5.0 + 50.0 * (-FRAC_PI_2 - top) + 16.0);
    assert!(
        v_common > 0.0 && v_common < tube_volume,
        "the common part {v_common}, the tube {tube_volume}"
    );
}
