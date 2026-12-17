// Written for solidcorex. Apache-2.0.
//! SolidCraft's `feature-plastic` `a_wrap_carries_on_onto_a_tangent_plane_a_cut_has_notched`
//! (#21423's case table; batch D10, row PF5057), restated over `emboss_cylinder`: a block x 0
//! to 15, y -10 to 10, z 0 to 20 with a round end (the half cylinder of radius 10 about z on
//! x <= 0), a notch 2 x 2 cut at the top of its flat side y = -10 (x 10 to 12, z 17 up), clear
//! of the profile. The sketch touches the round end at x = -10, its x running round the wall
//! towards -y and its y up z; the rectangle u 12 to 20, v -3 to 3 (z 7 to 13) runs off the
//! round end at its seam with the flat side, `u = 5 pi`, onto that side. Raised or sunk by
//! `depth`, it wraps onto the round end, adding `(5 pi - 12) 6 |rr^2 - 100| / 20`
//! (`rr = 10 + depth`), and carries on onto the flat side as a prism, `depth (20 - 5 pi) 6`.
//!
//! scx's wrap refuses a profile reaching the wall's side (`CrossesEdge`: the pin's strip across
//! a tangent plane is not built), so the test is ignored until it is.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::emboss::{CylinderEmboss, emboss_cylinder};
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The box from `lo` to `hi`.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
    block(&frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), size, &doc())
        .unwrap()
        .body
}

/// SolidCraft's `round_ended(15)` with the notch at x 10 to 12.
fn notched() -> Brep {
    let end = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = op(
        &cuboid([0.0, -10.0, 0.0], [15.0, 10.0, 20.0]),
        &end,
        BooleanOp::Union,
    );
    op(
        &body,
        &cuboid([10.0, -11.0, 17.0], [12.0, -9.0, 21.0]),
        BooleanOp::Subtract,
    )
}

#[test]
#[ignore = "PF5057 D10: scx's wrap does not carry on onto a tangent plane (CrossesEdge); row requested"]
fn a_wrap_carries_on_onto_a_tangent_plane_a_cut_has_notched() {
    let seam = 5.0 * PI;
    let body = notched();
    let before = vol(&body);
    let rect = [[12.0, -3.0], [20.0, -3.0], [20.0, 3.0], [12.0, 3.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (rect[i], rect[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let regions = [Region::new(segs, Vec::new(), doc().resolution()).unwrap()];
    // outward at x = -10: x round the wall towards -y, y up z
    let plane = frame([-10.0, 0.0, 10.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    for depth in [0.5, -0.5] {
        let e = CylinderEmboss {
            regions: &regions,
            plane,
            at: None,
            depth,
        };
        let out = with_cx(|cx| emboss_cylinder(&body, &e, cx))
            .unwrap_or_else(|e| panic!("depth {depth}: {e:?}"));
        let out = out.body.body();
        let rr: f64 = 10.0 + depth;
        let want = depth.signum() * (seam - 12.0) * 6.0 * (rr * rr - 100.0).abs() / 20.0
            + depth * (20.0 - seam) * 6.0;
        let change = vol(out) - before;
        assert!(
            (change - want).abs() < 1e-6,
            "depth {depth}: {change} vs {want}"
        );
        let report = with_cx(|cx| scx_check::check(out, cx, scx_check::Scope::Import)).unwrap();
        assert_eq!(report.class, scx_check::Class::Solid, "{report:?}");
    }
}
