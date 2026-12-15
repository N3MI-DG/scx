// Written for solidcorex. Apache-2.0.
//! PF3959: the volume of a rod's sliver over a block's top. A rod of radius 2 rises at a slope
//! of 3e-5 through the top, ending 2e-5 over it: the top meets the rod's wall in an angle wave
//! (its `v` the mean plus `c cos t`) whose mean and amplitude are both about the radius over
//! the slope, 66,667, and cancel to the sliver's few millimetres near the wave's turn. Each
//! point of the wall's trim then carries a rounding of about 1.5e-11, which no halving of the
//! trim resolves, and the volume gave up (`Defect(StepControl)`) on the block ∪ rod and on the
//! sliver itself (rod ∩ the slab over the top), both Full-clean. The conic's and the wave's
//! point rounding is now read as the samples' rounding: both measure their closed form with
//! no retry. At a slope of 1e-4 the sliver (an ellipse on the top far above its own size)
//! measured only through the retry chain (`Owed::ScxRetry`); it now measures on the first
//! attempt.
//!
//! The closed form: the rod's slices square to its axis are discs, each cut by the top in a
//! chord, so the part over the top is the integral of the circular segment's area along the
//! axis, its height rising linearly by the slope. solidcore drops the sliver from the union
//! (`bug:rod-sliver-over-top-dropped`).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 2.0;
const L: f64 = 10.0;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The rod of slope `s` along x whose wall's top is about `h` over z = 0 at its far end.
fn rod(s: f64, h: f64, doc: Document) -> Brep {
    let f = frame([0.0, 0.0, -R + h - s * L], [1.0, 0.0, s], [-s, 0.0, 1.0]);
    cylinder(&f, Length::from_mm(R), Length::from_mm(L), &doc)
        .unwrap()
        .body
}

/// The volume over z = 0 of the rod `l` long. Along the axis `a` the disc's segment over the top is
/// `H(a) = R + z0 k + a s` high (`k` the axis's length per unit of x, `z0` the start's height),
/// so the volume is `(F(R) - F(R - H(l))) / s` with `F` the antiderivative of the segment's
/// area in its chord's distance `c` from the centre: `F(c) = R^2 (c acos(c/R) - sqrt(R^2 -
/// c^2)) + (R^2 - c^2)^1.5 / 3`, `F(R) = 0`. Written in the half angle `theta` of the top
/// segment's arc so that nothing cancels: `F(R - H) = R^2 (R (theta - sin theta) - H theta) +
/// R^3 sin^3 theta / 3`.
fn over_top(l: f64, s: f64, h: f64) -> f64 {
    let z0 = -R + h - s * l;
    let k = s.hypot(1.0);
    let top = R + z0 * k + l * s;
    assert!(
        top > 0.0 && R + z0 * k < 0.0,
        "the rod rises through the top"
    );
    let theta = 2.0 * (top / (2.0 * R)).sqrt().asin();
    // theta - sin theta, by its series: theta is about 3e-3.
    let mut term = theta * theta * theta / 6.0;
    let mut less_sin = 0.0;
    for n in 1..8_i32 {
        less_sin += term;
        let m = f64::from(2 * n + 2) * f64::from(2 * n + 3);
        term *= -theta * theta / m;
    }
    let sin = theta.sin();
    let f = R * R * (R * less_sin - top * theta) + R * R * R * sin * sin * sin / 3.0;
    -f / s
}

/// The block from z = `bottom` to `bottom + depth`, 20 by 10 about the rod.
fn slab(bottom: f64, depth: f64, doc: Document) -> Brep {
    let f = frame([-5.0, -5.0, bottom], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mm = Length::from_mm;
    block(&f, [mm(L + 10.0), mm(10.0), mm(depth)], &doc)
        .unwrap()
        .body
}

fn measured(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> scx_mass::Estimate {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, op, &mut cx).unwrap();
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        &got.body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
}

#[test]
fn a_rods_sliver_over_a_top_measures_its_closed_form() {
    for s in [3e-5, 1e-4] {
        let h = 2e-5;
        let doc = Document::default();
        let r = rod(s, h, doc);
        let over = over_top(L, s, h);
        // The block under the top, 2,000, and the rod's sliver over it.
        let union = measured(&slab(-10.0, 10.0, doc), &r, BooleanOp::Union, doc);
        let want = 2000.0 + over;
        assert!(
            (union.value - want).abs() <= union.error.min(1e-11 * want),
            "slope {s}: block ∪ rod {union:?}, want {want}"
        );
        assert_eq!(union.owed, None, "slope {s}: no retry");
        // The sliver alone, rod ∩ the slab over the top.
        let sliver = measured(&slab(0.0, 5.0, doc), &r, BooleanOp::Intersect, doc);
        assert!(
            (sliver.value - over).abs() <= sliver.error.max(1e-11 * over),
            "slope {s}: the sliver {sliver:?}, want {over}"
        );
        assert_eq!(sliver.owed, None, "slope {s}: no retry");
    }
}

/// The review's case on the PF3393 rod family, in its own place: a block 20 by 20 by 10 and a
/// rod from x = 5 starting 1.1e-5 under the top and rising 3e-5 over its length, 1.9e-5 over
/// the top at its far cap. The union is Full-clean and measured `Defect(StepControl)`. Its
/// stated error (1.4e-7) is above the asked 1e-11 of the volume; the value is within 4e-14.
#[test]
fn the_rod_familys_union_with_a_sliver_far_cap_measures_its_closed_form() {
    let (d0, rise) = (-1.1e-5, 3e-5);
    let t = rise / L;
    let doc = Document::default();
    let mm = Length::from_mm;
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let blk = block(&f, [mm(L + 10.0), mm(20.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let f = frame([5.0, 10.0, 10.0 - R + d0], [1.0, 0.0, t], [-t, 0.0, 1.0]);
    let r = cylinder(&f, mm(R), mm(L), &doc).unwrap().body;
    let union = measured(&blk, &r, BooleanOp::Union, doc);
    let want = 4000.0 + over_top(L, t, d0 + t * L);
    assert!(
        (union.value - want).abs() <= union.error.min(1e-11 * want),
        "block ∪ rod {union:?}, want {want}"
    );
    assert_eq!(union.owed, None, "no retry");
}

/// PF3999: the rod family's sliver far caps in every order the review read as NaN (a
/// `Defect(StepControl)` read as no volume, fixed by PF3959's conic rounding): block ∪ rod,
/// rod ∪ block and rod − block, 10 and 100 long, the far cap 4e-6 to 2.01e-5 over the top. Each
/// volume is finite, its error finite, and the closed form within it; no retry owed.
#[test]
fn the_rod_familys_sliver_far_caps_measure_finite_in_every_order() {
    let mm = Length::from_mm;
    for (l, d0, rise) in [
        (10.0, -1.1e-5, 3e-5),
        (10.0, -5e-6, 3e-5),
        (100.0, -9.9e-6, 3e-5),
        (100.0, -1e-6, 1.5e-5),
        (100.0, 0.0, 1.5e-5),
    ] {
        let t = rise / l;
        let doc = Document::default();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let blk = block(&f, [mm(l + 10.0), mm(20.0), mm(10.0)], &doc)
            .unwrap()
            .body;
        let f = frame([5.0, 10.0, 10.0 - R + d0], [1.0, 0.0, t], [-t, 0.0, 1.0]);
        let r = cylinder(&f, mm(R), mm(l), &doc).unwrap().body;
        let over = over_top(l, t, d0 + rise);
        let whole = (l + 10.0) * 200.0;
        for (a, b, op, want, way) in [
            (&blk, &r, BooleanOp::Union, whole + over, "block ∪ rod"),
            (&r, &blk, BooleanOp::Union, whole + over, "rod ∪ block"),
            (&r, &blk, BooleanOp::Subtract, over, "rod − block"),
        ] {
            let got = measured(a, b, op, doc);
            let tag = format!("l {l} d0 {d0} rise {rise} {way}");
            assert!(
                got.value.is_finite() && got.error.is_finite(),
                "{tag}: {got:?}"
            );
            // The stated error is honest but loose at the far cap's slope (the trim's
            // rounding, PF3959: up to 1e-4 at L100); the value itself is within the asked
            // accuracy of the block.
            assert!(
                (got.value - want).abs() <= got.error.min(1e-11 * whole),
                "{tag}: {got:?}, want {want}"
            );
            assert_eq!(got.owed, None, "{tag}: no retry");
        }
    }
}
