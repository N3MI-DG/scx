// Written for solidcorex. Apache-2.0.
//! Point touches dipping under the other operand by less than the resolution (PF3383,
//! PF3384, Brett's 12-12 sub-resolution ruling): the piece thinner than the resolution is
//! removed, named (`FeatureRemoved`) and recorded, never refused; within what the operands
//! cannot tell apart the touch is exact and nothing is warned.
//!
//! PF3383: the block 20 x 20 x 10 of [`crate::point_touch`] and the cylinder of radius 2 leaning
//! up from its end rim's lowest point, the rim's seam vertex at that point. The seam line dips
//! with the wall and crosses the top `lift / a` along it, inside the lens the point stands for;
//! the wall's sections ran from the vertex to that crossing either side of the seam. Main
//! refused them (`LoopSense` at a lean of 2e-6, `Nesting` for the intersection at 0.1), or
//! built the union as one solid with no record, or left two shells touching at the point
//! (`ShellsTouch`). They now build as the rim with its seam elsewhere does: the lens's pieces on
//! the top are the lens, which the point holds.
//!
//! PF3384: a cube of side 5 with one corner pointing straight down, standing on the block's
//! top inside it, on its edge or at its corner, and a block whose lowest edge crosses the
//! block's top edge skew at one point. A corner a hair over the top inside it was left two
//! shells touching (`ShellsTouch`, no lone vertex); a corner under it was cut with no record.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 2.0;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn made_block(f: &Frame, size: [f64; 3]) -> Brep {
    block(f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The block 20 x 20 x 10, its top at z = 10.
fn top_block() -> Brep {
    made_block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [20.0, 20.0, 10.0],
    )
}

/// The cylinder 10 long leaning up at slope `a` from its end rim's lowest point at
/// `(5, 10, 10 + lift)`, the rim's seam vertex at that point.
fn seam_leaning(a: f64, lift: f64) -> Brep {
    let n = fmath::hypot(a, 1.0);
    cylinder(
        &frame(
            [5.0, 10.0, 10.0 + R / n + lift],
            [1.0, 0.0, a],
            [a, 0.0, -1.0],
        ),
        Length::from_mm(R),
        Length::from_mm(10.0 * n),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A cube of side 5 with one corner pointing straight down (its diagonal vertical), that
/// corner at `at`.
fn corner_down(at: [f64; 3]) -> Brep {
    let (s2, s3, s6) = (2f64.sqrt(), 3f64.sqrt(), 6f64.sqrt());
    made_block(
        &frame(
            at,
            [-1.0 / s6, -1.0 / s2, 1.0 / s3],
            [s2 / s3, 0.0, 1.0 / s3],
        ),
        [5.0; 3],
    )
}

/// A block 10 x 4 x 4 whose lowest edge runs along (0, 1, -1) through `at`, over the top
/// block's edge at y = 20, z = 10 when `at` is on it: the two edges meet at one point.
fn edge_across(at: [f64; 3]) -> Brep {
    let r2 = 0.5f64.sqrt();
    let r3 = 3f64.sqrt();
    let x = [0.0, -r2, r2];
    made_block(
        &frame(
            [at[0] - 5.0 * x[0], at[1] - 5.0 * x[1], at[2] - 5.0 * x[2]],
            [-1.0 / r3, 1.0 / r3, 1.0 / r3],
            x,
        ),
        [10.0, 4.0, 4.0],
    )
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

/// The Full check's findings on `b`: none, or exactly the one shared vertex two solids meet
/// at (`shared`, the recorded difference of PF3050).
fn full(b: &Brep, shared: bool, tag: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    if shared {
        assert!(r.undecided.is_empty(), "{tag}: {r:?}");
        assert!(
            matches!(r.list[..], [Finding::VertexNotManifold { pieces: 2, .. }]),
            "{tag}: {r:?}"
        );
    } else {
        assert!(r.is_clean(), "{tag}: {r:?}");
    }
}

/// `x op y` in both orders, each giving `solids` solids of the volume `want` (`want_ba` with
/// the operands swapped), a removal named and recorded with a bound no less than `exact`
/// where `removed`, nothing warned where not, and the Full check as [`full`] reads it.
#[allow(clippy::too_many_arguments)]
fn each_order(
    x: &Brep,
    y: &Brep,
    op: BooleanOp,
    solids: usize,
    [want, want_ba]: [f64; 2],
    removed: Option<f64>,
    shared: bool,
    tag: &str,
) {
    for (p, q, want, order) in [(x, y, want, "ab"), (y, x, want_ba, "ba")] {
        let tag = format!("{tag} {op:?} {order}");
        let done: Done<_> = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let b = &done.body;
        assert_eq!(
            b.regions().filter(|g| g.is_solid()).count(),
            solids,
            "{tag}"
        );
        let v = if solids == 0 { 0.0 } else { volume(b) };
        assert!(
            (v - want).abs() <= 1e-12 * want.max(1.0),
            "{tag}: {v} against {want}"
        );
        if let Some(exact) = removed {
            crate::x::removal_recorded(&done, exact, &tag);
        } else {
            assert!(
                done.report.warnings.is_empty(),
                "{tag}: {:?}",
                done.report.warnings
            );
            assert!(b.removed().is_empty(), "{tag}");
        }
        if solids > 0 {
            full(b, shared && op == BooleanOp::Union, &tag);
        }
    }
}

/// PF3383: the rim's seam vertex at the touch, the rim dipping under the top past what the
/// operands cannot tell apart and under the resolution, at a low lean (2e-6, main's
/// `LoopSense`), a middling one (1e-3, main's one-solid union with no record) and a steep
/// one (0.1, main's `ShellsTouch` at 1e-9 under and `Nesting` deeper). Every operation keeps
/// one side, the lens named and recorded, as with the seam elsewhere.
#[test]
fn a_rim_dipping_under_the_top_with_its_seam_at_the_touch_removes_the_lens() {
    let bx = top_block();
    for (a, lift) in [
        (2e-6, -1e-9),
        (1e-3, -1e-6),
        (1e-3, -5e-6),
        (0.1, -1e-9),
        (0.1, -1e-6),
        (0.1, -5e-6),
    ] {
        let c = seam_leaning(a, lift);
        let vc = PI * R * R * 10.0 * fmath::hypot(a, 1.0);
        let tag = format!("a {a:e} lift {lift:e}");
        let on = |op, solids, want| each_order(&bx, &c, op, solids, want, Some(0.0), false, &tag);
        on(BooleanOp::Union, 2, [4000.0 + vc; 2]);
        on(BooleanOp::Subtract, 1, [4000.0, vc]);
        on(BooleanOp::Intersect, 0, [0.0; 2]);
    }
}

/// The tip of the cube's corner past the top by `d`: slices `3 sqrt(3) / 2 h^2` at `h`.
fn tip(d: f64) -> f64 {
    3f64.sqrt() / 2.0 * d * d * d
}

/// PF3384: the cube's corner inside the top. Over it (1e-9, 1e-6) or on it within what the
/// operands cannot tell apart, an exact touch: the union two solids sharing a lone vertex in
/// the top, Full clean, nothing warned (main: `ShellsTouch`). Under it past that (1e-12 to
/// 5e-6), the tip past the top is gone, named and recorded (main: no record, and
/// `ShellsTouch` at 5e-6).
#[test]
fn a_cube_corner_on_a_blocks_top_builds_the_touch_and_records_a_dip() {
    let bx = top_block();
    for lift in [0.0, 1e-9, 1e-6, -1e-12, -1e-9, -1e-6, -5e-6] {
        let k = corner_down([10.0, 10.0, 10.0 + lift]);
        let removed = (lift < 0.0).then(|| tip(-lift));
        let tag = format!("corner on the top, lift {lift:e}");
        let on = |op, solids, want| each_order(&bx, &k, op, solids, want, removed, false, &tag);
        on(BooleanOp::Union, 2, [4125.0; 2]);
        on(BooleanOp::Subtract, 1, [4000.0, 125.0]);
        on(BooleanOp::Intersect, 0, [0.0; 2]);
    }
}

/// PF3384: the cube's corner on the block's corner, under it by 1e-12 to 5e-6: the tip past
/// the top is named and recorded (main: none). The union keeps the two solids sharing the one
/// vertex (PF3050's recorded form).
#[test]
fn a_cube_corner_dipping_at_a_blocks_corner_records_the_tip() {
    let bx = top_block();
    for lift in [-1e-12, -1e-9, -1e-6, -5e-6] {
        let k = corner_down([20.0, 20.0, 10.0 + lift]);
        let tag = format!("corner on the corner, lift {lift:e}");
        let removed = Some(0.0);
        let on = |op, solids, want| each_order(&bx, &k, op, solids, want, removed, true, &tag);
        on(BooleanOp::Union, 2, [4125.0; 2]);
        on(BooleanOp::Subtract, 1, [4000.0, 125.0]);
        on(BooleanOp::Intersect, 0, [0.0; 2]);
    }
}

/// PF3384: a block's edge crossing the top block's edge skew at one point, exactly: the union
/// two solids sharing the one vertex (PF3050's recorded form), nothing warned; the other
/// operations keep one side whole.
#[test]
fn an_edge_crossing_a_blocks_edge_at_one_point_unites_at_one_vertex() {
    let bx = top_block();
    let k = edge_across([10.0, 20.0, 10.0]);
    let tag = "edge across the edge";
    let on = |op, solids, want| each_order(&bx, &k, op, solids, want, None, true, tag);
    on(BooleanOp::Union, 2, [4160.0; 2]);
    on(BooleanOp::Subtract, 1, [4000.0, 160.0]);
    on(BooleanOp::Intersect, 0, [0.0; 2]);
}
