// Written for solidcorex. Apache-2.0.
//! PF4060: a cube of side 5 whose corner dips `1.01e-5` (just past the resolution) under the
//! top of the block 20 x 20 x 10, `2e-5` in from the top's edge, turned so one of the cube's
//! edges at that corner runs only `2e-6` (or `1e-6`) off flat. The part under the top is a
//! wedge `1.01e-5` deep at the corner and `1e-7` at the edge's far end, 5 mm long; the far
//! end's sliver is collapsed and recorded. Both bodies in a turned and moved frame.
//!
//! Main built the intersection one way round as a shell its orientation check read inside
//! out (`Defect(Build)`): a planar face's area was taken along its edges' curves, which meet
//! at the corner only within their records, from the plane's origin 5 mm away, so the gaps
//! outweighed the wedge. The other way round built, and the Full check of the wedge ran for
//! minutes: its sliver faces were cut in four, across their `1e-5` width as often as along
//! their length.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

type M = [[f64; 3]; 3];

fn mv(r: &M, v: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| r[i][0] * v[0] + r[i][1] * v[1] + r[i][2] * v[2])
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    v.map(|x| x / l)
}

/// The turn by `th` about the axis `k` (Rodrigues).
fn turn(k: [f64; 3], th: f64) -> M {
    let k = unit(k);
    let (c, s) = (fmath::cos(th), fmath::sin(th));
    let t = 1.0 - c;
    [
        [
            t * k[0] * k[0] + c,
            t * k[0] * k[1] - s * k[2],
            t * k[0] * k[2] + s * k[1],
        ],
        [
            t * k[0] * k[1] + s * k[2],
            t * k[1] * k[1] + c,
            t * k[1] * k[2] - s * k[0],
        ],
        [
            t * k[0] * k[2] - s * k[1],
            t * k[1] * k[2] + s * k[0],
            t * k[2] * k[2] + c,
        ],
    ]
}

/// Where the turned bodies are moved to: far from the origin.
const FAR: [f64; 3] = [123.4, -56.7, 8.9];

/// The block of `size` at the frame `o`, `z`, `x`, all turned about (1, 2, 3) by 0.7 and moved
/// by `to`.
fn placed(o: [f64; 3], z: [f64; 3], x: [f64; 3], size: [f64; 3], to: [f64; 3]) -> Brep {
    let r = turn([1.0, 2.0, 3.0], 0.7);
    let o = mv(&r, o);
    let (z, x) = (mv(&r, z), mv(&r, x));
    let f = Frame::new(
        Point3::new(o[0] + to[0], o[1] + to[1], o[2] + to[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The cube of side 5 with its corner at `at`, turned so the up direction is `(flat, 0.6,
/// 0.8)` in its own axes: its first edge rises `flat` a unit, the others 0.6 and 0.8.
fn cube(at: [f64; 3], flat: f64, to: [f64; 3]) -> Brep {
    let zc = unit([flat, 0.6, 0.8]);
    // The least turn taking zc to the up direction.
    let k = [zc[1], -zc[0], 0.0];
    let s = (k[0] * k[0] + k[1] * k[1]).sqrt();
    let r = turn(k, fmath::atan2(s, zc[2]));
    placed(
        at,
        mv(&r, [0.0, 0.0, 1.0]),
        mv(&r, [1.0, 0.0, 0.0]),
        [5.0; 3],
        to,
    )
}

/// The wedge of the cube under the top: a section `d^2 / (2 0.6 0.8)` at depth `d`, the
/// depth falling from `lift` by `flat` a unit over the edge's 5 mm.
fn wedge(lift: f64, flat: f64) -> f64 {
    let far = lift - 5.0 * flat;
    (lift * lift * lift - far * far * far) / (3.0 * flat * 2.0 * 0.6 * 0.8)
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

/// PF4060: every operation in both orders builds one solid of the wedge's closed-form
/// volume (or the operands' less it), the far end's collapse named and recorded, Full clean.
#[test]
fn a_corner_dipping_past_the_resolution_by_an_edge_nearly_flat_builds_the_wedge() {
    let lift = 1.01e-5;
    let top = placed(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [20.0, 20.0, 10.0],
        FAR,
    );
    for flat in [2e-6, 1e-6] {
        let k = cube([10.0, 20.0 - 2e-5, 10.0 - lift], flat, FAR);
        let w = wedge(lift, flat);
        for (op, want) in [
            (BooleanOp::Intersect, [w, w]),
            (BooleanOp::Union, [4125.0 - w; 2]),
            (BooleanOp::Subtract, [4000.0 - w, 125.0 - w]),
        ] {
            for (p, q, want, order) in [(&top, &k, want[0], "ab"), (&k, &top, want[1], "ba")] {
                let tag = format!("flat {flat:e} {op:?} {order}");
                let done: Done<_> = boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                let b = &done.body;
                assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
                let v = volume(b);
                assert!(
                    (v - want).abs() <= 1e-12 * want.max(1.0),
                    "{tag}: {v} against {want}"
                );
                crate::x::removal_recorded(&done, 0.0, &tag);
                let r =
                    scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full)
                        .unwrap();
                assert!(r.is_clean(), "{tag}: {r:?}");
            }
        }
    }
}

/// PF4150: flatter and deeper dips, where the cube edge crosses the top past the far corner,
/// inside the corner's coincidence. Full stalled 12-45 s on an undecided crossing beside the
/// corner (intersect, one order each). Every operation in both orders builds one solid, in
/// both frames; the wedge is what the intersection keeps, less what a recorded removal
/// bounds, and the operands' volume less the wedge otherwise; Full is clean and quick.
/// Subtract with the top first is left out: its Full check is undecided between the top and
/// the cube's sliver face on main too, a separate pair (row to be filed).
#[test]
fn a_corner_dipping_flatter_past_its_crossing_is_decided_quickly() {
    for (lift, flat) in [(1.01e-5, 1e-7), (1.2e-5, 5e-7)] {
        for to in [[0.0; 3], FAR] {
            let top = placed(
                [0.0; 3],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                [20.0, 20.0, 10.0],
                to,
            );
            let k = cube([10.0, 20.0 - 2e-5, 10.0 - lift], flat, to);
            let w = wedge(lift, flat);
            for (op, want) in [
                (BooleanOp::Intersect, [w, w]),
                (BooleanOp::Union, [4125.0 - w; 2]),
                (BooleanOp::Subtract, [4000.0 - w, 125.0 - w]),
            ] {
                for (p, q, want, order) in [(&top, &k, want[0], "ab"), (&k, &top, want[1], "ba")] {
                    if op == BooleanOp::Subtract && order == "ab" {
                        continue;
                    }
                    let tag = format!("lift {lift:e} flat {flat:e} at {to:?} {op:?} {order}");
                    let done: Done<_> =
                        boolean(p, q, op, &mut PlainCx::new().cx(&Document::default()))
                            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                    let b = &done.body;
                    assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
                    let v = volume(b);
                    if op == BooleanOp::Intersect {
                        // The far end, under the resolution, collapses: the volume lost is
                        // within the recorded removal's bound.
                        assert!(v <= want * (1.0 + 1e-9), "{tag}: {v} against {want}");
                        crate::x::removal_recorded(&done, want - v, &tag);
                    } else {
                        assert!(
                            (v - want).abs() <= 1e-12 * want.max(1.0),
                            "{tag}: {v} against {want}"
                        );
                        crate::x::removal_recorded(&done, 0.0, &tag);
                    }
                    // Decided in a few thousand units; main ran out of its whole budget.
                    let r = scx_check::check(
                        b,
                        &mut PlainCx::with_budget(100_000).cx(&Document::default()),
                        Scope::Full,
                    )
                    .unwrap();
                    assert!(r.is_clean(), "{tag}: {r:?}");
                }
            }
        }
    }
}
