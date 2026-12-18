// Written for solidcorex. Apache-2.0.
//! PF5474: a net with a pole on the field side is decided on the undivided field first
//! (`field::traced`, module docs "Net pole"). The net is a fan from its pole `P` (the origin,
//! on the plane z = 0) to the segment y = 1, x in [-1, 1], with height
//! `z = k d (d - c)` across it (`d` the distance parameter from the pole side). Its columns
//! across `d` are convex, zero at the pole and at `d = c`, least `-k c^2 / 4` at `d = c / 2`.
//! - Shallow (`k = 1e-3`, `c` from 0 at x = -1 to 0.02 at x = 1: a dip of at most 1e-7 mm
//!   against the tolerance 1e-6 mm, the far side 1e-3 mm off): a contact. The valley proof on
//!   `g` answers the fan by its floor at `d = c / 2` (y <= 0.01). The quotient off the pole,
//!   `k (d - c)`, whose pole row `-k c` touches zero at x = -1 (as rig 1207's corner fill's does
//!   at its edge 21), was traced alone and read the second zero at `d = c` (y to 0.02) as a
//!   crossing.
//! - Deep (`k = 1`, `c = 1/2`, a dip of 1/16 mm): a crossing at `d = 1/2` (y = 1/2), as before.
//! - A plane through the pole across the fan (`z = d (x)`, the pole's own row of `g / d`
//!   changing sign): one crossing through `P` along x = 0, as before.
//!
//! Each with the pole at either end of `v` (the chart reversed).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::{Traced, intersect};
use super::rims::res;

/// The fan with height `z(x, d)` (quadratic in `d`, zero at the pole), its pole at `v = 0`,
/// or at `v = 1` when `flip`.
fn fan(z: impl Fn(f64, f64) -> f64, flip: bool) -> Surface {
    let mut pts = vec![];
    for x in [-1.0, 1.0] {
        // Bernstein controls of `d -> (d x, d, z(x, d))` over d in [0, 1], degree 2.
        let z1 = 2.0 * z(x, 0.5) - 0.5 * (z(x, 0.0) + z(x, 1.0));
        let mut col = vec![
            [0.0, 0.0, z(x, 0.0)],
            [0.5 * x, 0.5, z1],
            [x, 1.0, z(x, 1.0)],
        ];
        if flip {
            col.reverse();
        }
        pts.extend(col);
    }
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(2, 3, pts).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

fn cut(ns: &Surface) -> Traced {
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let fs = Surface::Plane(Plane::new(Frame::WORLD));
    let fe = Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap();
    let acc = [scx_num::units::Accuracy::ZERO; 2];
    intersect(
        ns,
        &ne,
        &fs,
        &fe,
        acc,
        res(),
        res().approx(),
        &mut Budget::new(1 << 26),
        &Stop::new(),
    )
    .unwrap()
}

/// The `y` of every branch's points at eleven parameters.
fn ys(t: &Traced) -> Vec<f64> {
    t.branches
        .iter()
        .flat_map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            let over = Extent1d::new(lo, hi).unwrap();
            (0..=10).map(move |i| {
                let s = over.evaluate(f64::from(i) / 10.0);
                b.curve.point(s, Approach::Above).unwrap()[1]
            })
        })
        .collect()
}

#[test]
fn a_shallow_dip_beside_a_pole_on_the_field_side_is_a_contact() {
    let k = 1e-3;
    let c = |x: f64| 0.01 * (x + 1.0);
    for flip in [false, true] {
        let t = cut(&fan(|x, d| k * d * (d - c(x)), flip));
        let ys = ys(&t);
        assert!(!ys.is_empty(), "flip {flip}: {t:?}");
        // The floor at d = c / 2, never the second zero at d = c alone.
        assert!(
            ys.iter().all(|&y| (-1e-6..0.012).contains(&y)),
            "flip {flip}: {ys:?}"
        );
    }
}

#[test]
fn a_deep_dip_beside_a_pole_on_the_field_side_is_a_crossing() {
    for flip in [false, true] {
        let t = cut(&fan(|_, d| d * d - 0.5 * d, flip));
        let ys = ys(&t);
        assert!(!ys.is_empty(), "flip {flip}: {t:?}");
        assert!(
            ys.iter().all(|y| (y - 0.5).abs() < 1e-6),
            "flip {flip}: {ys:?}"
        );
    }
}

#[test]
fn a_crossing_through_a_pole_on_the_field_side_stays_a_crossing() {
    for flip in [false, true] {
        let t = cut(&fan(|x, d| d * x * 0.5, flip));
        assert!(!t.branches.is_empty(), "flip {flip}: {t:?}");
        for b in &t.branches {
            let (lo, hi) = b.curve.knot_vector().ends();
            let over = Extent1d::new(lo, hi).unwrap();
            for i in 0..=10 {
                let p = b
                    .curve
                    .point(over.evaluate(f64::from(i) / 10.0), Approach::Above)
                    .unwrap();
                assert!(p[0].abs() < 1e-6 && p[2].abs() < 1e-6, "flip {flip}: {p:?}");
            }
        }
    }
}

/// The points of every branch at 201 parameters.
fn points(t: &Traced) -> Vec<[f64; 3]> {
    t.branches
        .iter()
        .flat_map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            let over = Extent1d::new(lo, hi).unwrap();
            (0..=200).map(move |i| {
                let p = b
                    .curve
                    .point(over.evaluate(f64::from(i) / 200.0), Approach::Above)
                    .unwrap();
                [p[0], p[1], p[2]]
            })
        })
        .collect()
}

/// The fan's point at `x` along its far segment and `d` from the pole.
fn at(x: f64, d: f64) -> [f64; 3] {
    [d * x, d, 0.0]
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let [a, b, c] = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (a * a + b * b + c * c).sqrt()
}

/// A rim of the fan lying on the plane beside the pole (`z = d (x + 1) / 2`: the side x = -1
/// on the plane, as a revolution's bounding meridian on a plane through its axis, the
/// joined sweep past a bend's axis): that side is a curve of both surfaces, the rim run from
/// the pole to (-1, 1, 0), never a strip collapsed into the pole. Every other column rises
/// from the pole, so the rim is the whole answer.
#[test]
fn a_rim_on_the_field_side_beside_a_pole_is_its_rim_run() {
    for flip in [false, true] {
        let t = cut(&fan(|x, d| 0.5 * d * (x + 1.0), flip));
        let ps = points(&t);
        assert!(!ps.is_empty(), "flip {flip}: {t:?}");
        for p in &ps {
            assert!(
                p[2].abs() < 1e-6 && (p[0] + p[1]).abs() < 1e-6,
                "flip {flip}: {p:?}"
            );
        }
        // The run reaches the far corner, not only the pole.
        assert!(
            ps.iter().any(|p| dist(*p, [-1.0, 1.0, 0.0]) < 1e-6),
            "flip {flip}: {ps:?}"
        );
    }
}

/// The second zero near the far edge (t2's low-`u` far-edge zero, rig 1207's u = 1/64 column
/// with its off-pole zero at d ~ 0.85): `z = k d (d - c)` with `c` from 0.8 to 0.9 and
/// `k = 1e-6` (a dip of at most 2.1e-7 mm against the tolerance 1e-6 mm): a contact, answered
/// by the floor at `d = c / 2` (y in [0.4, 0.45]), every point on the plane within the
/// tolerance, never the zero at `d = c` traced as a crossing.
#[test]
fn a_shallow_zero_near_the_far_edge_beside_a_pole_is_a_contact() {
    let k = 1e-6;
    let c = |x: f64| 0.85 + 0.05 * x;
    for flip in [false, true] {
        let t = cut(&fan(|x, d| k * d * (d - c(x)), flip));
        let ps = points(&t);
        assert!(!ps.is_empty(), "flip {flip}: {t:?}");
        for p in &ps {
            assert!(p[2].abs() < 1e-6, "flip {flip}: {p:?}");
            assert!(
                (0.4 - 1e-6..0.45 + 1e-6).contains(&p[1]),
                "flip {flip}: {p:?}"
            );
        }
    }
}

/// The transition (t2 1218k: rig 1207's columns turn from concave to convex across `u`, the
/// far edge changing sign apart from that turn): `z = k d (d x - 1/10)`, `k = 1e-7`. Columns
/// with x < 0 are concave and negative off the pole; with x > 1/10 they hold a second zero
/// `d* = 1 / (10 x)`, which leaves the far edge at x = 1/10; between, the far edge is
/// negative. Every column lies within the tolerance (least value `-k (1 - x) / 10 >= -2.2e-7`
/// mm), so it is a contact: the fan builds, every point of the answer lies on the plane
/// within the tolerance, its far-edge end joined (the answer reaches the far edge near
/// x = 1/10 or is one piece with the pole), and the band bound holds: each exact zero
/// `(x, d*)` lies within its own column's distance from the floor `d* / 2` (in space,
/// `d* / 2 |S_d|`, `|S_d| = sqrt(1 + x^2)`) of a point of the answer.
#[test]
fn a_contact_across_the_transition_beside_a_pole_keeps_its_band() {
    let k = 1e-7;
    for flip in [false, true] {
        let t = cut(&fan(|x, d| k * d * (d * x - 0.1), flip));
        let ps = points(&t);
        assert!(!ps.is_empty(), "flip {flip}: {t:?}");
        for p in &ps {
            assert!(p[2].abs() < 1e-6, "flip {flip}: {p:?}");
        }
        for i in 1..=9 {
            let x = 0.1 + 0.1 * f64::from(i);
            let ds = 0.1 / x;
            let zero = at(x, ds);
            let band = 0.5 * ds * (1.0 + x * x).sqrt();
            let near = ps
                .iter()
                .map(|&p| dist(p, zero))
                .fold(f64::INFINITY, f64::min);
            // 201 points per branch: half a spacing of slack along the answer.
            assert!(near <= band + 0.01, "flip {flip}: x {x}, {near} > {band}");
        }
    }
}
