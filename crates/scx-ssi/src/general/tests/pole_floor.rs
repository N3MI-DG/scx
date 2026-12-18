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
