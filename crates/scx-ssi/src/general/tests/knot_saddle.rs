// Written for solidcorex. Apache-2.0.
//! A plane crossing a net at a saddle whose node lies on a knot line (row PF3656): the net
//! `z = 0.04 (x - 2.5)^2 - 0.02 (y - 5)^2` over `[0, 10]^2`, the knot `u = 0.25` (the line
//! `x = 2.5`) inserted, and the plane `z = 0`. The crossing is the two lines
//! `y - 5 = ±sqrt(2) (x - 2.5)` crossing at the node `(2.5, 5, 0)`: four arms, two of
//! length `2.5 sqrt(3)` on the near side of the knot line and two of `5 sqrt(3) / sqrt(2)`
//! beyond it.
//!
//! The edge of each piece along the knot line passes through the node, a double root of the
//! edge's seed solve. It refused there, the pair was taken whole for the node with its seeds,
//! and the march traced the one or two arms whose seeds were left, answered with a tight
//! certificate.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::super::{End, Ends, Traced, intersect};
use super::{acc, frame, mm};

/// The crossing's length: two arms of `2.5 sqrt(3)` and two of `5 sqrt(3) / sqrt(2)`.
fn length() -> f64 {
    2.0 * 2.5 * 3.0_f64.sqrt() + 2.0 * 5.0 * 3.0_f64.sqrt() / 2.0_f64.sqrt()
}

/// The next float above `x`, `k` times.
fn up(x: f64, k: u64) -> f64 {
    f64::from_bits(x.to_bits() + k)
}

/// Knots to insert, each with its multiplicity.
type Knots = Vec<(f64, usize)>;

/// The saddle as a bicubic net over the unit square, `x = 10 u`, `y = 10 v`, with the knots
/// `ku` in `u` and `kv` in `v` inserted (each with its multiplicity).
fn saddle(ku: &[(f64, usize)], kv: &[(f64, usize)]) -> Surface {
    let clamped = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    // The cubic Bernstein coefficients of (t - a)^2.
    let sq = |a: f64| {
        [
            a * a,
            a * a - 2.0 * a / 3.0,
            a * a - 4.0 * a / 3.0 + 1.0 / 3.0,
            (1.0 - a) * (1.0 - a),
        ]
    };
    let (a, b) = (sq(0.25), sq(0.5));
    let mut points = Vec::new();
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            let (x, y) = (10.0 * i as f64 / 3.0, 10.0 * j as f64 / 3.0);
            points.push([x, y, 4.0 * ai - 2.0 * bj]);
        }
    }
    let mut s =
        NurbsSurface::new(clamped(), clamped(), Net::new(4, 4, points).unwrap(), None).unwrap();
    for &(t, m) in ku {
        s = s.insert_knot(ParamAxis::U, t, m).unwrap();
    }
    for &(t, m) in kv {
        s = s.insert_knot(ParamAxis::V, t, m).unwrap();
    }
    Surface::Nurbs(Arc::new(s))
}

/// The traced length of every branch, by 4000 chords each.
fn traced_length(t: &Traced) -> f64 {
    let mut len = 0.0;
    for b in &t.branches {
        let d = b.curve.domain();
        let m = 4000;
        let mut last: Option<Point3> = None;
        for i in 0..=m {
            let at = d.min() + (d.max() - d.min()) * f64::from(i) / f64::from(m);
            let side = if i == m {
                Approach::Below
            } else {
                Approach::Above
            };
            let [x, y, z] = b.curve.point(at, side).unwrap();
            let p = Point3::new(x, y, z);
            if let Some(q) = last {
                len += (p - q).length();
            }
            last = Some(p);
        }
    }
    len
}

/// The four arms meet at the one node, with the knot line simple, triple, doubled by a
/// float apart, and crossed by a knot line in `v` through the node (a corner of four
/// pieces); and with the plane 1e-12 below, where the two branches pass within the
/// coincidence of each other at the knot line.
#[test]
fn a_saddle_whose_node_is_on_a_knot_line_has_four_arms() {
    let at = 0.25;
    let cases: [(&str, Knots, Knots, f64); 6] = [
        ("simple", vec![(at, 1)], vec![], 0.0),
        ("triple", vec![(at, 3)], vec![], 0.0),
        ("a float apart", vec![(at, 1), (up(at, 1), 1)], vec![], 0.0),
        (
            "a float apart, plane below",
            vec![(at, 1), (up(at, 1), 1)],
            vec![],
            -1e-12,
        ),
        ("corner", vec![(at, 1)], vec![(0.5, 1)], 0.0),
        (
            "corner, u doubled",
            vec![(at, 2), (up(at, 1), 1)],
            vec![(0.5, 2), (up(0.5, 1), 1)],
            0.0,
        ),
    ];
    let pe = Extent2d::from_bounds(-100.0, -100.0, 100.0, 100.0).unwrap();
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for (name, ku, kv, dz) in cases {
        let plane = Surface::Plane(Plane::new(frame(
            [0.0, 0.0, dz],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        )));
        let net = saddle(&ku, &kv);
        let res = scx_num::units::Resolution::default();
        let t = intersect(
            &plane,
            &pe,
            &net,
            &ne,
            acc(),
            res,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(t.branches.len(), 4, "{name}");
        assert_eq!(t.nodes.len(), 1, "{name}");
        assert!(t.touches.is_empty(), "{name}");
        let at_node = t
            .branches
            .iter()
            .filter(|b| match b.ends {
                Ends::Open { start, end } => {
                    matches!(start, End::Node(0)) || matches!(end, End::Node(0))
                }
                Ends::Closed => false,
            })
            .count();
        assert_eq!(at_node, 4, "{name}: every arm ends at the node");
        let len = traced_length(&t);
        assert!(
            (len - length()).abs() < 1e-5,
            "{name}: length {len} against {}",
            length()
        );
    }
}
