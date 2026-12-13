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

/// A polynomial in `u` and `v` of degree at most 3 in each: `c[i][j]` multiplies `u^i v^j`.
type Poly = [[f64; 4]; 4];

/// The product of `a` and `b`, of degree at most 3 in each of `u` and `v`.
fn times(a: &Poly, b: &Poly) -> Poly {
    let mut r = [[0.0; 4]; 4];
    for (i, row) in a.iter().enumerate() {
        for (j, x) in row.iter().enumerate() {
            for (k, brow) in b.iter().enumerate() {
                for (l, y) in brow.iter().enumerate() {
                    if *x != 0.0 && *y != 0.0 {
                        r[i + k][j + l] += x * y;
                    }
                }
            }
        }
    }
    r
}

/// `a X + b Y + c`, with `X = u - 0.25` and `Y = v - 0.5` (the node's offsets).
fn line(a: f64, b: f64, c: f64) -> Poly {
    let mut p = [[0.0; 4]; 4];
    p[0][0] = c - 0.25 * a - 0.5 * b;
    p[1][0] = a;
    p[0][1] = b;
    p
}

/// The bicubic net of `z = f(u, v)` over the unit square, `x = 10 u`, `y = 10 v`, with the
/// knots `ku` in `u` and `kv` in `v` inserted.
fn poly_net(f: &Poly, ku: &[(f64, usize)], kv: &[(f64, usize)]) -> Surface {
    // Power to cubic Bernstein coefficients: b_k = sum over i <= k of C(k, i) / C(3, i) a_i.
    const W: [[f64; 4]; 4] = [
        [1.0, 0.0, 0.0, 0.0],
        [1.0, 1.0 / 3.0, 0.0, 0.0],
        [1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0],
        [1.0, 1.0, 1.0, 1.0],
    ];
    let bern = |a: [f64; 4]| -> [f64; 4] {
        core::array::from_fn(|k| (0..4).map(|i| W[k][i] * a[i]).sum())
    };
    let rows: Vec<[f64; 4]> = f.iter().map(|r| bern(*r)).collect();
    let cols: Vec<[f64; 4]> = (0..4)
        .map(|j| bern(core::array::from_fn(|i| rows[i][j])))
        .collect();
    let clamped = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for (j, col) in cols.iter().enumerate() {
            points.push([10.0 * i as f64 / 3.0, 10.0 * j as f64 / 3.0, col[i]]);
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

/// The plane `z = 0` against `net`.
fn against_plane(net: &Surface) -> Result<Traced, crate::SsiError> {
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let pe = Extent2d::from_bounds(-100.0, -100.0, 100.0, 100.0).unwrap();
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    intersect(
        &plane,
        &pe,
        net,
        &ne,
        acc(),
        scx_num::units::Resolution::default(),
        mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// How many branch ends meet each node.
fn arms(t: &Traced) -> Vec<usize> {
    let mut per = vec![0; t.nodes.len()];
    for b in &t.branches {
        if let Ends::Open { start, end } = b.ends {
            for e in [start, end] {
                if let End::Node(k) = e {
                    per[k] += 1;
                }
            }
        }
    }
    per
}

/// Three lines on a net with no knot, two through the node at 20 and 80 degrees and the third
/// at 140 degrees offset from it by `1e-6` and `1e-4` (in `uv`): three crossings within a
/// few thousandths of a millimetre, each proved a node with four arms. Main traced 2 of the
/// 6 arms at `1e-6` (13.06 of 31.84 mm), and at `1e-4` one node of 6 arms with two of none.
/// A crossing node reached by other than four arm ends is refused (row PF3656, knot-review-1
/// fix 2), never answered with the arms found.
#[test]
fn three_crossings_within_thousandths_refuse_rather_than_lose_arms() {
    for delta in [1e-6, 1e-4] {
        let dir = |deg: f64| {
            let t = f64::to_radians(deg);
            (scx_num::fmath::sin(t), -scx_num::fmath::cos(t))
        };
        let f =
            [20.0, 80.0, 140.0]
                .iter()
                .enumerate()
                .fold(line(0.0, 0.0, 1.0), |acc, (k, deg)| {
                    let (a, b) = dir(*deg);
                    times(&acc, &line(a, b, if k == 2 { -delta } else { 0.0 }))
                });
        let r = against_plane(&poly_net(&f, &[], &[]));
        assert!(
            matches!(r, Err(crate::SsiError::Unresolved { .. })),
            "delta {delta}: {r:?}"
        );
    }
}

/// The saddle times `X - 1e-3`: the saddle's node on the knot line `u = 0.25` (none, simple,
/// and a corner with `v = 0.5`), and a straight crossing `1e-3` (0.01 mm) beside it, parallel
/// to the knot line, meeting the saddle's two lines at two more nodes. Nine branches, three
/// nodes of four arms each, the saddle's length plus the line's 10. Main refused the knotted
/// layouts (row PF3656, knot-review-1).
#[test]
fn a_saddle_beside_a_crossing_line_on_its_knot_line_has_three_four_arm_nodes() {
    // 4 X^2 - 2 Y^2.
    let x2 = times(&line(1.0, 0.0, 0.0), &line(1.0, 0.0, 0.0));
    let y2 = times(&line(0.0, 1.0, 0.0), &line(0.0, 1.0, 0.0));
    let sad: Poly =
        core::array::from_fn(|i| core::array::from_fn(|j| 4.0 * x2[i][j] - 2.0 * y2[i][j]));
    let f = times(&sad, &line(1.0, 0.0, -1e-3));
    let layouts: [(&str, Knots, Knots); 3] = [
        ("none", vec![], vec![]),
        ("simple", vec![(0.25, 1)], vec![]),
        ("corner", vec![(0.25, 1)], vec![(0.5, 1)]),
    ];
    for (name, ku, kv) in layouts {
        let t = against_plane(&poly_net(&f, &ku, &kv)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(t.branches.len(), 9, "{name}");
        assert_eq!(arms(&t), [4, 4, 4], "{name}");
        let len = traced_length(&t);
        let truth = length() + 10.0;
        assert!(
            (len - truth).abs() < 1e-5,
            "{name}: length {len} against {truth}"
        );
    }
}
