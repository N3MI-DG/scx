// Written for solidcorex. Apache-2.0.
//! The ruled double curve (`ruled`, row PF5490) on sheets whose meets are known in closed
//! form: `A(u) = (u, 0, 0)` and `B(u) = (f(u), 1, g(u))`, where `G = det[A[u, w], D(u),
//! D[u, w]] = g[u, w]`, so rulings `u < w` meet iff `g(u) = g(w)`, at `l = m = 1 / (1 -
//! f[u, w])` (`y = l` on both).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, powi};
use scx_num::interval::Ivl;
use scx_nurbs::KnotVector;

use crate::ruled::{ArcEnd, DoubleCurve, Event, double_curve};
use crate::{Net, NurbsSurface};

/// The Bézier control points on `[a, b]` of the polynomial with power coefficients `c`
/// (`c[i]` of `u^i`, each a point), of degree `c.len() - 1`.
fn bezier(c: &[[f64; 3]], a: f64, b: f64) -> Vec<[f64; 3]> {
    let n = c.len() - 1;
    let binom = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    let h = b - a;
    // coefficients in t, u = a + h t
    let mut ct = vec![[0.0; 3]; n + 1];
    for (i, ci) in c.iter().enumerate() {
        for (j, ctj) in ct.iter_mut().enumerate().take(i + 1) {
            let f = binom(i, j) * powi(a, (i - j) as i32) * powi(h, j as i32);
            for (x, y) in ctj.iter_mut().zip(ci) {
                *x += f * y;
            }
        }
    }
    (0..=n)
        .map(|k| {
            let mut p = [0.0; 3];
            for (j, ctj) in ct.iter().enumerate().take(k + 1) {
                let f = binom(k, j) / binom(n, j);
                for (x, y) in p.iter_mut().zip(ctj) {
                    *x += f * y;
                }
            }
            p
        })
        .collect()
}

/// The sheet of rails `A` and `B` (power coefficients, one degree) over `[a, b]`.
fn sheet(ca: &[[f64; 3]], cb: &[[f64; 3]], a: f64, b: f64) -> NurbsSurface<3> {
    let (pa, pb) = (bezier(ca, a, b), bezier(cb, a, b));
    let n = pa.len() - 1;
    let mut knots = vec![a; n + 1];
    knots.extend(vec![b; n + 1]);
    let u = KnotVector::new(n, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = pa.iter().zip(&pb).flat_map(|(p, q)| [*p, *q]).collect();
    NurbsSurface::new(u, v, Net::new(n + 1, 2, points).unwrap(), None).unwrap()
}

fn traced(s: &NurbsSurface<3>) -> DoubleCurve {
    double_curve(s, &mut Budget::new(5_000_000), &Stop::new()).unwrap()
}

fn holds(x: Ivl, v: f64) -> bool {
    x.lo <= v && v <= x.hi
}

/// `A = (u, 0, 0)`, `B = (-u, 1, c u^2)`: `G = c (u + w)`, so rulings `u` and `-u` meet, at
/// `l = m = 1/2` (the point `(0, 1/2, c u^2 / 2)`), and nowhere else. At `u = 0` the torsal
/// `det[A', D, D'] = 0` with `l = 1/2`, `k = 0`, and the cross-cap determinant
/// `det[D, D', S_uu + 2 k D'] = 2 c`: a pinch. Over `[-1, 1.5]` the one arc runs from the pinch to the first ruling
/// (`u = -1`, `w = 1`). The domain is not symmetric, so no corner of the cover falls on the
/// curve.
#[test]
fn rulings_u_and_minus_u_meet_at_half_with_a_pinch_at_zero() {
    let c = 1.0;
    let s = sheet(
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]],
        &[[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, c]],
        -1.0,
        1.5,
    );
    let dc = traced(&s);
    assert!(dc.is_complete(), "{:?}", dc.unresolved);
    assert_eq!(dc.arcs.len(), 1, "{:?}", dc.arcs);
    assert!(dc.triples.is_empty());
    let arc = &dc.arcs[0];
    for p in &arc.pieces {
        assert!(
            p.at.u.lo + p.at.w.lo <= 0.0 && 0.0 <= p.at.u.hi + p.at.w.hi,
            "{p:?}"
        );
        assert!(holds(p.l, 0.5) && holds(p.m, 0.5), "{p:?}");
    }
    let ends = arc.ends.unwrap();
    let mut pinch = 0;
    let mut station = 0;
    for e in ends {
        let ArcEnd::Event(i) = e else {
            panic!("open end {ends:?}")
        };
        match &dc.events[i] {
            Event::Pinch { u, l, k, cross_cap } => {
                assert!(
                    holds(*u, 0.0) && holds(*l, 0.5) && holds(*k, 0.0),
                    "{u:?} {l:?}"
                );
                assert!(u.hi - u.lo < 1e-6 && l.hi - l.lo < 1e-6);
                // det[D, D', S_uu + 2 k D'] = 2 c at the pinch
                assert!(holds(*cross_cap, 2.0 * c), "{cross_cap:?}");
                pinch += 1;
            }
            Event::StationEnd { at } => {
                assert!(at.u.lo == -1.0 && holds(at.w, 1.0), "{at:?}");
                station += 1;
            }
            e @ Event::RailMeets { .. } => panic!("{e:?}"),
        }
    }
    assert_eq!((pinch, station), (1, 1));
}

/// The hyperbolic paraboloid `z = x y` as `A = (u, 0, 0)`, `B = (u, 1, u)`: its rulings of
/// one family are pairwise skew (`G = 1`) and none is torsal, so the double curve is empty.
#[test]
fn a_hyperbolic_paraboloid_has_no_double_curve() {
    let s = sheet(
        &[[0.0; 3], [1.0, 0.0, 0.0]],
        &[[0.0, 1.0, 0.0], [1.0, 0.0, 1.0]],
        -1.0,
        1.5,
    );
    let dc = traced(&s);
    assert!(
        dc.is_complete() && dc.arcs.is_empty() && dc.events.is_empty() && dc.triples.is_empty(),
        "{dc:?}"
    );
}

/// `f[a, b]` for `f(u) = -12 u - u^4 / 10 + u^5`.
fn f_dd(a: f64, b: f64) -> f64 {
    let h = |n: i32| (0..=n).map(|i| powi(a, i) * powi(b, n - i)).sum::<f64>();
    -12.0 - 0.1 * h(3) + h(4)
}

/// `A = (u, 0, 0)`, `B = (f, 1, g)` with `g = u^3 - u`: rulings `u < w` meet iff `g[u, w] =
/// u^2 + u w + w^2 - 1 = 0` (an ellipse, inside the domain), at `y = l = m = 1 / (1 -
/// f[u, w])` (in `(0, 1/4)` there, as `f[u, w] < -3`). It meets the diagonal where `g' = 0`,
/// `u = ±1/sqrt(3)`: the torsal `det[A', D, D'] = g'`, with `l = 1 / (1 - f')`, and the
/// cross-cap determinant `-(f' - 1) l g'' != 0`. So one arc runs from pinch to pinch. Three
/// rulings `u1 < u2 < u3` on one level `g = c` meet pairwise; they meet at one point iff
/// `f[u1, u2] = f[u1, u3]`, i.e. `(u2 - u3) (h3 - h2 / 10) = 0` with `h3 = e3 = c` and `h2 =
/// -e2 = 1` for the roots of `u^3 - u - c`: the one triple point is at `c = 1/10`.
#[test]
fn a_net_with_a_known_double_curve_and_triple_point() {
    let (a, b) = (-1.3, 1.35);
    let s = sheet(
        &[
            [0.0; 3],
            [1.0, 0.0, 0.0],
            [0.0; 3],
            [0.0; 3],
            [0.0; 3],
            [0.0; 3],
        ],
        &[
            [0.0, 1.0, 0.0],
            [-12.0, 0.0, -1.0],
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [-0.1, 0.0, 0.0],
            [1.0, 0.0, 0.0],
        ],
        a,
        b,
    );
    let dc = traced(&s);
    assert!(dc.is_complete(), "{:?}", dc.unresolved);
    assert_eq!(dc.arcs.len(), 1);
    let arc = &dc.arcs[0];
    for p in &arc.pieces {
        let (u, w) = (p.at.u, p.at.w);
        let e = u * u + u * w + w * w;
        assert!(holds(e, 1.0), "{p:?}");
        assert!(p.l.lo >= 0.0 && p.l.hi <= 0.25, "{p:?}");
    }
    let r = 1.0 / 3.0_f64.sqrt();
    let mut pinches: Vec<f64> = Vec::new();
    for e in arc.ends.unwrap() {
        let ArcEnd::Event(i) = e else { panic!("{e:?}") };
        let Event::Pinch { u, l, .. } = &dc.events[i] else {
            panic!("{:?}", dc.events[i])
        };
        let us = if holds(*u, r) { r } else { -r };
        assert!(holds(*u, us), "{u:?}");
        let fp = -12.0 - 0.4 * powi(us, 3) + 5.0 * powi(us, 4);
        assert!((l.mid() - 1.0 / (1.0 - fp)).abs() < 1e-12, "{l:?}");
        pinches.push(us);
    }
    pinches.sort_by(f64::total_cmp);
    assert_eq!(pinches, vec![-r, r]);
    // the triple point: the roots of u^3 - u - 1/10
    assert_eq!(dc.triples.len(), 1, "{:?}", dc.triples);
    let t = &dc.triples[0];
    let c: f64 = 0.1;
    let th = acos(1.5 * 3.0_f64.sqrt() * c) / 3.0;
    let mut roots: Vec<f64> = (0..3)
        .map(|k| 2.0 / 3.0_f64.sqrt() * cos(th - 2.0 * std::f64::consts::PI * f64::from(k) / 3.0))
        .collect();
    roots.sort_by(f64::total_cmp);
    let l = 1.0 / (1.0 - f_dd(roots[0], roots[1]));
    for i in 0..3 {
        assert!(
            holds(t.u[i], roots[i]) || (t.u[i].mid() - roots[i]).abs() < 1e-12,
            "{:?} {roots:?}",
            t.u
        );
        assert!((t.l[i].mid() - l).abs() < 1e-12, "{:?} {l}", t.l);
    }
    assert!(t.normals.lo > 0.0 || t.normals.hi < 0.0);
    assert_eq!(t.arcs, [0, 0, 0]);
}
