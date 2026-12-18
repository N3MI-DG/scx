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

use super::{ArcEnd, Cover, DoubleCurve, Event, Rails, RuledError, Split, arcs, double_curve};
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

/// The sheet `A = (x(u), 0, 0)`, `B = (-x(u), 1, g(u))` of degree `p` in `u` over `knots`,
/// `x` and `g` given by their controls: `G = x[u, w] g[u, w]` (t2 1218zw's examples use
/// `x(u) = u`, so `G = g[u, w]`), and equal `g` meets at `l = m = 1/2`.
fn knotted(p: usize, knots: Vec<f64>, x: &[f64], g: &[f64]) -> NurbsSurface<3> {
    let u = KnotVector::new(p, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = x
        .iter()
        .zip(g)
        .flat_map(|(&x, &g)| [[x, 0.0, 0.0], [-x, 1.0, g]])
        .collect();
    NurbsSurface::new(u, v, Net::new(x.len(), 2, points).unwrap(), None).unwrap()
}

/// t2 1218zw example 1: at the C0 knot `u = 0` of `g` (`0.4 u` left, `u - 0.8 u^2` right) a
/// box or point reaching right of the knot reads the right piece at both stations and over
/// the hull. True `G = g[u, w]`: `+0.2` at `(0, 1)` and `+0.4` at `(0, 3/4)` (the mixed
/// reading gave `-0.4` and `-0.2`), and `1 - 0.8 (u + w)`, so `[0, 0.4]`, over
/// `[0, 1/4] x [3/4, 1]`.
#[test]
fn g_at_a_knot_reads_the_piece_right_of_it() {
    let s = knotted(
        2,
        vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[-1.0, -0.5, 0.0, 0.5, 1.0],
        &[-0.4, -0.2, 0.0, 0.5, 0.2],
    );
    let rails = Rails::of(&s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    for (w, g) in [(1.0, 0.2), (0.75, 0.4)] {
        let e = rails.enclose(Ivl::from(0.0), Ivl::from(w));
        assert!(holds(e.g, g) && e.g.hi - e.g.lo < 1e-12, "{w}: {:?}", e.g);
    }
    let e = rails.enclose(Ivl::new(0.0, 0.25), Ivl::new(0.75, 1.0));
    assert!(holds(e.g, 0.0) && holds(e.g, 0.4), "{:?}", e.g);
    // the left piece keeps its own reading: g[-1, 0] = 0.4
    let e = rails.enclose(Ivl::from(-1.0), Ivl::from(0.0));
    assert!(holds(e.g, 0.4) && e.g.hi - e.g.lo < 1e-12, "{:?}", e.g);
    assert!(rails.check().is_ok());
}

/// Two disjoint enclosures of one quantity fail the certificate; neither is kept silently.
#[test]
fn disjoint_enclosures_fail_the_certificate() {
    let s = knotted(1, vec![0.0, 0.0, 1.0, 1.0], &[0.0, 1.0], &[0.0, 1.0]);
    let rails = Rails::of(&s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let at = super::PairBox {
        u: Ivl::from(0.25),
        w: Ivl::from(0.75),
    };
    rails.meet(Ivl::new(0.0, 1.0), Ivl::new(2.0, 3.0), at);
    assert_eq!(rails.check(), Err(RuledError::Inconsistent { at }));
}

/// t2 1218zw example 2: a span one float wide, `[a, b]` with `b = 0.5`, is a piece of its
/// own (its midpoint rounds to `b`, onto the next span). `g` runs `0 -> 2` on `[0, a]`,
/// `2 -> 1` on `[a, b]` and `1 -> 2` on `[b, 1]`, so for `w` in `[0.74, 0.76]` a station in
/// `[a, b]` meets ruling `w` at `l = m = 1/2`: the box holds an arc and is never empty.
#[test]
fn a_span_one_float_wide_is_its_own_piece() {
    let b = 0.5_f64;
    let a = f64::from_bits(b.to_bits() - 1);
    let s = knotted(
        1,
        vec![0.0, 0.0, a, b, 1.0, 1.0],
        &[0.0, a, b, 1.0],
        &[0.0, 2.0, 1.0, 2.0],
    );
    let rails = Rails::of(&s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let pieces: Vec<(usize, f64, f64)> =
        rails.pieces.iter().map(|p| (p.span, p.lo, p.hi)).collect();
    assert_eq!(pieces, vec![(1, 0.0, a), (2, a, b), (3, b, 1.0)]);
    let (u, w) = (Ivl::new(a, b), Ivl::new(0.74, 0.76));
    let e = rails.enclose(u, w);
    assert!(holds(e.g, 0.0), "{:?}", e.g);
    let mut cover = Cover {
        rails: &rails,
        points: std::collections::HashMap::new(),
        leaves: Vec::new(),
        events: Vec::new(),
        unresolved: Vec::new(),
    };
    let cell = super::Cell {
        u,
        w,
        diag: false,
        why: super::Reason::NotRegular,
    };
    assert!(!matches!(cover.classify(&cell), Split::Empty));
    assert!(rails.check().is_ok());
}

/// t2 1218zz40's long net: degree 1, `u` knots `0..=n` clamped, rows `(i, 0, 0)` and
/// `(-i, 1, i)`, with an explicit net of unit weights (equal weights: polynomial rails).
fn long_net(n: usize) -> NurbsSurface<3> {
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|i| i as f64));
    knots.push(n as f64);
    let u = KnotVector::new(1, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = (0..=n)
        .flat_map(|i| {
            let x = i as f64;
            [[x, 0.0, 0.0], [-x, 1.0, x]]
        })
        .collect();
    let weights = Net::new(n + 1, 2, vec![1.0; 2 * (n + 1)]).unwrap();
    NurbsSurface::new(u, v, Net::new(n + 1, 2, points).unwrap(), Some(weights)).unwrap()
}

/// A stop set before the call is seen before any setup: `Stopped`, no unit charged.
#[test]
fn a_set_stop_returns_before_setup() {
    let s = long_net(8192);
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(0);
    let r = double_curve(&s, &mut budget, &stop);
    assert!(matches!(r, Err(RuledError::Stopped)), "{r:?}");
    assert_eq!(budget.used(), 0);
}

/// The piece tables are charged a piece at a time before they are made (two rails at
/// degree 1: `2 ceil(4 / 16) = 2` units a piece), so a small budget fails inside the setup
/// of a long net rather than after it: with 5 units the third piece's charge (to 6) fails, and
/// the whole setup of `n` pieces costs `2 n`.
#[test]
fn setup_is_charged_a_piece_at_a_time() {
    let s = long_net(8192);
    let mut small = Budget::new(5);
    let r = Rails::of(&s, &mut small, &Stop::new());
    assert!(matches!(r, Err(RuledError::Exhausted(_))), "{:?}", r.err());
    assert_eq!(small.used(), 6);
    let mut budget = Budget::new(5);
    let r = double_curve(&s, &mut budget, &Stop::new());
    assert!(matches!(r, Err(RuledError::Exhausted(_))), "{:?}", r.err());
    assert_eq!(budget.used(), 6);
    let s = long_net(64);
    let mut all = Budget::unlimited();
    let rails = Rails::of(&s, &mut all, &Stop::new()).unwrap();
    assert_eq!((rails.pieces.len(), all.used()), (64, 128));
}

/// A box over a run of pieces reads the hull of its end pieces' parts and the whole
/// pieces between (from the segment tree): the same bits as joining every piece in turn.
#[test]
fn a_run_reads_the_hull_of_its_pieces() {
    let n: u32 = 37;
    let mut knots = vec![0.0; 3];
    knots.extend((1..n).map(f64::from));
    knots.extend([f64::from(n); 3]);
    let x: Vec<f64> = (0..n + 2).map(f64::from).collect();
    let g: Vec<f64> = (0..n + 2).map(|i| f64::from((i * 7) % 11) - 5.0).collect();
    let s = knotted(2, knots, &x, &g);
    let rails = Rails::of(&s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let bits = |j: super::Jet| -> Vec<u64> {
        j.a.iter()
            .chain(&j.d)
            .chain([&j.b])
            .flatten()
            .flat_map(|x| [x.lo.to_bits(), x.hi.to_bits()])
            .collect()
    };
    for (lo, hi) in [
        (0.0, 37.0),
        (0.5, 36.5),
        (3.0, 9.25),
        (2.75, 30.0),
        (11.5, 12.5),
    ] {
        let t = Ivl::new(lo, hi);
        let each = rails
            .pieces
            .iter()
            .filter(|p| p.lo < hi && lo < p.hi)
            .map(|p| rails.jet_on(Some(*p), Ivl::new(lo.max(p.lo), hi.min(p.hi))))
            .reduce(super::Jet::hull)
            .unwrap();
        assert_eq!(bits(rails.jet(t)), bits(each), "[{lo}, {hi}]");
    }
}

/// t2 1218zz46's net of one-float spans: degree 1, `u` knots `1 + i EPSILON`, row `i`
/// `(i, 0, i)` and `(i - g, 1, -i - g)` with `g = 3 i - 2 (i mod 2)`.
fn float_spans(n: u32) -> NurbsSurface<3> {
    let k = |i: u32| 1.0 + f64::from(i) * f64::EPSILON;
    let mut knots = vec![k(0)];
    knots.extend((0..=n).map(k));
    knots.push(k(n));
    let u = KnotVector::new(1, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = (0..=n)
        .flat_map(|i| {
            let x = f64::from(i);
            let g = 3.0 * x - 2.0 * f64::from(i % 2);
            [[x, 0.0, x], [x - g, 1.0, -x - g]]
        })
        .collect();
    NurbsSurface::new(u, v, Net::new(n as usize + 1, 2, points).unwrap(), None).unwrap()
}

/// The pieces `holder` and `torsal` examine stay within a few a charged unit on a long
/// net (t2 1218zz46: scanning a run's pieces, or every piece for a diagonal point, was
/// 213,009 and 133,120 visits for 6,145 units at n = 512): the owners come from a binary
/// search, and a box over a run has no holder without a scan.
#[test]
fn piece_scans_stay_linear_in_the_charged_work() {
    use std::sync::atomic::Ordering;
    for n in [128, 512] {
        let s = float_spans(n);
        let mut budget = Budget::new(12 * u64::from(n));
        let rails = Rails::of(&s, &mut budget, &Stop::new()).unwrap();
        let r = super::trace(&rails, &mut budget, &Stop::new());
        let visits = rails.visits.load(Ordering::Relaxed);
        assert!(
            matches!(r, Err(RuledError::Exhausted(_))),
            "{n}: {:?}",
            r.ok()
        );
        assert!(
            visits <= 2 * budget.used(),
            "{n}: {visits} visits for {} units",
            budget.used()
        );
    }
}

/// `A = (u, 0, 0)`, `B = (-u, 1, u^3 - 3 u)`: `G = g[u, w] = u^2 + u w + w^2 - 3`.
fn cubic_sheet() -> NurbsSurface<3> {
    sheet(
        &[[0.0; 3], [1.0, 0.0, 0.0], [0.0; 3], [0.0; 3]],
        &[
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, -3.0],
            [0.0; 3],
            [0.0, 0.0, 1.0],
        ],
        -2.5,
        2.5,
    )
}

/// A side is monotone by its own partial along it. Over `u` in `[-2.5, 0.5]`, `w` in
/// `[1.2, 1.5]` the box's `G_w = u + 2 w` holds 0, but on the side `u = 0.5` it is `0.5 + 2 w`
/// in `[2.9, 3.5]`, and `G = w^2 + w / 2 - 2.75` crosses 0 once there (from -0.71 to 0.25). Reading the box's partial on every side
/// left such a side undecided however short it was cut (the d 8 toilet net descended to the
/// float floor in `w` along one).
#[test]
fn a_side_is_monotone_by_its_own_partial() {
    let s = cubic_sheet();
    let rails = Rails::of(&s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let cover = Cover {
        rails: &rails,
        points: std::collections::HashMap::new(),
        leaves: Vec::new(),
        events: Vec::new(),
        unresolved: Vec::new(),
    };
    let cell = super::Cell {
        u: Ivl::new(-2.5, 0.5),
        w: Ivl::new(1.2, 1.5),
        diag: false,
        why: super::Reason::NotRegular,
    };
    let enc = rails.enclose(cell.u, cell.w);
    assert!(holds(enc.g_w, 0.0), "{:?}", enc.g_w);
    assert_eq!(cover.side_kind(&cell, super::Side::Right, &enc), Some(true));
}

/// The cover of the cubic sheet completes and certifies (row PF5603). `A = (u, 0, 0)`,
/// `B = (-u, 1, g)` with `g = u^3 - 3u` over `[-2.5, 2.5]`: `G = g[u, w] = u^2 + u w + w^2 -
/// 3`, an ellipse, with `l = m = 1 / (1 - f[u, w]) = 1/2` (`f = -u`, `f[u, w] = -1`). Its part
/// `u <= w` is one arc from the pinch at `u = w = -1` to the pinch at `u = w = 1` (the
/// torsal `det[A', D, D'] = g' = 3 u^2 - 3`, with `l = 1 / (1 - f') = 1/2`), through the turns
/// `(-2, 1)` (`G_w = u + 2 w = 0`) and `(-1, 2)` (`G_u = 2 u + w = 0`). Every box of the arc
/// holds a point of the ellipse and the fraction 1/2, and the turns lie in its boxes.
///
/// The work is small: 62 units measured, capped here at 1,000. The whole [`double_curve`] on
/// this sheet still runs out of budget, in the triple points, not the cover: every meet is on
/// the line `x = 0`, `y = 1/2`, and the three roots of `g = c`, `|c| < 2`, put three rulings
/// through each of its points, a triple line the isolated-point test cannot decide (module
/// docs).
#[test]
fn the_cubic_sheets_cover_completes_through_both_turns() {
    let s = cubic_sheet();
    let stop = Stop::new();
    let rails = Rails::of(&s, &mut Budget::unlimited(), &stop).unwrap();
    let mut budget = Budget::new(1_000);
    let dc = arcs(&rails, &mut budget, &stop).unwrap();
    assert!(dc.is_complete(), "{:?}", dc.unresolved);
    assert_eq!(dc.arcs.len(), 1);
    let arc = &dc.arcs[0];
    for p in &arc.pieces {
        let (u, w) = (p.at.u, p.at.w);
        assert!(holds(u * u + u * w + w * w, 3.0), "{p:?}");
        assert!(holds(p.l, 0.5) && holds(p.m, 0.5), "{p:?}");
    }
    for (tu, tw) in [(-2.0, 1.0), (-1.0, 2.0)] {
        assert!(
            arc.pieces
                .iter()
                .any(|p| holds(p.at.u, tu) && holds(p.at.w, tw)),
            "turn ({tu}, {tw})"
        );
    }
    let mut pinches: Vec<f64> = arc
        .ends
        .unwrap()
        .iter()
        .map(|e| {
            let ArcEnd::Event(i) = e else { panic!("{e:?}") };
            let Event::Pinch { u, l, .. } = &dc.events[*i] else {
                panic!("{:?}", dc.events[*i])
            };
            assert!(holds(*l, 0.5), "{l:?}");
            let us = if holds(*u, 1.0) { 1.0 } else { -1.0 };
            assert!(holds(*u, us), "{u:?}");
            us
        })
        .collect();
    pinches.sort_by(f64::total_cmp);
    assert_eq!(pinches, vec![-1.0, 1.0]);
}
