// Written for solidcorex. Apache-2.0.
//! Crossings of two curves of which neither has an implicit form here: two Bézier curves,
//! or a Bézier curve and a flat conic arc (PF4894). Certified, as the rest of
//! [`super::crossings`]: every meet is found or the call is undecided.
//!
//! The method works on both parameters at once, `G(s, t) = W_b(t) N_a(s) - W_a(s) N_b(t)`
//! (the curves' homogeneous difference, zero exactly where they meet, weights positive):
//!
//! 1. **Ends.** Ends of the two curves that are the same point, to the bit, are exact meets:
//!    of multiplicity 1 at a corner (the end tangents' orientation exactly non-zero), 2 where
//!    they are tangent ([`Meet::exact`] when the two curvatures there are certified
//!    different).
//! 2. **Shared stretches.** Where an end of either curve lies on the other (found by
//!    halving), the two candidate ends' restrictions are compared: their control points
//!    (the lower degree raised) within the resolution of each other make every point of
//!    the stretch within it of both: an [`Overlap`]. Two polynomial curves only; two
//!    Béziers exactly on one line wait ([`super::Pending::BezierPair`]).
//! 3. **Pairs of ranges.** A pair of parameter ranges is dropped when the boxes of the two
//!    restrictions' control points are apart (each curve lies in its control points' hull,
//!    weights positive), or when the Krawczyk operator of `G` over the pair, widened by an
//!    eighth either side, misses it. When the operator lies inside the widened pair, it
//!    holds exactly one simple crossing (a non-singular Jacobian there): the operator is
//!    iterated to narrow it, and it is one meet of multiplicity 1, its brackets the
//!    operator's, clamped to the curves' ranges (a crossing within rounding of an end is
//!    reported there, as for the other pairs). Otherwise the range of the larger image is
//!    halved.
//! 4. **Leaves.** A pair whose two images are both within the resolution is a leaf. Leaves
//!    joined to an exact meet or a shared stretch are part of it; any other group of leaves
//!    (a touch of the two curves inside their ranges, or a near miss closer than the
//!    resolution) is [`CrossError::Undecided`] for now: its multiplicity needs a parity rule
//!    this module does not have yet.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `global_curve_intersect` (`CciGlobalSolver`): box tree leaves paired where their boxes meet, a local Newton solve in each pair, `SimpleCoincidenceChecker` for stretches, within a tolerance | box separation and the Krawczyk operator: each crossing proved unique in its pair, stretches by restrictions compared within the resolution |

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use super::{CrossError, Crossings, MAX_DEPTH, Meet, Overlap, Pending, Rat, Which};
use crate::cert::{Iv, orient};

/// A homogeneous control point: `w x`, `w y`, `w`.
type H = [Iv; 3];

/// A curve of the pair: its homogeneous control points (exact where the input is) and
/// whether it is polynomial (all weights equal, held as 1).
struct Bz<'a> {
    rat: &'a Rat,
    h: Vec<H>,
    polynomial: bool,
}

impl<'a> Bz<'a> {
    fn new(rat: &'a Rat) -> Self {
        let first = rat.weights.first().copied().unwrap_or(1.0);
        let polynomial = rat.weights.iter().all(|w| *w == first);
        let h = rat
            .points
            .iter()
            .zip(&rat.weights)
            .map(|(p, w)| {
                if polynomial {
                    [Iv::exact(p.x), Iv::exact(p.y), Iv::exact(1.0)]
                } else {
                    let w = Iv::exact(*w);
                    [Iv::exact(p.x) * w, Iv::exact(p.y) * w, w]
                }
            })
            .collect();
        Self { rat, h, polynomial }
    }

    fn degree(&self) -> usize {
        self.h.len().saturating_sub(1)
    }

    fn end(&self, t: f64) -> Point2 {
        let p = if t == 0.0 {
            self.rat.points.first()
        } else {
            self.rat.points.last()
        };
        p.copied().unwrap_or_default()
    }

    /// The control points from the end at `t` (0 or 1) inward.
    fn from_end(&self, t: f64) -> Vec<Point2> {
        let mut p = self.rat.points.clone();
        if t != 0.0 {
            p.reverse();
        }
        p
    }

    fn weights_from_end(&self, t: f64) -> Vec<f64> {
        let mut w = self.rat.weights.clone();
        if t != 0.0 {
            w.reverse();
        }
        w
    }
}

/// `u + r (v - u)`, outward.
fn mix(u: &H, v: &H, r: f64) -> H {
    let r = Iv::exact(r);
    [
        u[0] + (v[0] - u[0]) * r,
        u[1] + (v[1] - u[1]) * r,
        u[2] + (v[2] - u[2]) * r,
    ]
}

/// The blossom of the control points at `params` (one per degree): de Casteljau's steps
/// with a parameter each.
fn blossom(c: &[H], params: impl Iterator<Item = f64>) -> H {
    let mut q = c.to_vec();
    let mut len = q.len();
    for r in params {
        if len < 2 {
            break;
        }
        for j in 0..len - 1 {
            let (u, v) = (q[j], q[j + 1]);
            q[j] = mix(&u, &v, r);
        }
        len -= 1;
    }
    q.first().copied().unwrap_or([Iv::exact(0.0); 3])
}

/// The control points of the curve over `[a, b]` (outside `[0, 1]` the polynomial's
/// continuation), enclosed.
fn restrict(c: &[H], a: f64, b: f64) -> Vec<H> {
    let n = c.len().saturating_sub(1);
    (0..=n)
        .map(|i| blossom(c, (0..n).map(|k| if k < n - i { a } else { b })))
        .collect()
}

/// The point at `t`, homogeneous, enclosed.
fn value(c: &[H], t: f64) -> H {
    blossom(c, core::iter::repeat_n(t, c.len().saturating_sub(1)))
}

/// Raised by one degree.
fn elevate(c: &[H]) -> Vec<H> {
    let n = c.len();
    let mut out = Vec::with_capacity(n + 1);
    out.push(c[0]);
    for i in 1..n {
        let r = Iv::exact(i as f64).div(Iv::exact(n as f64));
        let (u, v) = (c[i - 1], c[i]);
        let one = Iv::exact(1.0) - r;
        out.push([
            u[0] * r + v[0] * one,
            u[1] * r + v[1] * one,
            u[2] * r + v[2] * one,
        ]);
    }
    out.push(c[n - 1]);
    out
}

/// The box of the control points (each `w x / w`), `None` unless every weight is
/// certified positive.
fn bbox(c: &[H]) -> Option<[Ivl; 2]> {
    let mut b: Option<[Ivl; 2]> = None;
    for h in c {
        if h[2].0.lo <= 0.0 {
            return None;
        }
        let p = [h[0].div(h[2]).0, h[1].div(h[2]).0];
        if !p[0].is_finite() || !p[1].is_finite() {
            return None;
        }
        b = Some(match b {
            None => p,
            Some(q) => [q[0].hull(p[0]), q[1].hull(p[1])],
        });
    }
    b
}

fn apart(a: &[Ivl; 2], b: &[Ivl; 2]) -> bool {
    a.iter()
        .zip(b)
        .any(|(x, y)| x.hi < y.lo || y.hi < x.lo)
}

/// The box's diagonal squared, rounded up.
fn size(b: &[Ivl; 2]) -> f64 {
    let w = Iv(Ivl::from(b[0].hi)) - Iv(Ivl::from(b[0].lo));
    let h = Iv(Ivl::from(b[1].hi)) - Iv(Ivl::from(b[1].lo));
    (w * w + h * h).hi()
}

/// A range's widening by an eighth of its width either side (exact for dyadic ranges).
fn widened(r: [f64; 2]) -> [f64; 2] {
    let e = (r[1] - r[0]) * 0.125;
    [r[0] - e, r[1] + e]
}

/// The hulls over a restriction: `(N, W)` of its control points.
fn hull_of(c: &[H]) -> ([Iv; 2], Iv) {
    let mut n = [c[0][0], c[0][1]];
    let mut w = c[0][2];
    for h in &c[1..] {
        n = [n[0].hull(h[0]), n[1].hull(h[1])];
        w = w.hull(h[2]);
    }
    (n, w)
}

/// The hulls of the derivative over a restriction to a range of width `span`: `(N', W')`.
fn d_hull_of(c: &[H], span: f64) -> ([Iv; 2], Iv) {
    let k = Iv::exact((c.len() - 1) as f64).div(Iv::exact(span));
    let d: Vec<H> = c
        .windows(2)
        .map(|p| {
            [
                (p[1][0] - p[0][0]) * k,
                (p[1][1] - p[0][1]) * k,
                (p[1][2] - p[0][2]) * k,
            ]
        })
        .collect();
    hull_of(&d)
}

/// What the Krawczyk operator says of a pair of ranges.
enum Kraw {
    /// No crossing in the pair.
    None,
    /// Exactly one crossing, inside these ranges.
    One([Ivl; 2]),
    /// It cannot tell.
    Unknown,
}

/// The Krawczyk operator of `G` over the ranges `x` (s of `a`, t of `b`).
fn krawczyk(a: &[H], b: &[H], x: [[f64; 2]; 2]) -> Kraw {
    let (pa, pb) = (restrict(a, x[0][0], x[0][1]), restrict(b, x[1][0], x[1][1]));
    if pa.iter().chain(&pb).any(|h| h[2].0.lo <= 0.0) {
        return Kraw::Unknown;
    }
    let (na, wa) = hull_of(&pa);
    let (nb, wb) = hull_of(&pb);
    let (dna, dwa) = d_hull_of(&pa, x[0][1] - x[0][0]);
    let (dnb, dwb) = d_hull_of(&pb, x[1][1] - x[1][0]);
    // J = [dG/ds, dG/dt]
    let js = [wb * dna[0] - dwa * nb[0], wb * dna[1] - dwa * nb[1]];
    let jt = [dwb * na[0] - wa * dnb[0], dwb * na[1] - wa * dnb[1]];
    let j = [[js[0], jt[0]], [js[1], jt[1]]];
    let mj = j.map(|r| r.map(|v| v.0.mid()));
    let det = mj[0][0] * mj[1][1] - mj[0][1] * mj[1][0];
    if !det.is_finite() || det == 0.0 || j.iter().flatten().any(|v| !v.0.is_finite()) {
        return Kraw::Unknown;
    }
    let y = [
        [mj[1][1] / det, -mj[0][1] / det],
        [-mj[1][0] / det, mj[0][0] / det],
    ];
    if y.iter().flatten().any(|v| !v.is_finite()) {
        return Kraw::Unknown;
    }
    let m = [0.5 * (x[0][0] + x[0][1]), 0.5 * (x[1][0] + x[1][1])];
    let (ha, hb) = (value(a, m[0]), value(b, m[1]));
    let g = [
        hb[2] * ha[0] - ha[2] * hb[0],
        hb[2] * ha[1] - ha[2] * hb[1],
    ];
    let dx = [0, 1].map(|c| Iv(Ivl::new(x[c][0], x[c][1])) - Iv::exact(m[c]));
    let mut k = [Ivl::new(0.0, 0.0); 2];
    for r in 0..2 {
        let yr = [Iv::exact(y[r][0]), Iv::exact(y[r][1])];
        let mut v = Iv::exact(m[r]) - (yr[0] * g[0] + yr[1] * g[1]);
        for (c, dxc) in dx.iter().enumerate() {
            let id = Iv::exact(if r == c { 1.0 } else { 0.0 });
            let cc = id - (yr[0] * j[0][c] + yr[1] * j[1][c]);
            v = v + cc * *dxc;
        }
        if !v.0.is_finite() {
            return Kraw::Unknown;
        }
        k[r] = v.0;
    }
    if (0..2).any(|r| k[r].hi < x[r][0] || k[r].lo > x[r][1]) {
        return Kraw::None;
    }
    if (0..2).all(|r| k[r].lo > x[r][0] && k[r].hi < x[r][1]) {
        return Kraw::One(k);
    }
    Kraw::Unknown
}

/// The crossing proved unique in `k`, narrowed by the operator while it shrinks.
fn narrowed(a: &[H], b: &[H], mut k: [Ivl; 2]) -> [Ivl; 2] {
    for _ in 0..MAX_DEPTH {
        let x = [[k[0].lo, k[0].hi], [k[1].lo, k[1].hi]];
        if x.iter().any(|r| r[0] >= r[1]) {
            break;
        }
        match krawczyk(a, b, x) {
            Kraw::One(n) => {
                let old = (k[0].hi - k[0].lo) + (k[1].hi - k[1].lo);
                let new = (n[0].hi - n[0].lo) + (n[1].hi - n[1].lo);
                k = n;
                if new.partial_cmp(&(0.5 * old)) != Some(core::cmp::Ordering::Less) {
                    break;
                }
            }
            _ => break,
        }
    }
    k
}

/// The parameters of `c` whose points come within `res` of `p`: the middles of the runs of
/// ranges halved to the resolution whose boxes, widened by it, hold `p`.
fn params_near(
    c: &[H],
    p: Point2,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, CrossError> {
    let mut found: Vec<[f64; 2]> = Vec::new();
    let mut todo = vec![([0.0, 1.0], 0_u32)];
    while let Some((r, depth)) = todo.pop() {
        budget.charge(1)?;
        stop.check()?;
        let Some(bx) = bbox(&restrict(c, r[0], r[1])) else {
            continue;
        };
        let near = |i: Ivl, v: f64| i.lo - res <= v && v <= i.hi + res;
        if !near(bx[0], p.x) || !near(bx[1], p.y) {
            continue;
        }
        if size(&bx) <= res * res || depth >= MAX_DEPTH {
            found.push(r);
            continue;
        }
        let m = 0.5 * (r[0] + r[1]);
        todo.push(([m, r[1]], depth + 1));
        todo.push(([r[0], m], depth + 1));
    }
    found.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for r in found {
        match runs.last_mut() {
            Some(last) if last[1] >= r[0] => last[1] = r[1],
            _ => runs.push(r),
        }
    }
    Ok(runs
        .into_iter()
        .map(|r| {
            if r[0] == 0.0 {
                0.0
            } else if r[1] == 1.0 {
                1.0
            } else {
                nearest(c, p, r)
            }
        })
        .collect())
}

/// The point and the derivative at `t`, in floating point.
fn point_and_slope(c: &[H], t: f64) -> (Point2, Point2) {
    let mut q: Vec<[f64; 3]> = c.iter().map(|h| h.map(|v| v.0.mid())).collect();
    let n = q.len().saturating_sub(1);
    while q.len() > 2 {
        q = q
            .windows(2)
            .map(|w| core::array::from_fn(|k| w[0][k] + t * (w[1][k] - w[0][k])))
            .collect();
    }
    let (u, v) = match q.as_slice() {
        [u, v] => (*u, *v),
        _ => return (Point2::new(f64::NAN, f64::NAN), Point2::new(0.0, 0.0)),
    };
    let h: [f64; 3] = core::array::from_fn(|k| u[k] + t * (v[k] - u[k]));
    let d: [f64; 3] = core::array::from_fn(|k| n as f64 * (v[k] - u[k]));
    let w2 = h[2] * h[2];
    (
        Point2::new(h[0] / h[2], h[1] / h[2]),
        Point2::new(
            (d[0] * h[2] - h[0] * d[2]) / w2,
            (d[1] * h[2] - h[1] * d[2]) / w2,
        ),
    )
}

/// The parameter in `r` whose point is nearest `p`: Gauss-Newton from the middle, kept in
/// `r`, while the steps shrink. Only a candidate: the stretch it starts is checked after.
fn nearest(c: &[H], p: Point2, r: [f64; 2]) -> f64 {
    let mut t = 0.5 * (r[0] + r[1]);
    let mut last = f64::INFINITY;
    for _ in 0..MAX_DEPTH {
        let (q, d) = point_and_slope(c, t);
        let dd = d.x * d.x + d.y * d.y;
        if dd.is_nan() || dd <= 0.0 {
            break;
        }
        let step = ((q.x - p.x) * d.x + (q.y - p.y) * d.y) / dd;
        let next = (t - step).clamp(r[0], r[1]);
        let moved = (next - t).abs();
        if moved.is_nan() || moved >= last {
            break;
        }
        last = moved;
        t = next;
        if moved == 0.0 {
            break;
        }
    }
    t
}

/// Whether the two polynomial restrictions are within `res` of each other everywhere: their
/// control points, the lower degree raised, each within it.
fn same_stretch(a: &[H], s: [f64; 2], b: &[H], t: [f64; 2], res: f64) -> bool {
    let mut pa = restrict(a, s[0], s[1]);
    let mut pb = restrict(b, t[0].min(t[1]), t[0].max(t[1]));
    if t[0] > t[1] {
        pb.reverse();
    }
    while pa.len() < pb.len() {
        pa = elevate(&pa);
    }
    while pb.len() < pa.len() {
        pb = elevate(&pb);
    }
    let r2 = res * res;
    pa.iter().zip(&pb).all(|(u, v)| {
        let (dx, dy) = (u[0] - v[0], u[1] - v[1]);
        (dx * dx + dy * dy).hi() <= r2
    })
}

/// The signed curvature at the end `t` (0 or 1) of a curve, as the curve runs away from
/// that end, enclosed; `None` where the first control leg has no length.
fn end_curvature(c: &Bz<'_>, t: f64) -> Option<Iv> {
    let p = c.from_end(t);
    let w = c.weights_from_end(t);
    let n = p.len().checked_sub(1)?;
    let (p0, p1, p2) = (*p.first()?, *p.get(1)?, *p.get(2)?);
    if p0 == p1 {
        return None;
    }
    let d = |a: f64, b: f64| Iv::exact(b) - Iv::exact(a);
    let (ax, ay) = (d(p0.x, p1.x), d(p0.y, p1.y));
    let (bx, by) = (d(p0.x, p2.x), d(p0.y, p2.y));
    let cross = ax * by - ay * bx;
    let len2 = ax * ax + ay * ay;
    let len3 = len2 * len2.sqrt();
    let (w0, w1, w2) = (Iv::exact(w[0]), Iv::exact(w[1]), Iv::exact(w[2]));
    let k = Iv::exact((n - 1) as f64).div(Iv::exact(n as f64)) * w0 * w2;
    Some(k.div(w1 * w1) * cross.div(len3))
}

/// Whether two closed boxes of parameters meet.
fn boxes_meet(x: &[[f64; 2]; 2], y: &[[f64; 2]; 2]) -> bool {
    (0..2).all(|i| x[i][0] <= y[i][1] && y[i][0] <= x[i][1])
}

fn sorted(r: [f64; 2]) -> [f64; 2] {
    [r[0].min(r[1]), r[0].max(r[1])]
}

/// Every meet and shared stretch of two curves neither of which has an implicit form
/// (module docs), in the order of `ra`'s parameter.
pub(super) fn pair(
    ra: &Rat,
    rb: &Rat,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossings, CrossError> {
    // The same computation for (a, b) and (b, a): the longer first, then by the numbers.
    let swap = match ra.reach().total_cmp(&rb.reach()) {
        core::cmp::Ordering::Less => true,
        core::cmp::Ordering::Greater => false,
        core::cmp::Ordering::Equal => rb.key() < ra.key(),
    };
    let (first, second, which) = if swap {
        (rb, ra, Which::B)
    } else {
        (ra, rb, Which::A)
    };
    let mut out = run(&Bz::new(first), &Bz::new(second), which, res.zone().mm(), budget, stop)?;
    if swap {
        for m in &mut out.meets {
            core::mem::swap(&mut m.a, &mut m.b);
            m.at = ra.point_at(m.a);
        }
        for o in &mut out.overlaps {
            core::mem::swap(&mut o.a, &mut o.b);
            if o.a[0] > o.a[1] {
                o.a.swap(0, 1);
                o.b.swap(0, 1);
            }
        }
        out.meets
            .sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
        out.overlaps
            .sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
    }
    Ok(out)
}

/// The two curves' control points all exactly on one line.
fn on_one_line(a: &Bz<'_>, b: &Bz<'_>) -> bool {
    let all: Vec<Point2> = a.rat.points.iter().chain(&b.rat.points).copied().collect();
    let Some(p) = all.first().copied() else {
        return false;
    };
    let Some(q) = all.iter().copied().find(|q| *q != p) else {
        return true;
    };
    all.iter().all(|r| orient(p, q, *r) == 0)
}

fn run(
    a: &Bz<'_>,
    b: &Bz<'_>,
    which: Which,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossings, CrossError> {
    if on_one_line(a, b) {
        return Err(CrossError::Pending(Pending::BezierPair));
    }
    // 2. shared stretches
    let mut overlaps: Vec<Overlap> = Vec::new();
    if a.polynomial && b.polynomial {
        let mut cands: Vec<[f64; 2]> = Vec::new();
        for e in [0.0, 1.0] {
            for t in params_near(&b.h, a.end(e), res, budget, stop)? {
                cands.push([e, t]);
            }
            for s in params_near(&a.h, b.end(e), res, budget, stop)? {
                cands.push([s, e]);
            }
        }
        let mut found: Vec<Overlap> = Vec::new();
        for (i, p) in cands.iter().enumerate() {
            for q in &cands[i + 1..] {
                let (p, q) = if p[0] <= q[0] { (p, q) } else { (q, p) };
                if p[0] == q[0] || p[1] == q[1] {
                    continue;
                }
                budget.charge(1)?;
                if same_stretch(&a.h, [p[0], q[0]], &b.h, [p[1], q[1]], res) {
                    found.push(Overlap {
                        a: [p[0], q[0]],
                        b: [p[1], q[1]],
                    });
                }
            }
        }
        // keep the stretches no other holds
        for (i, o) in found.iter().enumerate() {
            let inside = |x: &Overlap| {
                let (xb, ob) = (sorted(x.b), sorted(o.b));
                x.a[0] <= o.a[0] && o.a[1] <= x.a[1] && xb[0] <= ob[0] && ob[1] <= xb[1]
            };
            let held = found
                .iter()
                .enumerate()
                .any(|(j, x)| j != i && inside(x) && (x != o || j < i));
            if !held {
                overlaps.push(*o);
            }
        }
    }
    let ov_boxes: Vec<[[f64; 2]; 2]> = overlaps.iter().map(|o| [o.a, sorted(o.b)]).collect();
    let in_overlap = |x: &[[f64; 2]; 2]| {
        ov_boxes.iter().any(|o| {
            o[0][0] <= x[0][0] && x[0][1] <= o[0][1] && o[1][0] <= x[1][0] && x[1][1] <= o[1][1]
        })
    };
    // 1. exact ends
    let mut meets: Vec<Meet> = Vec::new();
    for ea in [0.0, 1.0] {
        for eb in [0.0, 1.0] {
            let p = a.end(ea);
            if p != b.end(eb) || in_overlap(&[[ea, ea], [eb, eb]]) {
                continue;
            }
            meets.push(end_meet(a, b, ea, eb, p));
        }
    }
    let corners: Vec<[[f64; 2]; 2]> = meets.iter().map(|m| [m.a, m.b]).collect();
    // 3. pairs of ranges
    let mut found: Vec<([Ivl; 2], [[f64; 2]; 2])> = Vec::new();
    let mut leaves: Vec<[[f64; 2]; 2]> = Vec::new();
    let mut todo: Vec<([[f64; 2]; 2], [u32; 2])> = vec![([[0.0, 1.0], [0.0, 1.0]], [0, 0])];
    while let Some((x, depth)) = todo.pop() {
        budget.charge(1)?;
        stop.check()?;
        if in_overlap(&x) {
            continue;
        }
        let (Some(ba), Some(bb)) = (
            bbox(&restrict(&a.h, x[0][0], x[0][1])),
            bbox(&restrict(&b.h, x[1][0], x[1][1])),
        ) else {
            return Err(CrossError::Undecided {
                curve: which,
                range: x[0],
            });
        };
        if apart(&ba, &bb) {
            continue;
        }
        let wide = [widened(x[0]), widened(x[1])];
        match krawczyk(&a.h, &b.h, wide) {
            Kraw::None => continue,
            Kraw::One(k) => {
                found.push((narrowed(&a.h, &b.h, k), wide));
                continue;
            }
            Kraw::Unknown => {}
        }
        let (sa, sb) = (size(&ba), size(&bb));
        let r2 = res * res;
        if sa <= r2 && sb <= r2 {
            leaves.push(x);
            continue;
        }
        let i = usize::from(sb > sa);
        if depth[i] >= MAX_DEPTH {
            return Err(CrossError::Undecided {
                curve: which,
                range: x[0],
            });
        }
        let m = 0.5 * (x[i][0] + x[i][1]);
        let mut lo = x;
        let mut hi = x;
        lo[i][1] = m;
        hi[i][0] = m;
        let mut d = depth;
        d[i] += 1;
        todo.push((hi, d));
        todo.push((lo, d));
    }
    // the crossings proved, each once, none at an exact meet or in a stretch
    let mut proved: Vec<([Ivl; 2], [[f64; 2]; 2])> = Vec::new();
    for (k, wide) in found {
        let kb = [[k[0].lo, k[0].hi], [k[1].lo, k[1].hi]];
        if kb.iter().any(|r| r[1] < 0.0 || r[0] > 1.0) {
            continue;
        }
        if corners.iter().chain(&ov_boxes).any(|c| boxes_meet(c, &kb)) {
            continue;
        }
        let within = |inner: &[[f64; 2]; 2], outer: &[[f64; 2]; 2]| {
            (0..2).all(|i| outer[i][0] <= inner[i][0] && inner[i][1] <= outer[i][1])
        };
        if proved
            .iter()
            .any(|(pk, pw)| {
                let pkb = [[pk[0].lo, pk[0].hi], [pk[1].lo, pk[1].hi]];
                within(&kb, pw) || within(&pkb, &wide)
            })
        {
            continue;
        }
        proved.push((k, wide));
    }
    for (k, _) in proved {
        let ca = [k[0].lo.max(0.0), k[0].hi.min(1.0)];
        let cb = [k[1].lo.max(0.0), k[1].hi.min(1.0)];
        meets.push(Meet {
            a: ca,
            b: cb,
            at: a.rat.point_at(ca),
            multiplicity: 1,
            exact: true,
        });
    }
    // 4. leaves: each group joined to an exact meet or a stretch is part of it
    let mut group: Vec<usize> = (0..leaves.len()).collect();
    fn root(g: &mut [usize], mut i: usize) -> usize {
        while g[i] != i {
            g[i] = g[g[i]];
            i = g[i];
        }
        i
    }
    for i in 0..leaves.len() {
        for j in i + 1..leaves.len() {
            if boxes_meet(&leaves[i], &leaves[j]) {
                let (ri, rj) = (root(&mut group, i), root(&mut group, j));
                group[ri] = rj;
            }
        }
    }
    let roots: Vec<usize> = (0..leaves.len()).map(|i| root(&mut group, i)).collect();
    let mut held = vec![false; leaves.len()];
    for (l, r) in leaves.iter().zip(&roots) {
        if corners.iter().chain(&ov_boxes).any(|c| boxes_meet(c, l)) {
            held[*r] = true;
        }
    }
    if let Some(r) = roots.iter().copied().find(|r| !held[*r]) {
        let span = leaves
            .iter()
            .zip(&roots)
            .filter(|(_, q)| **q == r)
            .fold([1.0_f64, 0.0_f64], |s, (l, _)| [s[0].min(l[0][0]), s[1].max(l[0][1])]);
        return Err(CrossError::Undecided {
            curve: which,
            range: span,
        });
    }
    meets.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
    overlaps.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
    Ok(Crossings { meets, overlaps })
}

/// The exact meet of two ends that are one point `p`.
fn end_meet(a: &Bz<'_>, b: &Bz<'_>, ea: f64, eb: f64, p: Point2) -> Meet {
    // the first control point off the end gives the end's tangent
    let off = |c: &Bz<'_>, e: f64| c.from_end(e).into_iter().find(|q| *q != p);
    let (multiplicity, exact) = match (off(a, ea), off(b, eb)) {
        (Some(qa), Some(qb)) if orient(p, qa, qb) != 0 => (1, true),
        (Some(_), Some(_)) => {
            // tangent: contact of order 2 where the carriers' curvatures differ. Both run
            // away from the end: as one carrier, one of them runs backwards when they leave
            // to opposite sides (dot < 0), so its curvature changes sign.
            let ka = end_curvature(a, ea);
            let kb = end_curvature(b, eb);
            let same_way = match (off(a, ea), off(b, eb)) {
                (Some(qa), Some(qb)) => crate::cert::dot_sign(p, qa, qb) > 0,
                _ => true,
            };
            let differ = match (ka, kb) {
                (Some(x), Some(y)) => {
                    let y = if same_way { y } else { -y };
                    x.0.hi < y.0.lo || y.0.hi < x.0.lo
                }
                _ => false,
            };
            (2, differ)
        }
        _ => (2, false),
    };
    Meet {
        a: [ea, ea],
        b: [eb, eb],
        at: p,
        multiplicity,
        exact,
    }
}
