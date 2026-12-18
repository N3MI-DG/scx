// Written for solidcorex. Apache-2.0.
//! Row PF5338 s4e3c: a bound on the signed distance from a cap's plane over a blend face's
//! net (review-batch-1218l-response.md: "bound signed plane distance over the trimmed net
//! with its error allowance, subdividing mixed spans or retaining Partial").
//!
//! For the plane through `o` with unit normal `n` out of the run, `h(X) = n . (X - o)` is kept
//! where `h <= 0`. On a NURBS net with positive weights `h(S(u, v))` has the sign of the
//! polynomial spline `N(u, v) = sum c_ij N_i(u) N_j(v)`, `c_ij = w_ij h(P_ij)` (the
//! denominator is positive), so its coefficients decide it without sampling. Every
//! coefficient is enclosed with an outward rounding bound ([`Coefficients`]): a sign is read
//! only past it, so a weight scaling or a far origin cannot make one up (t2, review
//! 1218zj: the pad was unscaled and `|n . o|` lost the cancellation).
//!
//! - A knot span in `u` is *clear* where every point of every row it reads stands kept by
//!   more than `on`: `h(S)` is a convex combination of the `h(P_ij)` (weights `w_ij N_i N_j`).
//! - A span is *monotone* where every difference `c_ij - c_(i-1)j` of the rows it reads has
//!   one strict sign: `dN/du`'s B-spline coefficients are those differences times positive
//!   factors, so `N` is strictly monotone in `u` there, on every iso-`v` line.
//!
//! [`along_u`] proves the plane misses the trim (every span clear) or that its zeros there
//! are one connected arc: the spans not clear form one run, monotone with one sign, so each
//! iso-`v` line meets the plane at most once in it, at `u*(v)`, continuous where it exists
//! (the implicit function of a strictly monotone `N`); `u*` exists exactly where the run's
//! two ends' values `N(u_a, v)` and `N(u_b, v)` lie on opposite sides of 0 (or on it). Each
//! end's value is a spline in `v` whose coefficients are the rows blended by the basis at
//! that end; where every reading of their signs (each one inside its bound read either way)
//! changes sign at most once, `{N >= 0}` and `{N <= 0}` along it are each one interval
//! (variation diminishing, applied to `N` plus or minus any small constant), so the `v`
//! where `u*` exists are their intersection, one interval: one arc, no other component.
//! t2's three cases (a quadratic in `v` cut twice, a coplanar patch, a range past the net's
//! end) are refused.
//!
//! Uniqueness is not existence (t2, review 1218zu): a run whose high end is strictly kept is
//! a miss on the kept side (`Clear`), one whose low end is strictly outside is no cut, and a
//! cut is claimed only where two of the run's four corners (the end rows read at the net's
//! two `v` ends, evaluated by the `v` basis) are strictly opposite past their bounds. t2's
//! bilinear nets (an outside miss, a kept miss within the allowance, a trim short of the
//! net's cut, a contact at one corner) are not cuts.

use scx_curve::Curve2;
use scx_num::eft;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The unit roundoff.
const EPS: f64 = f64::EPSILON;

/// The rounding a traced cut's end may stand past the trim, in units of the trim's own scale
/// ([`trace_band`]): fixed by the trim, never by the cut tested (t2 1218zz6), and admitted
/// only where the plane's cut over the widened trim is proved one arc (t2 1218zz13).
const END_ROUNDING: f64 = 64.0 * EPS;
/// The most cells [`within_trim`] encloses, and the most halvings of one, before it gives up.
const MAX_CELLS: u32 = 4096;
const MAX_DEPTH: u32 = 60;

/// How the plane meets a net's trim ([`along_u`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    /// A proved miss on the kept side: every span the range reads is kept by more than the
    /// allowance, or the run's highest end along `v` is strictly kept (`N < 0` past its
    /// bound), so `h < 0` over the whole trim (t2 1218zu: a miss kept within the allowance).
    Clear,
    /// The plane's zeros over the trim are one connected arc of positive length (a graph
    /// over one interval of `v`), no other component: a cap's cut, where one is required, is
    /// that arc. Its existence is witnessed on the trim itself (t2 1218zu: an outside miss,
    /// a miss kept within the allowance and a contact at one corner were read as cuts).
    OneCut,
}

/// The coefficients `c_ij = w_ij h(P_ij)` with outward bounds on their rounding, and each
/// point's distance `h_ij` with its bound, row-major.
struct Coefficients {
    cols: usize,
    c: Vec<f64>,
    ec: Vec<f64>,
    h: Vec<f64>,
    eh: Vec<f64>,
}

impl Coefficients {
    /// `None` where a weight is not positive or a value not finite.
    fn of(net: &NurbsSurface<3>, (o, n): (Point3, Vec3)) -> Option<Self> {
        let pts = net.points();
        let (rows, cols) = (pts.nrows(), pts.ncols());
        let weights = net.weights();
        let mut out = Self {
            cols,
            c: Vec::with_capacity(rows * cols),
            ec: Vec::with_capacity(rows * cols),
            h: Vec::with_capacity(rows * cols),
            eh: Vec::with_capacity(rows * cols),
        };
        let (n, o) = ([n.x, n.y, n.z], [o.x, o.y, o.z]);
        for i in 0..rows {
            for j in 0..cols {
                let q = pts.get(i, j)?;
                let w = weights.map_or(Some(1.0), |x| x.get(i, j).copied())?;
                if !(w > 0.0 && w.is_finite()) {
                    return None;
                }
                // h = sum n_k (q_k - o_k): each difference rounds once (relative EPS), each
                // product once, the sum twice; 8 EPS times the sum of the magnitudes encloses
                // it with room (the cancellation of a far origin is kept: o enters each term)
                let (mut h, mut mag) = (0.0_f64, 0.0_f64);
                for ((qk, ok), nk) in q.iter().zip(o).zip(n) {
                    let d = qk - ok;
                    h += nk * d;
                    mag += (nk * d).abs();
                }
                let eh = 8.0 * EPS * mag;
                let c = w * h;
                let ec = w * eh * (1.0 + 4.0 * EPS) + EPS * c.abs();
                if !(h.is_finite() && eh.is_finite() && c.is_finite() && ec.is_finite()) {
                    return None;
                }
                out.c.push(c);
                out.ec.push(ec);
                out.h.push(h);
                out.eh.push(eh);
            }
        }
        Some(out)
    }

    fn at(&self, i: usize, j: usize) -> Option<(f64, f64)> {
        let k = i * self.cols + j;
        Some((*self.c.get(k)?, *self.ec.get(k)?))
    }

    fn dist(&self, i: usize, j: usize) -> Option<(f64, f64)> {
        let k = i * self.cols + j;
        Some((*self.h.get(k)?, *self.eh.get(k)?))
    }

    /// The `v` coefficients of `N(u, .)`: the rows blended by the `u` basis at `u` (from
    /// `side`), each with its outward bound.
    fn at_u(&self, net: &NurbsSurface<3>, u: f64, side: Approach) -> Option<Vec<(f64, f64)>> {
        let basis = net.knot_vector(ParamAxis::U).basis(u, side).ok()?;
        let (first, vals) = (basis.first(), basis.values());
        let p = net.degree(ParamAxis::U);
        let mut out = Vec::with_capacity(self.cols);
        for j in 0..self.cols {
            let (mut d, mut e) = (0.0_f64, 0.0_f64);
            for (k, &b) in vals.iter().enumerate() {
                if !(b.is_finite() && (-EPS..=1.0 + EPS).contains(&b)) {
                    return None;
                }
                let (c, ec) = self.at(first + k, j)?;
                d += b * c;
                // the basis value's own rounding (Cox-de Boor, a few EPS per level) and the
                // sum's, both relative to |c|
                #[allow(clippy::cast_precision_loss)]
                let r = 8.0 * (p as f64 + 2.0) * EPS;
                e += b.abs() * ec + r * c.abs();
            }
            if !(d.is_finite() && e.is_finite()) {
                return None;
            }
            out.push((d, e));
        }
        Some(out)
    }
}

/// A coefficient's sign read past its bound: `Some(true)` positive, `Some(false)` negative,
/// `None` either.
fn sign((d, e): (f64, f64)) -> Option<bool> {
    if d > e {
        Some(true)
    } else if d < -e {
        Some(false)
    } else {
        None
    }
}

/// The most sign changes along `signs`, each undecided one read either way.
fn most_changes(signs: &[Option<bool>]) -> usize {
    // the most changes so far ending on a positive and on a negative (None: unreachable)
    let (mut pos, mut neg): (Option<usize>, Option<usize>) = (None, None);
    for s in signs {
        let step = |stay: Option<usize>, turn: Option<usize>| match (stay, turn) {
            (None, None) => Some(0),
            (a, b) => a.max(b.map(|x| x + 1)),
        };
        let p = if *s == Some(false) {
            None
        } else {
            step(pos, neg)
        };
        let n = if *s == Some(true) {
            None
        } else {
            step(neg, pos)
        };
        (pos, neg) = (p, n);
    }
    pos.max(neg).unwrap_or(0)
}

/// How the plane `(o, n)` (unit `n` out of the run, kept `h <= 0`) meets `net` over the trim
/// `u` (every `v` of the net) ([`Side`]). `None` where it is not proved: `u` not wholly
/// inside the net, a weight not positive or a value not finite, the spans that are not clear
/// by `on` not one monotone run, or a run's end whose signs along `v` may change more than
/// once (the plane's zeros then may be two arcs or more).
pub(crate) fn along_u(
    net: &NurbsSurface<3>,
    u: Extent1d,
    plane: (Point3, Vec3),
    on: f64,
) -> Option<Side> {
    let p = net.degree(ParamAxis::U);
    let t = net.knots(ParamAxis::U);
    let rows = net.points().nrows();
    let (lo_u, hi_u) = (*t.get(p)?, *t.get(rows)?);
    // the trim wholly inside the net (t2: a range past its end checked only in part)
    if !(on.is_finite() && on >= 0.0 && u.min() >= lo_u && u.max() <= hi_u && u.min() < u.max()) {
        return None;
    }
    let co = Coefficients::of(net, plane)?;
    let cols = co.cols;
    // the knot spans [t_k, t_k+1] of positive length meeting the trim, in u order
    let spans: Vec<usize> = (p..rows)
        .filter(|&k| {
            let (a, b) = (t.get(k).copied(), t.get(k + 1).copied());
            matches!((a, b), (Some(a), Some(b)) if b > a && b > u.min() && a < u.max())
        })
        .collect();
    // each span: clear, else its one strict direction in u (true rising)
    let mut run: Option<(usize, usize, bool)> = None;
    let mut ended = false;
    for (n, &k) in spans.iter().enumerate() {
        let lo = k.checked_sub(p)?;
        let mut clear = true;
        let mut dir: Option<bool> = None;
        let mut mono = true;
        for j in 0..cols {
            for i in lo..=k {
                let (h, eh) = co.dist(i, j)?;
                if !(h + eh < -on) {
                    clear = false;
                }
                if i > lo {
                    let ((c1, e1), (c0, e0)) = (co.at(i, j)?, co.at(i - 1, j)?);
                    let d = c1 - c0;
                    match sign((d, e1 + e0 + EPS * d.abs())) {
                        Some(s) if dir.is_none_or(|x| x == s) => dir = Some(s),
                        _ => mono = false,
                    }
                }
            }
        }
        if clear {
            if run.is_some() {
                ended = true;
            }
            continue;
        }
        let (true, Some(d), false) = (mono, dir, ended) else {
            return None;
        };
        run = match run {
            None => Some((n, n, d)),
            Some((a, _, r)) if r == d => Some((a, n, d)),
            Some(_) => return None,
        };
    }
    let Some((a, b, rising)) = run else {
        return Some(Side::Clear);
    };
    let (ka, kb) = (*spans.get(a)?, *spans.get(b)?);
    let ua = t.get(ka)?.max(u.min());
    let ub = t.get(kb + 1)?.min(u.max());
    let f0 = co.at_u(net, ua, Approach::Above)?;
    let f1 = co.at_u(net, ub, Approach::Below)?;
    let signs = |f: &[(f64, f64)]| f.iter().map(|&x| sign(x)).collect::<Vec<_>>();
    // N strictly monotone in u over the run: on every iso-v line its largest value is at the
    // run's high end (ub rising, ua falling) and its least at the other. The high end's
    // coefficients all strictly negative: N < 0 over the run (a convex combination), a
    // proved miss on the kept side. The low end's all strictly positive: no zero, and the
    // trim is outside the cap, never a cut (t2 1218zu, z = 1 + u)
    let (high, low) = if rising { (&f1, &f0) } else { (&f0, &f1) };
    if high.iter().all(|&x| sign(x) == Some(false)) {
        return Some(Side::Clear);
    }
    if low.iter().all(|&x| sign(x) == Some(true)) {
        return None;
    }
    // existence on the trim (t2 1218zu): two of the run's four corners strictly opposite,
    // past their enclosed errors. The segment between them crosses N = 0 inside the trim
    // (continuity), and where it does, N's strictly positive u derivative gives a root
    // u*(v) on a neighbourhood of that v (implicit function): an arc of positive length. A
    // contact at one corner (z = u + v) or a miss within the allowance has no such pair
    let (vk, q) = (net.knot_vector(ParamAxis::V), net.degree(ParamAxis::V));
    let tv = net.knots(ParamAxis::V);
    let (lo_v, hi_v) = (*tv.get(q)?, *tv.get(cols)?);
    let corner = |f: &[(f64, f64)], v: f64, side: Approach| -> Option<Option<bool>> {
        let basis = vk.basis(v, side).ok()?;
        let (first, vals) = (basis.first(), basis.values());
        let (mut d, mut e) = (0.0_f64, 0.0_f64);
        #[allow(clippy::cast_precision_loss)]
        let r = 8.0 * (q as f64 + 2.0) * EPS;
        for (k, &b) in vals.iter().enumerate() {
            if !(b.is_finite() && (-EPS..=1.0 + EPS).contains(&b)) {
                return None;
            }
            let (c, ec) = *f.get(first + k)?;
            d += b * c;
            e += b.abs() * ec + r * c.abs();
        }
        (d.is_finite() && e.is_finite()).then_some(sign((d, e)))
    };
    let mut corners = Vec::with_capacity(4);
    for f in [&f0, &f1] {
        corners.push(corner(f, lo_v, Approach::Above)?);
        corners.push(corner(f, hi_v, Approach::Below)?);
    }
    let exists = corners.contains(&Some(true)) && corners.contains(&Some(false));
    // N(ua, .) and N(ub, .) each change sign at most once along v, however their undecided
    // coefficients read: {N >= 0} and {N <= 0} along each are intervals, so the v where the
    // root u*(v) exists ({f0 <= 0} and {f1 >= 0} rising, the reverse falling) are one
    (exists && most_changes(&signs(&f0)) <= 1 && most_changes(&signs(&f1)) <= 1)
        .then_some(Side::OneCut)
}

/// The band of the net's `u` a traced cut may fill and still be the arc [`along_u`] proved
/// on the trim `u` (t2 1218zz6, 1218zz13, 1218zz24). The trim widened by the rounding a
/// cut's ends carry ([`END_ROUNDING`] of its largest `|u|` or its width) and restricted to
/// the net's domain, where [`along_u`] proves the plane's zeros over that widened trim one
/// arc too: that arc holds the trim's (the zeros over the trim are a non-empty part of it),
/// so a cut inside the band is on the same single component, never another branch. Else the
/// trim itself: a neighbouring knot span the proof never read (t2: `u` knots `[0, 0, 1, b,
/// b]`, `b` 32 eps past 1, the other branch wholly inside the rounding) is never admitted.
/// Never past the domain's ends: the evaluator continues the end pieces there, so the
/// plane's cut has branches past them too (t2 1218zz24); a cut ending on the domain's end
/// is placed by its exact end ([`within_trim`]), not by a rounding allowance. Decided from
/// the net and the trim alone, before any cut is tested. `None` where the trim is not
/// inside the net's domain or a value is not finite.
pub(crate) fn trace_band(
    net: &NurbsSurface<3>,
    u: Extent1d,
    plane: (Point3, Vec3),
    on: f64,
) -> Option<Extent1d> {
    let p = net.degree(ParamAxis::U);
    let t = net.knots(ParamAxis::U);
    let (lo_u, hi_u) = (*t.get(p)?, *t.get(net.points().nrows())?);
    if !(u.min().is_finite() && u.max().is_finite() && u.min() >= lo_u && u.max() <= hi_u) {
        return None;
    }
    let scale = u.min().abs().max(u.max().abs()).max(u.max() - u.min());
    let allow = END_ROUNDING * scale;
    let wide = Extent1d::new((u.min() - allow).max(lo_u), (u.max() + allow).min(hi_u))?;
    if wide == u || along_u(net, wide, plane, on) == Some(Side::OneCut) {
        Some(wide)
    } else {
        Some(u)
    }
}

/// `2^-969`: a product of magnitude above it has an exact residual (no underflow), so a
/// zero residual there means the product is exact (`scx-num` `eft::two_prod`).
const SAFE_PRODUCT: f64 = f64::from_bits(0x0360_0000_0000_0000);

/// The range of `pcurve`'s `u` over `range` certified by its control hull: a polynomial
/// NURBS curve is a convex combination of its control points at every `t` of its domain, so
/// its `u` lies between their least and greatest `u`, exactly (the stored values, no
/// rounding). A fitted cut whose end control point sits on the domain's end is placed there
/// though its enclosure spills (t2 1218zz24). `None` for another kind, a rational curve or
/// `range` not inside the curve's domain: a rational curve evaluates the ratio of its
/// stored weighted points (each `fl(w p)`) to its weights, which can differ from the stored
/// points `p` (t2 1218zz42: weights `[3, 3]` put `u` at `b + d/3`, past a hull at `b`), so
/// it is enclosed instead.
fn hull_u(pcurve: &Curve2, range: Extent1d) -> Option<(f64, f64)> {
    let Curve2::Nurbs(n) = pcurve else {
        return None;
    };
    let dom = n.domain();
    if !(n.weights().is_none() && range.min() >= dom.min() && range.max() <= dom.max()) {
        return None;
    }
    let xs = n.points().iter().map(|p| p[0]);
    let h0 = xs.clone().fold(f64::INFINITY, f64::min);
    let h1 = xs.fold(f64::NEG_INFINITY, f64::max);
    (h0.is_finite() && h1.is_finite()).then_some((h0, h1))
}

/// `pcurve`'s `u` at `t` as an exact sum `s + e` of two floats, where its stored values give
/// it exactly: a clamped polynomial NURBS curve at its domain's ends (its first and last
/// control points; a rational one evaluates `fl(w p) / w` there, not `p`, t2 1218zz42), a
/// line where `t` times its direction is exact (`origin + dir t`, the sum split by
/// [`eft::two_sum`]). `None` otherwise (the caller encloses it).
///
/// The product is exact where [`eft::two_prod`]'s residual is 0 and cannot have underflowed:
/// a zero factor, or `|dir t| > 2^-969` (`scx-num` `eft`); a residual below the subnormal
/// range rounds to 0 though the product is not exact (t2 1218zz42: direction `-2^-1074`
/// times `0.25` rounds to `-0.0`, a `u` strictly below 0 read as 0). Sum and residual are
/// finite.
fn exact_u(pcurve: &Curve2, t: f64) -> Option<(f64, f64)> {
    match pcurve {
        Curve2::Nurbs(n) if n.weights().is_none() && n.knot_vector().is_clamped() => {
            let dom = n.domain();
            let end = if t == dom.min() {
                n.points().first()
            } else if t == dom.max() {
                n.points().last()
            } else {
                None
            };
            end.map(|p| (p[0], 0.0))
        }
        Curve2::Line(l) => {
            let (o, d) = (l.origin().x, l.direction().x);
            let (p, q) = eft::two_prod(d, t);
            let safe = d == 0.0 || t == 0.0 || p.abs() > SAFE_PRODUCT;
            if !(p.is_finite() && q == 0.0 && safe) {
                return None;
            }
            let (s, e) = eft::two_sum(o, p);
            (s.is_finite() && e.is_finite()).then_some((s, e))
        }
        _ => None,
    }
}

/// Where the plane `(o, n)` crosses `net`'s line `v = v0` (a piece's rail side, the boundary
/// its rail lifts onto) near `u0` (the rail's end), within `over` (row PF5622, t2 1218zzA0:
/// solved on the net itself, never read off a traced cut's end). The plane's distance along
/// the line is `N(u) / W(u)`, `W > 0`, `N`'s coefficients along `u` the net's `w_ij h(P_ij)`
/// ([`Coefficients::of`]) blended by the `v` basis at `v0`, each with an outward bound, and
/// `N(u)` blended from them with its own (never from the line's evaluated point, whose
/// cancellation hides the rounding: t2 1218zzAF). The root is isolated before it is taken: the
/// knot spans from the one holding `u0`, grown one at a time toward the root, must carry
/// coefficients strictly monotone past their rounding (so `N` is strictly monotone there, a
/// convex-hull bound on its derivative) and opposite signs at the bracket's ends past their
/// rounding, so the bracket holds one root and no other. Its enclosure is returned: from
/// each end, the last `u` whose sign is still certified (halved to adjacent floats), so the
/// zero, and every `u` where the rounding leaves the sign undecided, lies between (E10 on
/// the folded block: the root 0 exactly, a value halved to 3.2e-17 inside that zone, a
/// trace ending on 0 read as past it). `None` where `v0` is not in
/// the net's domain, a value is not finite, `u0` is outside `over`, or no such bracket lies
/// within `over`.
pub(crate) fn boundary_root(
    net: &NurbsSurface<3>,
    v0: f64,
    (o, n): (Point3, Vec3),
    u0: f64,
    over: Extent1d,
) -> Option<Extent1d> {
    // `N(., v0)`'s coefficients along `u`: the net's `c_ij = w_ij h(P_ij)`
    // ([`Coefficients::of`]) blended by the `v` basis at `v0`, each with its outward bound
    // (the coefficients' own rounding through the basis, the basis values' and the sum's).
    // Never the iso line's points: at an interior `v0` they are blended already, and their
    // own rounding is not bounded by anything read off them (t2 1218zzAF)
    let all = Coefficients::of(net, (o, n))?;
    let (vk, q) = (net.knot_vector(ParamAxis::V), net.degree(ParamAxis::V));
    let tv = net.knots(ParamAxis::V);
    let rows = net.points().nrows();
    let (v_lo, v_hi) = (*tv.get(q)?, *tv.get(all.cols)?);
    if !(v0 >= v_lo && v0 <= v_hi) {
        return None;
    }
    let side = if v0 < v_hi {
        Approach::Above
    } else {
        Approach::Below
    };
    let bv = vk.basis(v0, side).ok()?;
    #[allow(clippy::cast_precision_loss)]
    let rv = 8.0 * (q as f64 + 2.0) * EPS;
    let mut co = Vec::with_capacity(rows);
    for i in 0..rows {
        let (mut d, mut e) = (0.0_f64, 0.0_f64);
        for (k, &b) in bv.values().iter().enumerate() {
            if !(b.is_finite() && (-EPS..=1.0 + EPS).contains(&b)) {
                return None;
            }
            let (c, ec) = all.at(i, bv.first() + k)?;
            d += b * c;
            e += b.abs() * ec + rv * c.abs();
        }
        if !(d.is_finite() && e.is_finite()) {
            return None;
        }
        co.push((d, e));
    }
    let kv = net.knot_vector(ParamAxis::U);
    let p = net.degree(ParamAxis::U);
    let t = net.knots(ParamAxis::U);
    // the homogeneous numerator `N(u) = sum B_i(u) c_i` with its outward bound, blended from
    // the coefficients themselves (as [`Coefficients::at_u`] does), never from the line's
    // already blended point: opposite control coordinates cancel there, and a bound read
    // off the blended point's magnitude certifies a sign that is rounding residue (t2
    // 1218zzAF: rows `(0,0,-a)`, `(1,0,b)` on `z = 0`, a,b = 3,7 and 5,105, each exact
    // zero outside the returned enclosure). The bound is each coefficient's own rounding
    // through its basis value, plus the basis values' rounding (Cox-de Boor, a few EPS per
    // level) and the sum's, relative to `|c_i|`. `W > 0`, so `N`'s sign is the distance's
    #[allow(clippy::cast_precision_loss)]
    let r = 8.0 * (p as f64 + 2.0) * EPS;
    let u_end = *t.get(rows)?;
    let h = |u: f64| -> Option<(f64, f64)> {
        let side = if u < u_end {
            Approach::Above
        } else {
            Approach::Below
        };
        let basis = kv.basis(u, side).ok()?;
        let (first, vals) = (basis.first(), basis.values());
        let (mut d, mut e) = (0.0_f64, 0.0_f64);
        for (k, &b) in vals.iter().enumerate() {
            if !(b.is_finite() && (-EPS..=1.0 + EPS).contains(&b)) {
                return None;
            }
            let (c, ec) = *co.get(first + k)?;
            d += b * c;
            e += b.abs() * ec + r * c.abs();
        }
        (d.is_finite() && e.is_finite()).then_some((d, e))
    };
    let (lo, hi) = (over.min(), over.max());
    if !(u0 >= lo && u0 <= hi && v0.is_finite()) {
        return None;
    }
    // the knot spans of positive length meeting `over`, and the one holding `u0`
    let spans: Vec<usize> = (p..rows)
        .filter(|&k| {
            matches!((t.get(k), t.get(k + 1)), (Some(&a), Some(&b)) if b > a && b > lo && a < hi)
        })
        .collect();
    let at = spans.iter().position(
        |&k| matches!((t.get(k), t.get(k + 1)), (Some(&a), Some(&b)) if a <= u0 && u0 <= b),
    )?;
    let (mut a, mut b) = (at, at);
    let root_bracket = loop {
        let (ka, kb) = (*spans.get(a)?, *spans.get(b)?);
        // the coefficients those spans read, strictly monotone: one strict sign of each
        // difference past its bound
        let mut dir: Option<bool> = None;
        for i in (ka.checked_sub(p)? + 1)..=kb {
            let ((c1, e1), (c0, e0)) = (*co.get(i)?, *co.get(i - 1)?);
            let d = c1 - c0;
            match sign((d, e1 + e0 + EPS * d.abs())) {
                Some(s) if dir.is_none_or(|x| x == s) => dir = Some(s),
                _ => return None,
            }
        }
        let rising = dir?;
        let ua = t.get(ka)?.max(lo);
        let ub = t.get(kb + 1)?.min(hi);
        let (sa, sb) = (sign(h(ua)?), sign(h(ub)?));
        match (sa, sb) {
            (Some(x), Some(y)) if x != y => break (ua, ub, x),
            // both ends on one side: the root lies on toward the other's sign
            (Some(x), Some(_)) => {
                if x == rising {
                    a = a.checked_sub(1)?;
                } else {
                    b += 1;
                }
            }
            _ => return None,
        }
    };
    let (ua, ub, sa) = root_bracket;
    // the last `u` from `from` toward `to` whose sign is certified `want`: halved to adjacent
    // floats, `from`'s sign certified `want`
    let last = |mut from: f64, mut to: f64, want: bool| -> Option<f64> {
        loop {
            let m = 0.5 * (from + to);
            if !(m > from.min(to) && m < from.max(to)) {
                return Some(from);
            }
            if sign(h(m)?) == Some(want) {
                from = m;
            } else {
                to = m;
            }
        }
    };
    // a certified sign on each side: the plane's zero lies between the two
    let (x, y) = (last(ua, ub, sa)?, last(ub, ua, !sa)?);
    Extent1d::new(x.min(y), x.max(y))
}

/// Whether `pcurve`'s first coordinate (the net's `u`) over `range` stays within `band`, the
/// [`trace_band`] of the trim [`along_u`] proved, so a traced cut is the arc proved there
/// (t2 1218zz6). Its ends and every point between: an end past the band fails, and so does
/// any point between valid ends that leaves it (a branch of the plane's cut elsewhere on the
/// net, whose ends happen to lie within reach of the boundary hits, fails at its ends).
///
/// Certified on an outward enclosure, never on a point search's `tol`: a cell passes where
/// its enclosure lies inside, or where its `u` derivative's enclosure excludes 0 and its two
/// ends lie inside; else it is halved. A point is placed by its exact value where the
/// curve's stored values give it ([`exact_u`]: a cut ending exactly on the band's end, whose
/// outward enclosure spills past it, t2 1218zz24), else by an outward point enclosure; every
/// enclosure is met with the control hull's certified range ([`hull_u`]). So rounding spill
/// at an end is told from a cut that really runs past the band. A cell that
/// cannot be placed inside after [`MAX_DEPTH`] halvings or [`MAX_CELLS`] cells fails (the
/// caller refuses `Crosses`), as does anything not finite.
pub(crate) fn within_trim(pcurve: &Curve2, range: Extent1d, band: Extent1d) -> bool {
    let (lo, hi) = (band.min(), band.max());
    // every enclosure is met with the control hull's `u` range where there is one
    let (h0, h1) = hull_u(pcurve, range).unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
    let inside = |x: Ivl| x.is_finite() && x.lo.max(h0) >= lo && x.hi.min(h1) <= hi;
    // s + e is exact and s its rounding: s > lo exactly when s + e >= lo with s != lo
    let exact = |(s, e): (f64, f64)| {
        s.is_finite() && (s > lo || (s == lo && e >= 0.0)) && (s < hi || (s == hi && e <= 0.0))
    };
    let at = |t: f64| {
        exact_u(pcurve, t).map_or_else(|| inside(pcurve.point_over(Ivl::new(t, t)).x), exact)
    };
    let (a, b) = (range.min(), range.max());
    if !(lo.is_finite() && hi.is_finite() && at(a) && at(b)) {
        return false;
    }
    let mut cells = 0u32;
    let mut stack = vec![(a, b, 0u32)];
    while let Some((a, b, depth)) = stack.pop() {
        if a == b {
            continue;
        }
        cells += 1;
        let j = pcurve.enclose_jet_over(a, b);
        if inside(j.point.x) {
            continue;
        }
        let d = j.d[0].x;
        if d.is_finite() && (d.lo > 0.0 || d.hi < 0.0) {
            // monotone in `u` over the cell: its extremes are its ends
            if at(a) && at(b) {
                continue;
            }
            return false;
        }
        let m = 0.5 * (a + b);
        if !(depth < MAX_DEPTH && cells < MAX_CELLS && a < m && m < b && at(m)) {
            return false;
        }
        stack.push((m, b, depth + 1));
        stack.push((a, m, depth + 1));
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;
    use std::sync::Arc;

    /// A Bezier sheet over `[0, 1]^2`, linear in `v`, its rows (two points each) the `u`
    /// control points.
    fn sheet(rows: Vec<[f64; 3]>, weights: Option<Vec<f64>>) -> NurbsSurface<3> {
        let n = rows.len() / 2;
        let mut ku = vec![0.0; n];
        ku.extend(vec![1.0; n]);
        let net = Net::new(n, 2, rows).unwrap();
        let w = weights.map(|w| Net::new(n, 2, w).unwrap());
        let u = KnotVector::new(n - 1, ku).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, net, w).unwrap()
    }

    /// A Bezier patch over `[0, 1]^2` of degree `(nu - 1, nv - 1)`, its points row by row
    /// (`u` rows of `nv` points).
    fn patch(nu: usize, nv: usize, pts: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> NurbsSurface<3> {
        let knots = |n: usize| {
            let mut k = vec![0.0; n];
            k.extend(vec![1.0; n]);
            KnotVector::new(n - 1, k).unwrap()
        };
        let net = Net::new(nu, nv, pts).unwrap();
        let w = w.map(|w| Net::new(nu, nv, w).unwrap());
        NurbsSurface::new(knots(nu), knots(nv), net, w).unwrap()
    }

    /// t2's first case (review 1218zj): `S = (u, v, (v - 1/2)^2 - 0.04 - u)`, degree (1, 2).
    fn bowl() -> NurbsSurface<3> {
        let z = [[0.21, -0.29, 0.21], [-0.79, -1.29, -0.79]];
        let mut pts = Vec::new();
        for (i, row) in z.iter().enumerate() {
            for (j, zij) in row.iter().enumerate() {
                #[allow(clippy::cast_precision_loss)]
                pts.push([i as f64, 0.5 * j as f64, *zij]);
            }
        }
        patch(2, 3, pts, None)
    }

    /// t2 1218zj: against `z = 0` the bowl's zeros are two arcs (`v` in `[0, 0.3]` and
    /// `[0.7, 1]`), though every `u` difference is -1: its start row changes sign twice
    /// along `v`. Not proved.
    #[test]
    fn a_monotone_net_cut_in_two_arcs_is_not_one_cut() {
        let up = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        assert_eq!(along_u(&bowl(), unit(), up, 1e-5), None);
        // the same net lifted so each end's row keeps one sign along v: one arc
        let mut pts = Vec::new();
        for (i, row) in [[0.3, 0.3, 0.5], [-0.7, -0.7, -0.5]].iter().enumerate() {
            for (j, z) in row.iter().enumerate() {
                #[allow(clippy::cast_precision_loss)]
                pts.push([i as f64, 0.5 * j as f64, *z]);
            }
        }
        assert_eq!(
            along_u(&patch(2, 3, pts, None), unit(), up, 1e-5),
            Some(Side::OneCut)
        );
    }

    /// t2 1218zj: a bilinear patch lying in `x + y + z = 0`: its coefficients are all zero to
    /// rounding, so nothing is proved, whatever the weights' scale or where in the plane its
    /// origin is (a pad unscaled by the weights read 1024 as `OneCut`, and `|n . o|` read an
    /// origin at `2^36 (3, 4, -7)` as `Clear`).
    #[test]
    fn a_patch_in_the_plane_is_not_proved_at_any_scale() {
        let pts = vec![
            [3.0, 4.0, -7.0],
            [4.0, 3.0, -7.0],
            [3.0, 5.0, -8.0],
            [4.0, 4.0, -8.0],
        ];
        let k = 1.0 / 3.0_f64.sqrt();
        let n = Vec3::new(k, k, k);
        let far = 68_719_476_736.0; // 2^36
        for (w, o) in [
            (1.0, Point3::new(0.0, 0.0, 0.0)),
            (1024.0, Point3::new(0.0, 0.0, 0.0)),
            (1.0, Point3::new(3.0 * far, 4.0 * far, -7.0 * far)),
        ] {
            let s = patch(2, 2, pts.clone(), Some(vec![w; 4]));
            assert_eq!(along_u(&s, unit(), (o, n), 1e-5), None, "{w} {o:?}");
        }
    }

    /// t2 1218zj: a trim past the net's end (`u` to 2 on a net ending at 1) is not read in
    /// part: refused.
    #[test]
    fn a_trim_past_the_net_is_refused() {
        let past = Extent1d::new(0.0, 2.0).unwrap();
        let x = (Point3::new(1.5, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        assert_eq!(along_u(&bowl(), past, x, 1e-5), None);
    }

    /// t2 1218zu's bilinear nets `S = (u, v, z(u, v))` over the unit square, against
    /// `z = 0` (normal `+z`, origin zero, allowance 1e-5): `z` at the corners `(0, 0)`,
    /// `(0, 1)`, `(1, 0)`, `(1, 1)`.
    fn bilinear(z: [f64; 4]) -> NurbsSurface<3> {
        let [z00, z01, z10, z11] = z;
        patch(
            2,
            2,
            vec![
                [0.0, 0.0, z00],
                [0.0, 1.0, z01],
                [1.0, 0.0, z10],
                [1.0, 1.0, z11],
            ],
            None,
        )
    }

    fn up() -> (Point3, Vec3) {
        (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
    }

    /// `z = 1 + u`: wholly outside the cap, no zero. Monotone, one sign along each end, but
    /// no cut: never `OneCut`.
    #[test]
    fn a_net_wholly_outside_the_cap_is_no_cut() {
        assert_eq!(
            along_u(&bilinear([1.0, 1.0, 2.0, 2.0]), unit(), up(), 1e-5),
            None
        );
    }

    /// `z = -1 + 0.999999 u`: wholly kept, within the allowance of the plane at `u = 1`: no
    /// zero, a proved miss on the kept side, not a cut.
    #[test]
    fn a_net_kept_within_the_allowance_is_clear() {
        let s = bilinear([-1.0, -1.0, -1e-6, -1e-6]);
        assert_eq!(along_u(&s, unit(), up(), 1e-5), Some(Side::Clear));
    }

    /// `z = 2u - 1` over the trim `u` in `[0, 1/4]`: kept by at least 0.5 there, though the
    /// whole net crosses at `u = 1/2`. The trim decides: `Clear`, never the net's cut.
    #[test]
    fn a_trim_short_of_the_nets_cut_is_clear() {
        let s = bilinear([-1.0, -1.0, 1.0, 1.0]);
        let quarter = Extent1d::new(0.0, 0.25).unwrap();
        assert_eq!(along_u(&s, quarter, up(), 1e-5), Some(Side::Clear));
    }

    /// `z = u + v`: the plane touches the net at the corner `(0, 0)` only, an isolated
    /// contact, not an arc: not proved.
    #[test]
    fn a_contact_at_one_corner_is_no_cut() {
        assert_eq!(
            along_u(&bilinear([0.0, 1.0, 1.0, 2.0]), unit(), up(), 1e-5),
            None
        );
    }

    /// The positive control: `z = 2u - 1` over the whole net, cut once along `u = 1/2`.
    #[test]
    fn a_net_crossed_once_on_its_trim_is_one_cut() {
        let s = bilinear([-1.0, -1.0, 1.0, 1.0]);
        assert_eq!(along_u(&s, unit(), up(), 1e-5), Some(Side::OneCut));
        // and on a trim around the cut
        let mid = Extent1d::new(0.25, 0.75).unwrap();
        assert_eq!(along_u(&s, mid, up(), 1e-5), Some(Side::OneCut));
    }

    /// t2's disjoint-branch net (review 1218zz6): degree (1, 2), `u` knots `[0, 0, 1, 2, 2]`,
    /// `S(u, v) = (u (e + v (1 - v)), v, h(u) - v)` with `h` 0, 2, 0 at `u` = 0, 1, 2 (linear
    /// between) and `e` = 1e-6. Against `z = 0` its zeros are `u = v/2` on `[0, 1]` and
    /// `u = 2 - v/2` on `[1.5, 2]`, whose ends lie within a few `e` of the first's in 3-D.
    fn two_branches() -> NurbsSurface<3> {
        two_branches_to(2.0)
    }

    /// [`two_branches`] with its last `u` knot at `b` (knots `[0, 0, 1, b, b]`): the same
    /// points, so the second span holds the same geometry over `[1, b]`.
    fn two_branches_to(b: f64) -> NurbsSurface<3> {
        let e = 1e-6;
        let (us, hs) = ([0.0, 1.0, 2.0], [0.0, 2.0, 0.0]);
        let (vs, bs) = ([0.0, 0.5, 1.0], [0.0, 0.5, 0.0]);
        let mut pts = Vec::new();
        for (u, h) in us.iter().zip(hs) {
            for (v, b) in vs.iter().zip(bs) {
                pts.push([u * (e + b), *v, h - v]);
            }
        }
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, b, b]).unwrap();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(ku, kv, Net::new(3, 3, pts).unwrap(), None).unwrap()
    }

    fn line(a: [f64; 2], b: [f64; 2]) -> Curve2 {
        Curve2::Line(Line2::through(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])).unwrap())
    }

    /// The control: `along_u` proves one cut on the trim `u` in `[0, 1]`; the trace of the
    /// other branch (pcurve `(2 - t/2, t)`, wholly in `[1.5, 2]`) is not that cut, though its
    /// ends lie within reach of the proved cut's ends. The proved cut's own trace
    /// `(t/2, t)` is.
    #[test]
    fn a_cut_on_the_nets_other_branch_is_not_the_trims() {
        let net = two_branches();
        assert_eq!(along_u(&net, unit(), up(), 1e-5), Some(Side::OneCut));
        // the rounding past `u = 1` reads the other branch's span: not proved, not admitted;
        // none past the domain's end `u = 0` (t2 1218zz24)
        let band = trace_band(&net, unit(), up(), 1e-5).unwrap();
        assert_eq!(band, unit());
        let other = line([2.0, 0.0], [1.5, 1.0]);
        assert!(!within_trim(&other, unit(), band));
        let own = line([0.0, 0.0], [0.5, 1.0]);
        assert!(within_trim(&own, unit(), band));
    }

    /// t2's reparameterised neighbour (review 1218zz13): [`two_branches`] with `u` knots
    /// `[0, 0, 1, b, b]`, `b = 1 + 32 eps`. The second span holds the same geometry, its cut
    /// now the line from `(b, 0)` to `(1 + d/2, 1)` (`d = 32 eps`), wholly inside the ends'
    /// rounding past the trim `[0, 1]` (64 eps) and 0.375 mm from the trim's cut at `v =
    /// 1/2`. `along_u` proves one cut on `[0, 1]` and none on `[0, b]`: the band stays the
    /// trim, the neighbour's trace fails, the intended trace `(t/2, t)` passes.
    #[test]
    fn a_cut_on_a_neighbouring_span_inside_the_rounding_is_not_the_trims() {
        let d = 32.0 * f64::EPSILON;
        let b = 1.0 + d;
        let net = two_branches_to(b);
        assert_eq!(along_u(&net, unit(), up(), 1e-5), Some(Side::OneCut));
        let past = Extent1d::new(0.0, b).unwrap();
        assert_eq!(along_u(&net, past, up(), 1e-5), None);
        let band = trace_band(&net, unit(), up(), 1e-5).unwrap();
        assert_eq!(band, unit());
        let neighbour = line([b, 0.0], [1.0 + 0.5 * d, 1.0]);
        assert!(!within_trim(&neighbour, unit(), band));
        let own = line([0.0, 0.0], [0.5, 1.0]);
        assert!(within_trim(&own, unit(), band));
    }

    /// t2's continued end span (review 1218zz24): degree (2, 2), `u` knots `[0, 0, 0, a, a,
    /// 1, 1, 1]`, `a = 1 - d`, `d = 32 eps`. Over the last span and its continuation past
    /// `u = 1` (the evaluator continues end pieces) `z = -(w - 1/2)(w - 2)`, `w = (u - a)/d`:
    /// one root on the net at `u = 1 - d/2`, the other on the continuation at `u = 1 + d`,
    /// the two constant-`u` lines 0.375 mm apart at `v = 1/2`. The band is the domain
    /// `[0, 1]`, no rounding past its ends: the net's line passes, the continuation's fails.
    #[test]
    fn a_cut_on_the_nets_continuation_past_its_domain_is_not_the_trims() {
        let d = 32.0 * f64::EPSILON;
        let a = 1.0 - d;
        let mut pts = Vec::new();
        for (x, z) in [
            (-1.0, -1.0),
            (-0.5, -1.0),
            (0.0, -1.0),
            (0.5, 0.25),
            (1.0, 0.5),
        ] {
            for (v, b) in [(0.0, 0.0), (0.5, 0.5), (1.0, 0.0)] {
                pts.push([x * (1e-6 + b), v, z]);
            }
        }
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, a, a, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(5, 3, pts).unwrap(), None).unwrap();
        assert_eq!(along_u(&net, unit(), up(), 1e-5), Some(Side::OneCut));
        let band = trace_band(&net, unit(), up(), 1e-5).unwrap();
        assert_eq!(band, unit());
        let on_net = 1.0 - 0.5 * d;
        assert!(within_trim(
            &line([on_net, 0.0], [on_net, 1.0]),
            unit(),
            band
        ));
        let past = 1.0 + d;
        assert!(!within_trim(&line([past, 0.0], [past, 1.0]), unit(), band));
    }

    /// t2's rational pcurve (review 1218zz42): the net's last span ends at `b = 0.1`, `a` two
    /// floats below it (`d = b - a = 2^-55`); over it and its continuation `z = -(4w - 3)(3w -
    /// 4)`, `w = (u - a)/d`, roots at `w = 3/4` (on the net) and `w = 4/3` (past `b`). The trace
    /// `(b, t)` as a degree-1 NURBS with weights `[3, 3]` stores `fl(3b) = 3b + d` and so
    /// evaluates `u = b + d/3`, exactly the continuation's root, 0.146 mm from the net's cut at
    /// `v = 1/2`. Neither its clamped ends nor its control hull (stored points at `u = b`)
    /// place it: over the full range and over `[1/4, 3/4]` (no ends) it fails. The same
    /// trace unweighted (`u = b` exactly) passes on both: the polynomial shortcuts stay.
    #[test]
    fn a_rational_trace_is_placed_by_its_weighted_points_not_its_stored_ones() {
        let b = 0.1_f64;
        let a = b.next_down().next_down();
        let d = b - a;
        assert_eq!(d, f64::from_bits((1023 - 55_u64) << 52));
        let mut pts = Vec::new();
        for (x, z) in [
            (-1.0, -12.0),
            (-0.5, -12.0),
            (0.0, -12.0),
            (0.5, 0.5),
            (1.0, 1.0),
        ] {
            for (v, c) in [(0.0, 0.0), (0.5, 0.5), (1.0, 0.0)] {
                pts.push([x * (1e-6 + c), v, z]);
            }
        }
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, a, a, b, b, b]).unwrap();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(5, 3, pts).unwrap(), None).unwrap();
        let trim = Extent1d::new(0.0, b).unwrap();
        assert_eq!(along_u(&net, trim, up(), 1e-5), Some(Side::OneCut));
        let band = trace_band(&net, trim, up(), 1e-5).unwrap();
        assert_eq!(band, trim);
        let at_b = |weights: Option<Vec<f64>>| {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Curve2::Nurbs(Arc::new(
                NurbsCurve::new(k, vec![[b, 0.0], [b, 1.0]], weights).unwrap(),
            ))
        };
        let inner = Extent1d::new(0.25, 0.75).unwrap();
        let rational = at_b(Some(vec![3.0, 3.0]));
        assert!(rational.point(0.5).x > b);
        assert!(!within_trim(&rational, unit(), band));
        assert!(!within_trim(&rational, inner, band));
        let polynomial = at_b(None);
        assert!(within_trim(&polynomial, unit(), band));
        assert!(within_trim(&polynomial, inner, band));
    }

    /// t2's underflowing line (review 1218zz42): `(0, 0) + t (-2^-1074, 4)` on `t` in `[0,
    /// 1/4]` has `u = -2^-1074 t < 0` for every `t > 0`, but `-2^-1074 * 0.25` rounds to `-0`
    /// with a zero residual (the residual underflows too). Not exact: the line is enclosed
    /// and fails the band `[0, 1]`. With direction `(0, 4)` the product is exact (a zero
    /// factor) and `u = 0` is placed exactly; with direction `(1, 4)` (`u = t`, its ends exact,
    /// its `u` derivative 1) the line passes.
    #[test]
    fn a_line_whose_product_underflows_is_not_placed_exactly() {
        let tiny = f64::from_bits(1);
        let range = Extent1d::new(0.0, 0.25).unwrap();
        let below = line([0.0, 0.0], [-tiny, 4.0]);
        assert!(exact_u(&below, 0.25).is_none());
        assert!(!within_trim(&below, range, unit()));
        let zero = line([0.0, 0.0], [0.0, 4.0]);
        assert_eq!(exact_u(&zero, 0.25), Some((0.0, 0.0)));
        let inside = line([0.0, 0.0], [1.0, 4.0]);
        assert_eq!(exact_u(&inside, 0.25), Some((0.25, 0.0)));
        assert!(within_trim(&inside, range, unit()));
    }

    /// The band widens a trim inside one proved span by the ends' rounding: `z = 2u - 1`
    /// on the trim `[1/4, 3/4]` is one cut, and so is it on the trim widened by 64 eps of
    /// 3/4 at each end. A trace ending 1e-15 past the trim (inside the rounding) is within
    /// it; one ending 1e-9 past is not. On the whole net `[0, 1]` the band is the domain:
    /// nothing past its ends, where the evaluator continues the net (t2 1218zz24).
    #[test]
    fn a_trim_inside_a_proved_span_is_widened_by_the_rounding_only() {
        let s = bilinear([-1.0, -1.0, 1.0, 1.0]);
        let mid = Extent1d::new(0.25, 0.75).unwrap();
        let band = trace_band(&s, mid, up(), 1e-5).unwrap();
        let allow = 64.0 * f64::EPSILON * 0.75;
        assert_eq!(band, Extent1d::new(0.25 - allow, 0.75 + allow).unwrap());
        assert!(within_trim(
            &line([0.5, 0.0], [0.75 + 1e-15, 1.0]),
            unit(),
            band
        ));
        assert!(!within_trim(
            &line([0.5, 0.0], [0.75 + 1e-9, 1.0]),
            unit(),
            band
        ));
        assert_eq!(trace_band(&s, unit(), up(), 1e-5), Some(unit()));
    }

    /// A quadratic trace from `(0.5, 0)` to `(0.5, 1)` through the pole `(1.6, 0.5)`: both
    /// ends inside the trim `[0, 1]`, its middle at `u = 1.05` outside. Fails; the same trace
    /// through the pole `(0.9, 0.5)` (largest `u` 0.7) passes.
    #[test]
    fn a_trace_leaving_the_trim_between_valid_ends_is_not_the_trims() {
        let bow = |x: f64| {
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![[0.5, 0.0], [x, 0.5], [0.5, 1.0]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
        };
        assert!(!within_trim(&bow(1.6), unit(), unit()));
        assert!(within_trim(&bow(0.9), unit(), unit()));
    }

    /// A trace ending on the trim's ends is within its band (the boundary hits are not spent
    /// on a search tolerance): the trim is the net's whole domain (`z = 2u - 1`), the band
    /// the domain with nothing past it, and each end placed by its exact value, though its
    /// outward enclosure spills past the band (`0` encloses to `-5e-324`), as a line and as
    /// the fitted cut's clamped NURBS (its end control points). One ending 1e-9 past either
    /// end is not.
    #[test]
    fn a_trace_ending_on_the_trims_ends_is_within_it() {
        let s = bilinear([-1.0, -1.0, 1.0, 1.0]);
        let band = trace_band(&s, unit(), up(), 1e-5).unwrap();
        assert!(within_trim(&line([0.0, 0.0], [1.0, 1.0]), unit(), band));
        assert!(within_trim(&line([1.0, 0.0], [0.0, 1.0]), unit(), band));
        assert!(!within_trim(
            &line([0.0, 0.0], [1.0 + 1e-9, 1.0]),
            unit(),
            band
        ));
        assert!(!within_trim(&line([-1e-9, 0.0], [1.0, 1.0]), unit(), band));
        let fitted = |x: [f64; 3]| {
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![[x[0], 0.0], [x[1], 0.5], [x[2], 1.0]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
        };
        assert_eq!(band, unit());
        assert!(within_trim(&fitted([0.0, 0.4, 1.0]), unit(), band));
        assert!(within_trim(&fitted([1.0, 0.6, 0.0]), unit(), band));
        assert!(!within_trim(&fitted([-1e-9, 0.4, 1.0]), unit(), band));
        assert!(!within_trim(&fitted([0.0, 0.6, 1.0 + 1e-9]), unit(), band));
    }

    /// E134's near piece (`hell_rim_chamfer`): a fitted cut whose first control point sits
    /// on the band's end `u = 14`, retained from just past the curve's start, where its
    /// point enclosure may spill below 14. Its control hull `[14, 14.2]` places it; a hull
    /// reaching 1e-9 below the band's end does not, and a range past the curve's domain has
    /// no hull.
    #[test]
    fn a_fitted_cut_inside_its_control_hull_is_placed_by_it() {
        let band = Extent1d::new(14.0, 15.0).unwrap();
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let fitted = |x0: f64| {
            let pts = vec![[x0, 0.0], [14.1, 0.5], [14.2, 1.0]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(k.clone(), pts, None).unwrap()))
        };
        let from = Extent1d::new(1e-16, 1.0).unwrap();
        assert_eq!(hull_u(&fitted(14.0), from), Some((14.0, 14.2)));
        assert!(within_trim(&fitted(14.0), from, band));
        assert!(within_trim(&fitted(14.0), unit(), band));
        assert!(!within_trim(&fitted(14.0 - 1e-9), unit(), band));
        let past = Extent1d::new(0.0, 2.0).unwrap();
        assert_eq!(hull_u(&fitted(14.0), past), None);
    }

    fn plane_x(at: f64) -> (Point3, Vec3) {
        (Point3::new(at, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0))
    }

    fn unit() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    #[test]
    fn a_straight_strip_the_cap_crosses_once_is_one_cut() {
        // x from 0 to 2 along u, the cap at x = 1 keeping x >= 1 (its normal -x out of the run)
        let s = sheet(
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
            ],
            None,
        );
        assert_eq!(along_u(&s, unit(), plane_x(1.0), 1e-9), Some(Side::OneCut));
        // the cap past the strip's start keeps all of it: a proved miss
        assert_eq!(along_u(&s, unit(), plane_x(-0.5), 1e-9), Some(Side::Clear));
    }

    #[test]
    fn a_strip_that_comes_back_across_the_cap_is_not_proved() {
        // t2's torus in one span: both ends kept (x = 2) and the middle row past the cap
        // (x = -1 pulls the quadratic to x = 0.5 at u = 1/2, past the cap at 1)
        let s = sheet(
            vec![
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
                [-1.0, 0.0, 0.0],
                [-1.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
            ],
            None,
        );
        assert_eq!(along_u(&s, unit(), plane_x(1.0), 1e-9), None);
    }

    #[test]
    fn a_rational_strip_reads_its_weighted_coefficients() {
        // the middle row weighted 1/2 at x = 1.5: the curve x(u) stays between 0 and 3,
        // increasing, so the cap at x = 1 cuts it once
        let s = sheet(
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.5, 0.0, 0.0],
                [1.5, 1.0, 0.0],
                [3.0, 0.0, 0.0],
                [3.0, 1.0, 0.0],
            ],
            Some(vec![1.0, 1.0, 0.5, 0.5, 1.0, 1.0]),
        );
        assert_eq!(along_u(&s, unit(), plane_x(1.0), 1e-9), Some(Side::OneCut));
    }

    /// A sheet linear in `v` over `u` knots `ku` (degree 1), its boundary `v = 0` along `x`
    /// through the points `xs` (at `y = 0`), `v = 1` the same at `y = 1`.
    fn ridge(xs: &[f64], ku: Vec<f64>) -> NurbsSurface<3> {
        let mut pts = Vec::new();
        for (i, x) in xs.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let u = i as f64;
            for y in [0.0, 1.0] {
                pts.push([u, y, *x]);
            }
        }
        let net = Net::new(xs.len(), 2, pts).unwrap();
        let u = KnotVector::new(1, ku).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, net, None).unwrap()
    }

    /// Row PF5622 (t2 1218zzA0): the cap's crossing of a piece's net boundary is solved on
    /// the net from the rail's end on either side of it (the rail's crossing short of or past
    /// the net's), on either boundary line, over either end's span: the strip `x = u` cut by
    /// the plane `x = 0.3` at `u = 0.3` exactly: its enclosure holds it, a few ulps wide.
    #[test]
    fn a_boundary_crossing_is_solved_on_the_net_from_either_side() {
        let net = sheet(
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ],
            None,
        );
        let plane = (Point3::new(0.3, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        for v0 in [0.0, 1.0] {
            for (u0, over) in [
                (0.3 - 6e-11, Extent1d::new(0.0, 0.9).unwrap()),
                (0.3 + 6e-11, Extent1d::new(0.0, 0.9).unwrap()),
                (0.3 - 6e-11, Extent1d::new(0.1, 1.0).unwrap()),
                (0.3 + 6e-11, Extent1d::new(0.1, 1.0).unwrap()),
            ] {
                let u = boundary_root(&net, v0, plane, u0, over).unwrap();
                assert!(u.min() <= 0.3 && 0.3 <= u.max(), "{v0} {u0}: {u:?}");
                // the zone the rounding leaves undecided, each side of the root at unit
                // slope: `N`'s bound. Coefficients -0.3 and 0.7: each own bound 9 EPS |c|
                // ([`Coefficients::of`]), the `v` blend adds 24 EPS over both of its terms'
                // |c| (degree 1: 2 x 24 EPS |c|), so at most 9 x 0.7 + 48 x 0.7 < 40 EPS;
                // the `u` blend adds 24 EPS (0.3 + 0.7): under 64 EPS a side
                assert!(u.max() - u.min() <= 128.0 * EPS, "{v0} {u0}: {u:?}");
            }
        }
    }

    /// Row PF5622 (t2 1218zzAF): the line `z = (a + b) u - a` from rows `(0, ., -a)` to
    /// `(1, ., b)` on the plane `z = 0`, root `a / (a + b)`. The blended point cancels there,
    /// and a bound read off its magnitude certified rounding residue as a sign: with a, b = 3,
    /// 7 the evaluator gave +4.4e-16 at the float above 3/10 (true -1.1e-16), with 5, 105
    /// -8.9e-16 at the float below 1/22 (true +1.4e-16), each exact zero outside the
    /// enclosure. Now the enclosure holds the zero (the true height `u (a + b) - a`, signed
    /// exactly, is nonpositive at its lower end and nonnegative at its upper) on both boundary
    /// lines and an interior one, and a range ending at the binary64 quotient short of the
    /// zero (`[0, u0]` for 3/10, `[u0, 1]` for 1/22) is no bracket: `None`.
    #[test]
    fn a_boundary_crossing_is_enclosed_where_its_line_cancels() {
        let plane = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        for (a, b) in [(3.0_f64, 7.0_f64), (5.0, 105.0)] {
            let net = sheet(
                vec![[0.0, 0.0, -a], [0.0, 1.0, -a], [1.0, 0.0, b], [1.0, 1.0, b]],
                None,
            );
            let u0 = a / (a + b);
            // `u (a + b) - a` exactly signed: the product split exactly, its high part
            // within a factor 2 of `a` (Sterbenz: the difference is exact)
            let height = |u: f64| {
                let (p, e) = eft::two_prod(u, a + b);
                (p - a) + e
            };
            for v0 in [0.0, 1.0, 0.5] {
                let all = Extent1d::new(0.0, 1.0).unwrap();
                let u = boundary_root(&net, v0, plane, u0, all).unwrap();
                assert!(
                    height(u.min()) <= 0.0 && height(u.max()) >= 0.0,
                    "{a} {b} {v0}: {u:?}"
                );
                let short = if height(u0) > 0.0 {
                    Extent1d::new(u0, 1.0)
                } else {
                    Extent1d::new(0.0, u0)
                }
                .unwrap();
                assert!(height(u0) != 0.0, "{a} {b}");
                assert_eq!(
                    boundary_root(&net, v0, plane, u0, short),
                    None,
                    "{a} {b} {v0}"
                );
            }
        }
    }

    /// Row PF5622 (t2 1218zzA0, the disjoint-branch control): a boundary that comes back
    /// across the plane (`x` through 0, 1, 0 over two spans: crossings at 0.15 and 0.85 of
    /// `x = 0.3`) gives the crossing isolated on the monotone span holding the rail's end,
    /// never the other branch's; a rail end on a span that turns (one Bezier span through 0,
    /// 2, 0) is ambiguous and refused.
    #[test]
    fn a_boundary_crossing_is_isolated_on_its_own_branch() {
        let plane = (Point3::new(0.0, 0.0, 0.3), Vec3::new(0.0, 0.0, 1.0));
        let two = ridge(&[0.0, 1.0, 0.0], vec![0.0, 0.0, 0.5, 1.0, 1.0]);
        let all = Extent1d::new(0.0, 1.0).unwrap();
        // `u` runs 0..2 over the points, the knots 0..1: x = 2u on the first span
        let near = boundary_root(&two, 0.0, plane, 0.16, all).unwrap();
        assert!((near.mid() - 0.15).abs() <= 1e-15, "{near:?}");
        let far = boundary_root(&two, 0.0, plane, 0.84, all).unwrap();
        assert!((far.mid() - 0.85).abs() <= 1e-15, "{far:?}");
        let one = sheet(
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.5, 0.0, 2.0],
                [0.5, 1.0, 2.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ],
            None,
        );
        assert_eq!(boundary_root(&one, 0.0, plane, 0.2, all), None);
    }
}
