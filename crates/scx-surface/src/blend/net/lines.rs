// Written for solidcorex. Apache-2.0.
//! The balls' progress over a span whose feet come near interior knot lines of their NURBS
//! supports ([`progress_across`], row PF6407), and the proof that the support is one smooth
//! surface where the feet cross ([`normals_apart`]).

use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::super::{Blend, breaks, station};
use super::{Lines, OFF_LINES, Over, Progress, progress_on};
use crate::Surface;

/// [`super::progress_over`] over the span `[a, b]` whose feet come near the interior knot lines
/// `first` of their NURBS supports ([`lines_met`]), `x` the feet at its middle station (row
/// PF6407: a half-cylinder's wall as its NURBS twin has a knot line down its middle, where no
/// box about a station lies in one piece however short the span).
///
/// Each piece is a polynomial read on past the line ([`station::homes_on`]). The span is
/// proved on the piece its middle station stands on, over the whole span; where that piece's
/// feet reach a line, on the piece beyond it too, over the whole span, and so on. Every
/// station of the span then stands on a piece proved, whatever the parameter the line is
/// crossed at:
///
/// - A piece's feet reach a line where their enclosure holds the knot itself. No margin
///   excuses a piece: a foot any distance past the line stands on the next piece, whose
///   curvature the line leaves free. A run that ends on a line is judged on both sides of it.
/// - Where they cross, the two pieces' offset points are proved one point ([`one_point`]), so
///   the feet solve the next piece's equations too, and the box the next piece's root is alone
///   in holds them ([`breaks::within`]): they are that root. At a corner of two lines the
///   crossing goes over one line and then the other, each proved on the piece it leaves.
///
/// The line a coordinate is read across is the one in its feet's reach, else the nearest
/// within [`station::on_knot`], which only names a candidate: a box that meets any other line
/// is refused by the enclosure ([`station::Home::holds`]).
///
/// `None` where the pieces are not proved to meet smoothly (a crease: the ball rolls on it, on
/// neither piece), or a piece's feet are not proved. Nothing here is sampled.
pub(super) fn progress_across(
    blend: &Blend,
    [a, b]: [f64; 2],
    x: [f64; 4],
    first: Lines,
) -> Option<f64> {
    let mid = 0.5 * (a + b);
    let ts = Ivl::new(a, b);
    let boxed = |lines: Lines| -> Option<([f64; 4], Over)> {
        let x = station::point_root_on(blend, mid, Approach::Above, x, lines)?;
        let ov = station::over_met_on(blend, ts, Approach::Above, x, lines).ok()?;
        Some((x, ov))
    };
    let (x0, ov0) = boxed(first)?;
    let mut pieces = vec![(first, x0, ov0)];
    let mut least = f64::INFINITY;
    let mut next = 0;
    // at most one piece per choice of side, sixteen
    while let Some((lines, x, ov)) = pieces.get(next) {
        let on = progress_on(blend, ts, *x, *lines, ov)?;
        least = least.min(on.least);
        let (lines, root) = (*lines, ov.root);
        next += 1;
        for (q, foot) in root.iter().enumerate() {
            let mut beyond = lines;
            let Some(Some((side, k))) = beyond.get_mut(q / 2).and_then(|l| l.get_mut(q % 2)) else {
                continue;
            };
            let k = *k;
            let (reached, other) = match *side {
                Approach::Below => (foot.hi >= k, Approach::Above),
                Approach::Above => (foot.lo <= k, Approach::Below),
            };
            if !reached {
                continue;
            }
            *side = other;
            // the feet where the line is crossed
            let mut crossing = root;
            if let Some(foot) = crossing.get_mut(q) {
                *foot = Ivl::from(k);
            }
            if !one_point(blend, lines, q, crossing, &on) {
                return None;
            }
            if !pieces.iter().any(|(l, ..)| *l == beyond) {
                let (x, ov) = boxed(beyond)?;
                pieces.push((beyond, x, ov));
            }
            let (.., o) = pieces.iter().find(|(l, ..)| *l == beyond)?;
            if !breaks::within(crossing, o.region) {
                return None;
            }
        }
    }
    least.is_finite().then_some(least)
}

/// The knot line each foot's coordinate may cross over a span whose first, middle and last
/// stations' feet are `at`, each on the side the middle one stands on; `None` where one
/// coordinate's feet reach two.
pub(super) fn lines_met(blend: &Blend, at: [[f64; 4]; 3]) -> Option<Lines> {
    let mut first = OFF_LINES;
    for (s, (support, sides)) in blend.supports().iter().zip(&mut first).enumerate() {
        let Surface::Nurbs(n) = support.surface() else {
            continue;
        };
        for ((c, axis), side) in [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .enumerate()
            .zip(sides)
        {
            let q = 2 * s + c;
            let [p0, pm, p1] = at.map(|x| x.get(q).copied().unwrap_or(f64::NAN));
            let (lo, hi) = (p0.min(p1).min(pm), p0.max(p1).max(pm));
            let kv = n.knot_vector(axis);
            let dom = kv.domain();
            // how far each line near the feet stands from their reach, nought within it
            let mut near: Vec<(f64, f64)> = kv
                .breakpoints()
                .map(|(k, _)| k)
                .filter(|&k| dom.min() < k && k < dom.max())
                .map(|k| ((lo - k).max(k - hi).max(0.0), k))
                .filter(|&(off, k)| off <= station::on_knot(k))
                .collect();
            near.sort_by(|p, q| p.0.total_cmp(&q.0));
            match near.as_slice() {
                [(_, _), (off, _), ..] if *off == 0.0 => return None,
                [(_, k), ..] => {
                    let from = if pm < *k {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    *side = Some((from, *k));
                }
                [] => {}
            }
        }
    }
    Some(first)
}

/// Whether the pieces either side of the line that unknown `q` crosses give one offset point
/// over the feet `crossing` (on that line, the other coordinates on `lines`' pieces), as the
/// ball proved `on` reads them: the point on the line is one by construction, and the unit
/// normals are proved so near ([`normals_apart`]) that the ball's centres off them are one
/// point as the kernel reads points ([`EFF_ZERO`] scaled by the coordinates).
fn one_point(blend: &Blend, lines: Lines, q: usize, crossing: [Ivl; 4], on: &Progress) -> bool {
    let (s, c) = (q / 2, q % 2);
    let (axis, across) = match c {
        0 => (ParamAxis::U, q + 1),
        _ => (ParamAxis::V, q - 1),
    };
    let apart = || -> Option<f64> {
        let Surface::Nurbs(n) = blend.supports().get(s)?.surface() else {
            return None;
        };
        let k = crossing.get(q)?.mid();
        let along = *crossing.get(across)?;
        let other = *lines.get(s)?.get(1 - c)?;
        normals_apart(n, axis, k, along, other)
    };
    let size = on.feet.get(s).copied().unwrap_or(0.0);
    apart().is_some_and(|d| d * on.radius <= EFF_ZERO * (1.0 + size))
}

/// A certified upper bound on the distance between the unit normals of the pieces of `n`
/// either side of the knot `k` of `axis`, over the run `along` of the other direction (one
/// piece there: the one `other` reads past its own line, else the run's middle's).
///
/// A knot repeated less often than the degree joins the homogeneous rows `C1`: the partials
/// are the same, and the answer is nought. At one repeated the degree's times the two pieces
/// share the row of points on the line, and only the partial across it differs. With `H` the
/// homogeneous row and `H-`, `H+` the partials across it, the two tangents and the line's own
/// lie in one plane where `det(H, H', H-, H+)` vanishes, and the sine of the angle between
/// the normals is
///
/// `|S'| |det| / (w^4 |S- x S'| |S+ x S'|)`.
///
/// The determinant is a polynomial along the line. Its coefficients about the run's middle are
/// enclosed one by one, so two pieces that meet smoothly leave their coordinates' rounding,
/// not the width of the run. `None` for a knot repeated more often (the pieces need not meet),
/// for normals a right angle or more apart, or where a part is not enclosed.
pub(super) fn normals_apart(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    k: f64,
    along: Ivl,
    other: Option<(Approach, f64)>,
) -> Option<f64> {
    let kv = n.knot_vector(axis);
    let times = kv.knots().iter().filter(|&&x| x == k).count();
    if times < kv.degree() {
        return Some(0.0);
    }
    if times > kv.degree() {
        return None;
    }
    let across = matches!(axis, ParamAxis::U);
    let cross_axis = if across { ParamAxis::V } else { ParamAxis::U };
    let (home, side) = other.map_or_else(|| (along.mid(), Approach::Above), |(a, line)| (line, a));
    let held = n.knot_vector(cross_axis).span(home, side).ok()?;
    let pair = |x: usize, y: usize| if across { [x, y] } else { [y, x] };
    let uv = if across {
        [Ivl::from(k), along]
    } else {
        [along, Ivl::from(k)]
    };
    let below = pair(kv.span(k, Approach::Below).ok()?, held);
    let above = pair(kv.span(k, Approach::Above).ok()?, held);
    // about a point of the line, so the coordinates' own size does not widen the products
    let about = {
        let (x, w) = n
            .expansion::<1>(below, uv, About::Origin)
            .ok()?
            .homogeneous(0, 0)?;
        About::Point(x.map(|c| c.mid() / w.mid()))
    };
    // the row of order `a` across the line, by powers along it
    let row = |span: [usize; 2], a: usize| -> Option<Row> {
        let e = n.expansion::<1>(span, uv, about).ok()?;
        let mut out: Row = Default::default();
        let mut factorial = 1.0;
        for b in 0.. {
            let [i, j] = pair(a, b);
            let Some(([x, y, z], w)) = e.homogeneous(i, j) else {
                break;
            };
            if b > 1 {
                factorial *= b as f64;
            }
            for (c, h) in out.iter_mut().zip([x, y, z, w]) {
                c.push(h / Ivl::from(factorial));
            }
        }
        (!out[0].is_empty()).then_some(out)
    };
    let h = row(below, 0)?;
    let rate: Row = h.each_ref().map(|c| {
        (c.iter().enumerate().skip(1))
            .map(|(b, &x)| x * Ivl::from(b as f64))
            .collect()
    });
    let (lo, hi) = (row(below, 1)?, row(above, 1)?);
    let s = along - Ivl::from(along.mid());
    let sum = |c: &[Ivl]| c.iter().rev().fold(Ivl::from(0.0), |v, &x| v * s + x);
    let at = |r: &Row| {
        let [x, y, z, w] = r.each_ref().map(|c| sum(c));
        (Vec3::new(x, y, z), w)
    };
    let (x, w) = at(&h);
    if !(w.lo > 0.0) {
        return None;
    }
    let point = x * (Ivl::from(1.0) / w);
    // the partial of the quotient
    let partial = |r: &Row| {
        let (d, dw) = at(r);
        (d - point * dw) * (Ivl::from(1.0) / w)
    };
    let (line, lo_t, hi_t) = (partial(&rate), partial(&lo), partial(&hi));
    let (lo_n, hi_n) = (lo_t.cross(line), hi_t.cross(line));
    if !(lo_n.dot(hi_n).lo > 0.0) {
        return None;
    }
    let widest = s.mag();
    let det = (determinant([&h, &rate, &lo, &hi]).iter().rev()).fold(Ivl::from(0.0), |v, c| {
        v * Ivl::from(widest) + Ivl::from(c.mag())
    });
    let w2 = w * w;
    let sine = line.norm() * det / (w2 * w2 * lo_n.norm() * hi_n.norm());
    // `2 sin(a / 2) = sin(a) / cos(a / 2)`, and `a` is less than a right angle
    let apart = (Ivl::from(2.0).sqrt() * sine).hi;
    apart.is_finite().then_some(apart)
}

/// A homogeneous row `(w x, w y, w z, w)` of a surface, each by powers along the row.
type Row = [Vec<Ivl>; 4];

/// The determinant of four rows, by powers: the first two's minors against the last two's.
fn determinant([a, b, c, d]: [&Row; 4]) -> Vec<Ivl> {
    let times = |x: &[Ivl], y: &[Ivl]| -> Vec<Ivl> {
        let mut out = vec![Ivl::from(0.0); (x.len() + y.len()).saturating_sub(1)];
        for (i, &p) in x.iter().enumerate() {
            for (o, &q) in out.iter_mut().skip(i).zip(y) {
                *o = *o + p * q;
            }
        }
        out
    };
    let add = |mut x: Vec<Ivl>, y: Vec<Ivl>, sign: f64| -> Vec<Ivl> {
        x.resize(x.len().max(y.len()), Ivl::from(0.0));
        for (o, q) in x.iter_mut().zip(y) {
            *o = *o + q * Ivl::from(sign);
        }
        x
    };
    let minor = |p: &Row, q: &Row, [i, j]: [usize; 2]| -> Vec<Ivl> {
        let (Some(pi), Some(pj), Some(qi), Some(qj)) = (p.get(i), p.get(j), q.get(i), q.get(j))
        else {
            return Vec::new();
        };
        add(times(pi, qj), times(pj, qi), -1.0)
    };
    [
        ([0, 1], [2, 3], 1.0),
        ([0, 2], [1, 3], -1.0),
        ([0, 3], [1, 2], 1.0),
        ([1, 2], [0, 3], 1.0),
        ([1, 3], [0, 2], -1.0),
        ([2, 3], [0, 1], 1.0),
    ]
    .into_iter()
    .fold(Vec::new(), |sum, (ij, kl, sign)| {
        add(sum, times(&minor(a, b, ij), &minor(c, d, kl)), sign)
    })
}
