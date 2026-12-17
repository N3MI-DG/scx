// Written for solidcorex. Apache-2.0.
//! Whether one segment is a piece of another: for cubics the pin's `Seg2::cubic_contains`
//! (`prism/profile.rs`, #21076, PF1640), which SolidCraft uses to find the sketch spline a
//! trimmed profile span came from; for rational quadratics (conic arcs: ellipses, hyperbolas)
//! the same test on the homogeneous blossom (PF5122, beyond the pin: it has no conic test, so
//! a trimmed ellipse piece finds no source).
//!
//! | pin | scx | difference |
//! |---|---|---|
//! | `Seg2::cubic_contains(&self, piece)` | [`Segment::contains_piece`] | none for cubics: same candidates (Bernstein roots of one coordinate), same blossom test, same tolerance |
//! | none | [`Segment::contains_piece`] on [`Segment::Conic`] | beyond the pin (PF5122): the cubic test carried to the homogeneous blossom, the piece's weight checked too |

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};

use crate::Segment;

/// The pin's root search for an end of the piece (`cubic_contains` passes depth 48 and a
/// work budget of 128 halvings to `bernstein_roots`).
const END_ROOTS: RootLimits = RootLimits {
    depth: 48,
    subdivisions: 128,
};

/// The span's control hull and the pin's containment tolerance (`cubic_contains`): 128
/// roundoff units at the span's largest coordinate (at least 1), capped at 1e-9.
fn hull_and_tol(controls: &[Point2]) -> Option<(Extent2d, f64)> {
    let hull = Extent2d::hull(controls.iter().copied())?;
    let scale = hull
        .min()
        .to_vec()
        .length()
        .max(hull.max().to_vec().length())
        .max(1.0);
    Some((hull, (128.0 * f64::EPSILON * scale).min(1e-9)))
}

/// The coordinate of a point to invert at an end of the piece: the one that changes fastest
/// along the piece there (the hull's wider one where the tangent is zero). The wider
/// coordinate of the whole span can turn at the end and lose the parameter to rounding while
/// the other still tells nearby points apart.
fn end_coord(hull: &Extent2d, tangent: Vec2) -> impl Fn(Point2) -> f64 {
    let direction = if tangent.x == 0.0 && tangent.y == 0.0 {
        hull.size()
    } else {
        tangent
    };
    let along_x = direction.x.abs() >= direction.y.abs();
    move |q: Point2| if along_x { q.x } else { q.y }
}

/// The candidate parameters of one end: the span's ends `0` and `1` (a crossing there can
/// differ by roundoff in the chosen coordinate) and the roots in `[0, 1]` of the Bernstein
/// polynomial `c` (the chosen coordinate less the end's).
fn candidates(c: &[f64]) -> Vec<f64> {
    let mut roots = vec![0.0, 1.0];
    roots.extend(bernstein_roots(c, 0.0, 1.0, END_ROOTS).places);
    roots
}

impl Segment {
    /// Whether `piece` is the restriction of this segment to a nonempty interval of `[0, 1]`,
    /// in either direction, within control-point roundoff (at most 1e-9 mm): for two
    /// [`Segment::Cubic`]s the pin's `Seg2::cubic_contains` (#21076), for two
    /// [`Segment::Conic`]s its homogeneous counterpart (PF5122). False for any other pair.
    ///
    /// A root of one coordinate (the one that changes fastest along the piece at that end)
    /// only proposes a parameter for each end of the piece, the span's ends `0` and `1`
    /// always among them; the piece is accepted only when the controls of the restriction to
    /// `[u, v]`, read off the span's blossom, all lie within the tolerance of the piece's
    /// controls (and, for a conic, the weights agree; see [`Segment::conic_contains`]). By the
    /// convex hull property that bounds the whole piece against the restriction. A root
    /// search that runs out of halvings only leaves more candidates; each is still checked
    /// by the blossom, so the answer never rests on an unchecked root.
    ///
    /// The tolerance is the pin's: 128 units of roundoff at the span's largest coordinate
    /// (at least 1), capped at 1e-9.
    #[must_use]
    pub fn contains_piece(&self, piece: &Segment) -> bool {
        match (*self, *piece) {
            (
                Self::Cubic { start, c1, c2, end },
                Self::Cubic {
                    start: a,
                    c1: b,
                    c2: c,
                    end: d,
                },
            ) => cubic_contains([start, c1, c2, end], [a, b, c, d]),
            (
                Self::Conic {
                    start,
                    apex,
                    end,
                    weight,
                },
                Self::Conic {
                    start: a,
                    apex: b,
                    end: d,
                    weight: w,
                },
            ) => Self::conic_contains([start, apex, end], weight, [a, b, d], w),
            _ => false,
        }
    }

    /// [`Segment::contains_piece`] for rational quadratics (PF5122): the span's controls `p`
    /// of middle weight `w` (end weights 1), the piece's `q` of middle weight `wq`.
    ///
    /// The span's homogeneous blossom `H(s, t) = (1-s)(1-t) P0 + ((1-s)t + s(1-t)) P1 + st P2`
    /// over `P0 = (p0, 1)`, `P1 = (w p1, w)`, `P2 = (p2, 1)` gives the restriction to `[u, v]`
    /// as `H(u,u)`, `H(u,v)`, `H(v,v)`; brought back to end weights 1 (the form every conic
    /// part is held in, unique for an arc) its controls are their projections and its weight
    /// `W(u,v) / sqrt(W(u,u) W(v,v))`. A candidate end is a root of the chosen coordinate's
    /// numerator, the quadratic Bernstein polynomial `(p0 - x, w (p1 - x), p2 - x)`.
    ///
    /// Accepted when the three controls lie within the tolerance and the weight differs by
    /// at most what moves a point of the piece by the tolerance: a point is
    /// `(b0 q0 + b1 w q1 + b2 q2) / (b0 + b1 w + b2)`, whose derivative in `w` is
    /// `b1 (q1 - point) / (b0 + b1 w + b2)`, at most `|q1 - point| / (2 min(1, w))` in length,
    /// with `|q1 - point|` at most the piece's hull diagonal. So the piece lies within twice
    /// the tolerance of the restriction everywhere.
    fn conic_contains(p: [Point2; 3], w: f64, q: [Point2; 3], wq: f64) -> bool {
        let Some((hull, tol)) = hull_and_tol(&p) else {
            return false;
        };
        let [a, b, d] = q;
        if w.is_nan()
            || wq.is_nan()
            || w <= 0.0
            || wq <= 0.0
            || !hull.contains_point(a, tol)
            || !hull.contains_point(d, tol)
        {
            return false;
        }
        let params = |x: Point2, tangent: Vec2| {
            let coord = end_coord(&hull, tangent);
            let t = coord(x);
            candidates(&[coord(p[0]) - t, w * (coord(p[1]) - t), coord(p[2]) - t])
        };
        let ends = params(d, d - b);
        // The homogeneous blossom: the point (weighted) and its weight.
        let blossom = |s: f64, t: f64| {
            let (b0, b1, b2) = ((1.0 - s) * (1.0 - t), (1.0 - s) * t + s * (1.0 - t), s * t);
            let weight = b0 + b1 * w + b2;
            let x = b0 * p[0].x + b1 * w * p[1].x + b2 * p[2].x;
            let y = b0 * p[0].y + b1 * w * p[1].y + b2 * p[2].y;
            (Point2::new(x / weight, y / weight), weight)
        };
        let Some(qhull) = Extent2d::hull(q) else {
            return false;
        };
        let reach = qhull.size().length();
        params(a, b - a).into_iter().any(|u| {
            let (at_u, wu) = blossom(u, u);
            at_u.distance(a) <= tol
                && ends.iter().copied().any(|v| {
                    if u == v {
                        return false;
                    }
                    let (at_v, wv) = blossom(v, v);
                    let (mid, wm) = blossom(u, v);
                    let weight = wm / (wu * wv).sqrt();
                    at_v.distance(d) <= tol
                        && mid.distance(b) <= tol
                        && (weight - wq).abs() * reach <= tol * 2.0 * weight.min(wq).min(1.0)
                })
        })
    }
}

/// The cubic arm of [`Segment::contains_piece`]: the pin's `Seg2::cubic_contains`.
fn cubic_contains(controls: [Point2; 4], piece: [Point2; 4]) -> bool {
    let [p0, p1, p2, p3] = controls;
    let [a, b, c, d] = piece;
    let Some((hull, tol)) = hull_and_tol(&controls) else {
        return false;
    };
    if !hull.contains_point(a, tol) || !hull.contains_point(d, tol) {
        return false;
    }
    // The span's parameters where the chosen coordinate meets `p`'s.
    let params = |p: Point2, tangent: Vec2| {
        let coord = end_coord(&hull, tangent);
        candidates(&controls.map(|q| coord(q) - coord(p)))
    };
    let ends = params(d, d - c);
    // The cubic's blossom: restricting to [u, v] gives B(u,u,u), B(u,u,v), B(u,v,v),
    // B(v,v,v), equally for a reversed interval (u > v).
    let blossom = |s: f64, t: f64, u: f64| {
        let ab = p0.lerp(p1, s);
        let bc = p1.lerp(p2, s);
        let cd = p2.lerp(p3, s);
        ab.lerp(bc, t).lerp(bc.lerp(cd, t), u)
    };
    params(a, b - a).into_iter().any(|u| {
        blossom(u, u, u).distance(a) <= tol
            && ends.iter().copied().any(|v| {
                u != v
                    && blossom(v, v, v).distance(d) <= tol
                    && blossom(u, u, v).distance(b) <= tol
                    && blossom(u, v, v).distance(c) <= tol
            })
    })
}
