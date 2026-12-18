// Written for solidcorex. Apache-2.0.
//! Row PF5338 s4e3c: a bound on the signed distance from a cap's plane over a blend face's
//! net (review-batch-1218l-response.md: "bound signed plane distance over the trimmed net
//! with its error allowance, subdividing mixed spans or retaining Partial").
//!
//! For the plane through `o` with unit normal `n` out of the run, `h(X) = n . (X - o)` is kept
//! where `h <= 0`. On a NURBS net with positive weights `h(S(u, v))` has the sign of the
//! polynomial spline `N(u, v) = sum w_ij h(P_ij) N_i(u) N_j(v)` (the denominator is positive),
//! so the coefficients `c_ij = w_ij h(P_ij)` decide it without sampling:
//!
//! - over a knot span in `u` whose coefficients are all below `-on` divided by the span's
//!   least weight, every point lies on the kept side by more than `on` (a rational patch with
//!   positive weights lies in the convex hull of its Euclidean points, here the span's rows);
//! - over a span where every difference `c_ij - c_(i-1)j` of the rows it reads has one strict
//!   sign, `dN/du` has that sign (its B-spline coefficients are those differences times
//!   `p / (t_(i+p) - t_i) > 0`), so along every iso-`v` line `h` crosses zero at most once
//!   there.
//!
//! A net whose spans, walked away from the cap, are each one or the other (the monotone ones
//! falling away from the cap) meets the plane in at most one point on every iso-`v` line: the
//! cap's cut is a graph over `v`, one connected cut, and nothing past it comes back across.
//! t2's torus (`S = ((4 + sin p) cos t, (4 + sin p) sin t, -cos p)`, both rails and both end
//! sections kept, the middle past the plane) fails both tests on its middle span.
//!
//! The allowance: each coefficient is rounded once in the dot product and once in the
//! product by the weight; a difference or a bound counts only past `PAD` times the
//! coefficients' magnitude, the error of those roundings with room to spare.

use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The rounding allowance on a coefficient, relative to the largest magnitude read.
const PAD: f64 = 64.0 * f64::EPSILON;

/// How the cap's signed distance runs over a net's spans in `u` ([`along_u`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    /// Every span the range reads is kept by more than the allowance: the plane misses it.
    Clear,
    /// Each span is clear or falls strictly away from the cap: the plane cuts every iso-`v`
    /// line at most once, a single cut.
    OneCut,
}

/// How the plane `(o, n)` (unit `n` out of the run, kept `h <= 0`) meets `net` over `u`
/// (every `v`), the cap at `u`'s low end where `cap_low`, else its high end ([`Side`]).
/// `None` where it is not proved: a span neither clear by `on` nor monotone falling away from
/// the cap, a weight that is not positive, or `u` outside the net.
pub(crate) fn along_u(
    net: &NurbsSurface<3>,
    u: Extent1d,
    (o, n): (Point3, Vec3),
    cap_low: bool,
    on: f64,
) -> Option<Side> {
    let p = net.degree(ParamAxis::U);
    let t = net.knots(ParamAxis::U);
    let pts = net.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    let weights = net.weights();
    let ho = n.dot(Vec3::new(o.x, o.y, o.z));
    // the coefficients c_ij = w_ij h(P_ij) and their weights, row by row
    let mut c = Vec::with_capacity(rows * cols);
    let mut w = Vec::with_capacity(rows * cols);
    let mut big = ho.abs();
    for i in 0..rows {
        for j in 0..cols {
            let q = pts.get(i, j)?;
            let wij = weights.map_or(Some(1.0), |x| x.get(i, j).copied())?;
            if !(wij > 0.0) {
                return None;
            }
            // the points are Euclidean; the coefficient is the weight times the distance
            let h = n.x * q[0] + n.y * q[1] + n.z * q[2] - ho;
            big = big
                .max(h.abs())
                .max((n.x * q[0]).abs() + (n.y * q[1]).abs() + (n.z * q[2]).abs());
            c.push(wij * h);
            w.push(wij);
        }
    }
    let pad = PAD * big;
    let at = |i: usize, j: usize| c.get(i * cols + j).copied();
    // the knot spans [t_k, t_k+1] of positive length meeting the open range, in u order
    let spans: Vec<usize> = (p..rows)
        .filter(|&k| {
            let (a, b) = (t.get(k).copied(), t.get(k + 1).copied());
            matches!((a, b), (Some(a), Some(b)) if b > a && b > u.min() && a < u.max())
        })
        .collect();
    if spans.is_empty() {
        return None;
    }
    // walked from the cap, `h` falls when it decreases away from it
    let falls = |d: f64| if cap_low { d < -pad } else { d > pad };
    let mut cut = false;
    for &k in &spans {
        let lo = k.checked_sub(p)?;
        let mut clear = true;
        let mut mono = true;
        for j in 0..cols {
            for i in lo..=k {
                let (ci, wi) = (at(i, j)?, w.get(i * cols + j).copied()?);
                // the point's distance is c / w: kept by more than `on`
                if !(ci / wi < -on - pad) {
                    clear = false;
                }
                if i > lo && !falls(ci - at(i - 1, j)?) {
                    mono = false;
                }
            }
        }
        if !clear {
            if !mono {
                return None;
            }
            cut = true;
        }
    }
    Some(if cut { Side::OneCut } else { Side::Clear })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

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
        assert_eq!(
            along_u(&s, unit(), plane_x(1.0), true, 1e-9),
            Some(Side::OneCut)
        );
        // the cap past the strip's start keeps all of it
        assert_eq!(
            along_u(&s, unit(), plane_x(-0.5), true, 1e-9),
            Some(Side::Clear)
        );
        // walked from the wrong end the distance rises: not proved
        assert_eq!(along_u(&s, unit(), plane_x(1.0), false, 1e-9), None);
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
        assert_eq!(along_u(&s, unit(), plane_x(1.0), true, 1e-9), None);
        assert_eq!(along_u(&s, unit(), plane_x(1.0), false, 1e-9), None);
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
        assert_eq!(
            along_u(&s, unit(), plane_x(1.0), true, 1e-9),
            Some(Side::OneCut)
        );
    }
}
