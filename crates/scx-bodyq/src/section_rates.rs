// Written for solidcorex. Apache-2.0.
//! [`section`]: the curvature of a surface's normal section and its first two arc-length
//! rates, from the surface's partials to order four at one point: the Sample arm of the rates
//! across a face read through its use (`Owed::SeamRatesSampled`, row PF4603; the pin's
//! SolidCraft `normal_section`, read by its `continuity::station`).
//!
//! At a point `p` with unit normal `n`, the normal section along a unit tangent direction `w`
//! is the curve the plane through `p` spanned by `n` and `w` cuts from the surface. Written as a
//! height over that plane's `w` axis, `h(x) = (r - p) . n` with `x = (r - p) . w`, it starts
//! flat, and at `p` its curvature is `h''`, the curvature's arc-length rate `h'''` and that
//! rate's rate `h'''' - 3 h''^3`.
//!
//! The height's Taylor coefficients come from the surface's: the section is the curve
//! `(u(x), v(x))` on which `(r - p) . w = x` and `(r - p) . t = 0` (`t = w x n`). Expanding `r`
//! about `p` in its partials and solving the two conditions order by order gives each
//! coefficient of `u` and `v` from the 2 x 2 system of the first partials, and the height's
//! coefficient is the normal part of the same expansion. Exact up to rounding at the point;
//! the edge's stations are samples of it.

use scx_num::jet::SurfaceJet;
use scx_num::vector3d::Vec3;

/// The highest total order of partials read.
const ORDER: usize = 4;

/// Taylor coefficients in `x` up to the fourth power (index = power).
type Series = [f64; ORDER + 1];

/// The least `|det|` of the first partials' system, relative to `|S_u| |S_v|`, where the
/// partials span the plane across the section: the pin's `normal_section` bound.
const SPAN: f64 = 1e-12;

/// The normal section of the surface whose partials `jet` holds, at its point with unit normal
/// `normal`, along the unit tangent `w`: its curvature, the curvature's arc-length rate and
/// that rate's rate. `None` where the first partials do not span the plane across the section
/// (a pole) or a value is not finite.
pub(crate) fn section(
    jet: &SurfaceJet<[f64; 3], ORDER>,
    normal: Vec3,
    w: Vec3,
) -> Option<[f64; 3]> {
    let at = |i: usize, j: usize| jet.get(i, j).map(Vec3::from_array);
    let cut = w.cross(normal);
    let (ru, rv) = (at(1, 0)?, at(0, 1)?);
    // [ru.w  rv.w; ru.t  rv.t] [a; b] = rhs, by Cramer's rule
    let (m11, m12, m21, m22) = (ru.dot(w), rv.dot(w), ru.dot(cut), rv.dot(cut));
    let det = m11 * m22 - m12 * m21;
    let scale = ru.dot(ru).sqrt() * rv.dot(rv).sqrt();
    if !(det.abs() > SPAN * scale && scale.is_finite()) {
        return None;
    }
    let mut du: Series = [0.0; ORDER + 1];
    let mut dv: Series = [0.0; ORDER + 1];
    let mut height: Series = [0.0; ORDER + 1];
    for k in 1..=ORDER {
        // the terms of order two and up reach x^k only through the coefficients below k
        let rest = *nonlinear(jet, &du, &dv)?.get(k)?;
        let target = if k == 1 { 1.0 } else { 0.0 };
        let (r1, r2) = (target - rest.dot(w), -rest.dot(cut));
        *du.get_mut(k)? = (r1 * m22 - m12 * r2) / det;
        *dv.get_mut(k)? = (m11 * r2 - r1 * m21) / det;
        *height.get_mut(k)? = rest.dot(normal);
    }
    let [_, _, h2, h3, h4] = height;
    let kappa = 2.0 * h2;
    let out = [kappa, 6.0 * h3, 24.0 * h4 - 3.0 * kappa * kappa * kappa];
    out.iter().all(|x| x.is_finite()).then_some(out)
}

/// `sum over 2 <= i + j <= 4 of d[i][j] du^i dv^j / (i! j!)`, as a series in `x`.
fn nonlinear(
    jet: &SurfaceJet<[f64; 3], ORDER>,
    du: &Series,
    dv: &Series,
) -> Option<[Vec3; ORDER + 1]> {
    let pu = powers(du);
    let pv = powers(dv);
    let mut out = [Vec3::new(0.0, 0.0, 0.0); ORDER + 1];
    for (i, su) in pu.iter().enumerate() {
        for (j, sv) in pv.iter().enumerate().take(ORDER + 1 - i) {
            if i + j < 2 {
                continue;
            }
            let dij = Vec3::from_array(jet.get(i, j)?);
            let term = times(su, sv);
            let weight = 1.0 / (factorial(i) * factorial(j));
            for (o, t) in out.iter_mut().zip(term) {
                *o += dij * (t * weight);
            }
        }
    }
    Some(out)
}

/// `s^0 ... s^4`, truncated to the fourth power of `x`.
fn powers(s: &Series) -> [Series; ORDER + 1] {
    let mut out = [[0.0; ORDER + 1]; ORDER + 1];
    let mut power: Series = [1.0, 0.0, 0.0, 0.0, 0.0];
    for slot in &mut out {
        *slot = power;
        power = times(&power, s);
    }
    out
}

/// The product of two series, truncated to the fourth power.
fn times(a: &Series, b: &Series) -> Series {
    let mut out = [0.0; ORDER + 1];
    for (i, x) in a.iter().enumerate() {
        for (o, y) in out.iter_mut().skip(i).zip(b) {
            *o += x * y;
        }
    }
    out
}

/// `n!` for the orders read.
fn factorial(n: usize) -> f64 {
    (1..=n).fold(1.0, |p, k| p * k as f64)
}
