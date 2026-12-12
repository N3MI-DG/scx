// Written for solidcorex. Apache-2.0.
//! A tie read by the sides of the shared tangent plane (PF3355, not the pin's).
//!
//! **Why.** [`super::sections`] reads a tie past the tangent band only where every face is a
//! plane, a cylinder or an extrusion along the edge, whose sections square to the edge are
//! the same along it. A cone tangent to a cylinder along a ruling (PF3335) has neither: its
//! section square to the ruling grows along it. Its order is still decided by which side of
//! the faces' shared tangent plane each face lies on: two faces leaving the edge in one
//! direction, one proved to lie on the plane's `+n` side and the other on its `-n` side,
//! part in that order however far in they are read.
//!
//! **The certificate.** For a tied pair `a`, `b` the plane `Π` is the one through the edge
//! point `P` at the middle with `n` the first fin's normal there, made square to the line. A
//! cylinder or cone face is the union of the circles of its surface about its axis; near a
//! line edge on it (a ruling, at unit radial direction `e` from the axis, read at the
//! middle), each circle through a point of the ruling at radius `ρ` has signed distance to
//! `Π`, at a turn `ψ` from the ruling, exactly
//!
//! `h(ψ) = h0 + A (1 - cos ψ) + B sin ψ`, `A = -ρ n.e`, `B = ρ n.f`, `f = z x e`,
//!
//! with `h0` the ruling point's own distance. `A`, `B` and `h0` are linear in the height
//! along the axis, so their bounds over the edge are taken at its two ends, widened by the
//! rounding allowance. Since `1 - cos ψ >= 2 ψ^2 / π^2` for `|ψ| <= π`, `h` has the sign of
//! `A` wherever `|ψ|` is past `ψ*`, the larger root of `2 |A| ψ^2 / π^2 = |h0| + |B| ψ`;
//! inside `ψ*` it is within `|h0| + |B| ψ* + |A| ψ*^2 / 2` of the plane (the face's band).
//! The pair is decided when the faces' sides differ, `ψ*` is under a quarter turn for both,
//! and the two bands together are within the contact tolerance: the faces then meet only
//! within the tolerance of each other near the edge (as [`super::sections`] allows) and
//! stand on opposite sides of `Π` past it. Faces on the same side, any other surface, an
//! edge through a cone's apex, or a tie among three or more fins in one direction stay
//! [`crate::findings::Why::Tangent`]. A closed form, no sampling, no new constant; a fixed
//! amount of work per tied pair.

use core::f64::consts::PI;

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::tol::within_contact_tol;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Edgewise;

/// The largest absolute coordinate of `p`.
fn max_dimension(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The axis and radius law of a face that is a union of circles about an axis whose
/// meridian is a line: a cylinder (radius fixed) or a cone (radius `r + k v` at height `v`).
struct Revolved {
    o: Point3,
    z: Vec3,
    r: f64,
    k: f64,
}

impl Revolved {
    fn of(surface: &Surface) -> Option<Self> {
        match surface {
            Surface::Cylinder(c) => Some(Self {
                o: c.frame().origin(),
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm().abs(),
                k: 0.0,
            }),
            Surface::Cone(c) => Some(Self {
                o: c.frame().origin(),
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm(),
                k: c.slope(),
            }),
            _ => None,
        }
    }
}

/// One face's side of the plane through `p` with unit normal `n` (containing the line), over
/// the edge's piece from `ends[0]` to `ends[1]`: `+1.0` or `-1.0`, with the face's band (how
/// far within the plane it may stand inside `ψ*`, see the module doc). `None` where the face
/// is not a cylinder or cone, the edge leaves the nappe or stands on the axis, or no `ψ*`
/// under a quarter turn exists.
fn side(surface: &Surface, p: Point3, n: Vec3, ends: [Point3; 2]) -> Option<(f64, f64)> {
    let rev = Revolved::of(surface)?;
    // The ruling's radial direction, read at the middle.
    let w = p - rev.o;
    let radial = w - rev.z * rev.z.dot(w);
    let e = radial.normalized()?.as_vec();
    let f = rev.z.cross(e);
    let (ne, nf) = (n.dot(e), n.dot(f));
    let mut size = max_dimension(p).max(max_dimension(rev.o));
    let (mut h0, mut b, mut a_lo, mut a_hi) = (0.0_f64, 0.0_f64, f64::INFINITY, 0.0_f64);
    let mut sign = 0.0;
    for x in ends {
        let along = rev.z.dot(x - rev.o);
        let rho = rev.r + rev.k * along;
        if !(rho > 0.0 && rho.is_finite()) {
            return None;
        }
        let on = rev.o + rev.z * along + e * rho;
        size = size.max(max_dimension(on)).max(max_dimension(x));
        h0 = h0.max(n.dot(on - p).abs());
        b = b.max((rho * nf).abs());
        let a = -rho * ne;
        sign = a.signum();
        a_lo = a_lo.min(a.abs());
        a_hi = a_hi.max(a.abs());
    }
    let slack = gamma(32) * size;
    let (h0, b, a_lo, a_hi) = (h0 + slack, b + slack, a_lo - slack, a_hi + slack);
    if a_lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let q = 2.0 * a_lo / (PI * PI);
    let psi = (b + sqrt(b * b + 4.0 * q * h0)) / (2.0 * q);
    if !(psi.is_finite() && psi < 0.5 * PI) {
        return None;
    }
    let band = h0 + b * psi + 0.5 * a_hi * psi * psi;
    band.is_finite().then_some((sign, band))
}

/// The angles of `w`'s pairs round `edge`, a tied pair's read from its faces' sides of their
/// shared tangent plane (see the module doc), the others' at the middle: `None` keeps the
/// tie undecided. `contact` is the body's contact tolerance.
pub(super) fn tie_angles(w: &Edgewise<'_>, contact: Length) -> Option<Vec<f64>> {
    if !matches!(w.curve, Curve::Line(_)) {
        return None;
    }
    let count = w.pairs.len();
    // A tie among three or more fins in one direction: two sides cannot order it.
    let tied = |k: usize| w.pairs.get(k).is_some_and(|q| q.tied());
    if (0..count).any(|k| tied(k) && tied((k + 1) % count)) {
        return None;
    }
    let s = 0.5 * (w.lo + w.hi);
    let p = w.curve.point(s);
    let tan = w.curve.tangent_dir(s, Approach::Above)?.as_vec();
    let ends = [w.curve.point(w.lo), w.curve.point(w.hi)];
    w.pairs
        .iter()
        .map(|q| {
            if !q.tied() {
                return Some(q.theta);
            }
            let (la, lb) = (w.legs.get(q.a)?, w.legs.get(q.b)?);
            let na = la
                .surface
                .normal(la.pc.point(s), [Approach::Above; 2])?
                .as_vec();
            let n = (na - tan * na.dot(tan)).normalized()?.as_vec();
            let d = n.cross(tan) * la.sense.lo;
            let (sa, band_a) = side(la.surface, p, n, ends)?;
            let (sb, band_b) = side(lb.surface, p, n, ends)?;
            let size = max_dimension(p)
                .max(max_dimension(ends[0]))
                .max(max_dimension(ends[1]));
            if sa == sb || !within_contact_tol(band_a + band_b, contact, size) {
                return None;
            }
            // `a` leaves at `d + ε n` on its side, `b` at `d - ε n`: the angle from `a` to
            // `b` about the edge has the sign of `-(d x n) . t` times `sa - sb`.
            let turn = -(d.cross(n).dot(tan)).signum() * (sa - sb).signum();
            Some(turn * q.spread)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Cone, Cylinder};

    use super::*;

    /// The test's cone (radius 4 to 1 over height 6 about `z`) and its ruling through
    /// `(0, 4, 0)`, with the outward normal along it.
    fn cone() -> (Surface, [Point3; 2], Point3, Vec3) {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Cone::new(
            f,
            Length::from_mm(4.0),
            -scx_num::fmath::atan(0.5),
            Sense::Forward,
        )
        .unwrap();
        let s5 = 5.0f64.sqrt();
        let d = Vec3::new(0.0, -1.0 / s5, 2.0 / s5);
        let n = Vec3::new(0.0, 2.0 / s5, 1.0 / s5);
        let x0 = Point3::new(0.0, 4.0, 0.0) + d * 1.5;
        (Surface::Cone(c), [x0, x0 + d * 3.0], x0 + d * 1.5, n)
    }

    fn cylinder(off: f64) -> Surface {
        let (_, [x0, x1], _, n) = cone();
        let f = Frame::new(x0 + n * off, (x1 - x0).normalized().unwrap().as_vec(), n).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    #[test]
    fn a_cone_and_a_cylinder_on_its_ruling_lie_on_opposite_sides() {
        let (c, ends, p, n) = cone();
        let (sc, bc) = side(&c, p, n, ends).unwrap();
        let (sy, by) = side(&cylinder(1.0), p, n, ends).unwrap();
        assert_eq!((sc, sy), (-1.0, 1.0));
        assert!(bc + by < 1e-12, "{bc} {by}");
    }

    #[test]
    fn a_cylinder_inside_the_cone_s_ruling_is_on_the_cone_s_side() {
        // The cylinder's axis 1 inside the ruling: both faces curve away from `n`, so the
        // sides cannot order them and the tie stays undecided.
        let (c, ends, p, n) = cone();
        let (sc, _) = side(&c, p, n, ends).unwrap();
        let (sy, _) = side(&cylinder(-1.0), p, n, ends).unwrap();
        assert_eq!(sc, sy);
    }

    #[test]
    fn a_cylinder_tilted_off_the_plane_has_no_side() {
        // A plane turned 1e-3 about the ruling: the cylinder crosses it a few thousandths of a turn
        // in, its band about 1e-5, far past the contact tolerance.
        let (_, ends, p, n) = cone();
        let t = (ends[1] - ends[0]).normalized().unwrap().as_vec();
        let tilted = (n + t.cross(n) * 1e-3).normalized().unwrap().as_vec();
        let (_, band) = side(&cylinder(1.0), p, tilted, ends).unwrap();
        assert!(
            !within_contact_tol(band, Length::from_mm(1e-7), 10.0),
            "{band}"
        );
    }

    #[test]
    fn a_plane_has_no_side() {
        let (_, ends, p, n) = cone();
        let f = Frame::new(p, n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        assert!(side(&plane, p, n, ends).is_none());
    }
}
