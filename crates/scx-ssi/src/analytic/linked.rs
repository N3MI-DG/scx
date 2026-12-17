// Written for solidcorex. Apache-2.0.
//! Two ring tori linked so that they touch along two circles and share no volume (row PF5216,
//! SolidCraft #32155): each torus's centre lies on the other's centre circle, the axes are
//! square to each other and to the line through the centres, and the tube radii add up to the
//! common major radius. The general method's critical solve cannot isolate a contact along a
//! curve: it sweeps the circle box by box to the resolution. The pin traces the contact
//! curves with its tangent curve pass (`find_tangent_curves`); here they are read off the
//! shapes, before any solve, as [`super::bend::meridian`] reads two bends' meridian.
//!
//! # The closed form
//!
//! Let `A` have centre `o_A`, axis `z_A`, radii `R` and `r_A`, and `B` centre `o_B`, axis
//! `z_B`, radii `R` and `r_B`, with `|o_B - o_A| = R`, `z_A` and `z_B` square to each other
//! and to `x = (o_B - o_A) / R`, and `r_A + r_B = R`. Put `o_A` at the origin, `z_A = z` and
//! `z_B = y`: `A`'s centre circle is `R (cos a, sin a, 0)` and `B`'s is
//! `(R + R cos b, 0, R sin b)`. Between a point of each,
//!
//! ```text
//! |q_A - q_B|^2 = R^2 (1 + 2 (1 - cos a)(1 + cos b)) >= R^2,
//! ```
//!
//! with equality only where `q_A = o_B` (`a = 0`) or `q_B = o_A` (`b = pi`). A point `p` is on
//! or in a tube where its distance `d` from the tube's centre circle is at most the tube's
//! radius; by the triangle inequality through the nearest points of the two circles,
//! `d_A(p) + d_B(p) >= R = r_A + r_B`. So no point is inside both tubes, and a point on both
//! has `d_A = r_A`, `d_B = r_B` and lies on a segment of length `R` between the circles: the
//! two tubes share no volume and meet exactly on
//!
//! - `C_1`, the circle about `o_B` of radius `r_A` square to `z_B` (`A`'s meridian at `o_B`,
//!   `B`'s inner equator), and
//! - `C_2`, the circle about `o_A` of radius `r_B` square to `z_A` (`B`'s meridian at `o_A`,
//!   `A`'s inner equator),
//!
//! where they are tangent (both normals along the segment). The two circles cross once, at
//! `o_A + r_B x = o_B - r_A x`, where the contact is of higher order: a branch point.
//!
//! Each condition is read within the tolerance: the shapes' departures (in length, a tilt
//! carried over the reach `R + r`) add up to at most `tol`, so the circles stand within it of
//! the surfaces and the tubes overlap by no more than it (the depth rule of [`super`]). The
//! circles are clipped to both extents; each torus's tube-angle sides cut the circle that is
//! its meridian, as [`super::bend`] cuts its meridian.

use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface, Torus};

use super::bend::ring_tube_sides;
use super::clip::{Axes, Clip, Part, Raw, Shape};
use super::section::{Found, clipped};
use super::{Contact, Intersection};

/// `a` over `ae` against `b` over `be` when they are two ring tori linked and touching along
/// two circles (module docs), within `tol`: both circles, tangent, cut at their crossing and
/// clipped to both extents. `None` for any other pair.
pub(super) fn touching(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
        return None;
    };
    let link = Link::of(ta, tb, tol)?;
    let clip = Clip::new(Part::of(a, ae)?, Part::of(b, be)?, tol);
    let mut found = Found::default();
    // `C_1`: `A`'s meridian about `o_B`, in the plane of `x` and `z_A`; its tube sides are
    // `A`'s.
    let mut c1 = Raw::new(
        Shape::Conic {
            c: link.ob,
            a: link.x * link.ra,
            b: link.za * link.ra,
            circle: true,
        },
        Contact::Tangent,
    );
    ring_tube_sides(ta, ae, link.ob, &mut c1);
    // `C_2`: `B`'s meridian about `o_A`, in the plane of `x` and `z_B`; its tube sides are
    // `B`'s.
    let mut c2 = Raw::new(
        Shape::Conic {
            c: link.oa,
            a: link.x * link.rb,
            b: link.zb * link.rb,
            circle: true,
        },
        Contact::Tangent,
    );
    ring_tube_sides(tb, be, link.oa, &mut c2);
    found.raws.push(c1);
    found.raws.push(c2);
    // The crossing, halfway between its two readings.
    let ends = [link.oa + link.x * link.rb, link.ob - link.x * link.ra];
    found.branches.push(ends[0] + (ends[1] - ends[0]) * 0.5);
    Some(clipped(&clip, found, tol))
}

/// The two tori's frames, as the module docs place them.
struct Link {
    oa: Point3,
    ob: Point3,
    /// From `o_A` to `o_B`, unit.
    x: Vec3,
    /// `A`'s axis, made square to `x`.
    za: Vec3,
    /// `B`'s axis, made square to `x` and `z_A`.
    zb: Vec3,
    ra: f64,
    rb: f64,
}

impl Link {
    /// The link of `a` and `b` in either order of roles (the roles are symmetric: `A` is the
    /// first), or `None` when a condition misses by more than `tol` in all.
    fn of(a: &Torus, b: &Torus, tol: f64) -> Option<Self> {
        let (xa, xb) = (
            Axes::new(a.frame(), a.sense()),
            Axes::new(b.frame(), b.sense()),
        );
        let (big_a, big_b) = (a.major().mm(), b.major().mm());
        let (ra, rb) = (a.minor().mm(), b.minor().mm());
        let w = xb.o - xa.o;
        let d = w.length();
        let x = w.normalized()?.as_vec();
        let (za, zb) = (xa.z, xb.z);
        let reach = d + ra.max(rb);
        // Each centre on the other's centre circle (in its plane, at its radius), the radii
        // adding up, and the axes square to each other and to the line of centres.
        let off = (d - big_a).abs()
            + (d - big_b).abs()
            + (ra + rb - d).abs()
            + w.dot(za).abs()
            + w.dot(zb).abs()
            + za.dot(zb).abs() * reach;
        if off.is_nan() || off > tol {
            return None;
        }
        let za = (za - x * za.dot(x)).normalized()?.as_vec();
        let zb = zb - x * zb.dot(x);
        let zb = (zb - za * zb.dot(za)).normalized()?.as_vec();
        Some(Self {
            oa: xa.o,
            ob: xb.o,
            x,
            za,
            zb,
            ra,
            rb,
        })
    }
}
