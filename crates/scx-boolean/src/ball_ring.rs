// Written for solidcorex. Apache-2.0.
//! The one circle two balls cross in, and what of either ball is near the other without meeting it
//! (PF6889).
//!
//! Two balls of radius 5 sunk 1e-5 into each other cross in a circle of radius 7.1e-3, and inside it
//! neither stands past 1e-5 from the other. A seam or a pole there is no place of the shape: the
//! ball is smooth across it, and it is on the other ball only where the two balls meet, on that
//! circle. A seam within the reach of the other ball from one side of the circle to the other was read
//! as touching it in the middle and lying on it to both sides, which gave the lens an edge of four
//! fins, and a pole in the middle as a corner on it, which was refused.

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, Edge};
use scx_curve::Circle;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface};

/// The circle two balls cross in.
pub(crate) struct Ring {
    centre: Point3,
    /// The unit vector from the one ball's centre to the other's, square to the circle.
    axis: Vec3,
    radius: f64,
}

impl Ring {
    /// The circle `k` and `s` cross in, where their lens (or the crescent one leaves of the other) is
    /// no thinner than `reach`, to `slack`, the rounding of copies: `reach` holds that rounding
    /// ([`crate::geom::Operands::coincidence`]) and the lens's depth has its own. One thinner is a
    /// touch, and what is in it a part of that.
    pub(crate) fn of(k: &Sphere, s: &Sphere, reach: f64, slack: f64) -> Option<Self> {
        let (c, o) = (k.frame().origin(), s.frame().origin());
        let (r, q, d) = (k.radius().mm(), s.radius().mm(), c.distance(o));
        let axis = (o - c).normalized()?.as_vec();
        if (r + q - d).min(d - (r - q).abs()) < reach - 2.0 * slack {
            return None;
        }
        let x = (d * d + (r - q) * (r + q)) / (2.0 * d);
        Some(Self {
            centre: c + axis * x,
            axis,
            radius: ((r - x) * (r + x)).max(0.0).sqrt(),
        })
    }

    /// How far `p` is from the circle.
    pub(crate) fn from(&self, p: Point3) -> f64 {
        let w = p - self.centre;
        let along = w.dot(self.axis);
        let square = (w - self.axis * along).length();
        fmath::hypot(along, square - self.radius)
    }

    /// How far the circle runs past the plane of `c` on its nearer side, in the circle's own plane:
    /// not positive where the plane misses it.
    fn past(&self, c: &Circle) -> f64 {
        let n = c.frame().z().as_vec();
        let cos = n.dot(self.axis);
        let sin = ((1.0 - cos) * (1.0 + cos)).max(0.0).sqrt();
        self.radius * sin - n.dot(self.centre - c.frame().origin()).abs()
    }
}

/// The two parameters, in the turn about `near`, at which the circle `e` crosses the sphere `s`,
/// the arc between them inside the ball: the circle's plane cuts the ball in a disk, the two circles
/// cross at two places farther apart than `reach`, and their centres are on opposite sides of the
/// chord between those, so between them the arc is at least as deep in the ball as the chord. `None`
/// for any other. (Centres on one side: two circles within the reach of each other all round may cross
/// twice too, and there the arc does lie on the ball.)
pub(crate) fn arc_in_ball(e: &Circle, s: &Sphere, near: f64, reach: f64) -> Option<[f64; 2]> {
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    let (f, r, k) = (e.frame(), e.radius().mm(), s.radius().mm());
    let w = s.frame().origin().map(Ivl::from) - f.origin().map(Ivl::from);
    let n = f.z().as_vec().map(Ivl::from);
    let up = dot(n, w) / dot(n, n);
    let flat = w - n.map(|x| x * up);
    let d = dot(flat, flat).sqrt();
    if !d.is_positive() {
        return None;
    }
    let (ri, ki) = (Ivl::from(r), Ivl::from(k));
    // how far the chord is from the circle's centre, towards the disk's
    let chord = (dot(w, w) + ri * ri - ki * ki) / (d * Ivl::from(2.0));
    let half = ri * ri - chord * chord;
    if !(chord.is_positive() && (d - chord).is_positive() && half.is_positive())
        || half.sqrt().lo * 2.0 <= reach
    {
        return None;
    }
    let to = s.frame().origin() - f.origin();
    let mid = fmath::atan2(
        to.dot(f.y().as_vec()) * e.sense().sign(),
        to.dot(f.x().as_vec()),
    );
    let mid = near + (mid - near + PI).rem_euclid(TAU) - PI;
    let span = fmath::atan2(half.sqrt().mid(), chord.mid());
    Some([mid - span, mid + span])
}

/// Where the seam `ed` of a ball of `body`, on the circle `c`, crosses the ball `s` about the parameter
/// `near` ([`arc_in_ball`]). A seam has its ball on both sides, so it meets `s` where the two balls'
/// circle does ([`Ring`]). `None` for any other edge, and where that circle turns back within `reach`
/// of the seam's plane: the two run along each other there.
pub(crate) fn seam_dip(
    body: &Brep,
    ed: Edge<'_>,
    c: &Circle,
    s: &Sphere,
    near: f64,
    (reach, slack): (f64, f64),
) -> Option<[f64; 2]> {
    let mut own = ed
        .fins()
        .map(|fin| body.face(fin.face).map(scx_brep::Face::surface));
    let (Some(Some(Surface::Sphere(k))), Some(Some(Surface::Sphere(l))), None) =
        (own.next(), own.next(), own.next())
    else {
        return None;
    };
    if k != l || Ring::of(k, s, reach, slack)?.past(c) <= reach {
        return None;
    }
    arc_in_ball(c, s, near, reach)
}
