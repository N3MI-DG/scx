// Written for solidcorex. Apache-2.0.
//! The ball's lune at a valley's change-over (row PF5338).
//!
//! Where a round's support turns across a knot line toward the ball (a valley), the sampled
//! trace joins the two pieces at the change-over station ([`super::Blend::rail_joint_sampled`]):
//! one ball touches the other support at its foot `w` and the two pieces at `pa` (the near
//! piece) and `pb` (the far piece) at once. The centre curve turns there, about the axis
//! from the centre to `w`, from the near piece's round to the far piece's, and the true
//! round between them is that ball's own sphere: the spherical triangle of three great
//! arcs, `w` to `pa` (the near round's last section), `w` to `pb` (the far round's first)
//! and `pa` to `pb` in the plane through the centre and the two feet ([`ValleyLune`]).
//!
//! The ball touches neither piece between `pa` and `pb`, and never the line: a ball tangent
//! to both sides of a fold that turns by `theta` toward it stands `r (sec(theta / 2) - 1)`
//! off the fold's line (two planes; curved pieces differ by their curvature), its two
//! contacts `2 r tan(theta / 2)` apart. That is the geometry, not a station's error: no ball
//! of the round can reach the line, and the material between the arc `pa`-`pb` and the
//! pieces is a sliver as thick as that ([`ValleyLune::off`]). On hell.sc's Fillet5 (D59's
//! chamfer, a 0.363 deg fold at the contact, radius 6.1) the feet stand 0.034153 apart and
//! the fold's line 2.69e-5 off the ball: 2.7 times the default resolution.

use scx_num::vector3d::{Point3, Vec3};

use super::{KnotLine, RailJoint};

/// The ball's sphere between two pieces' rounds at a valley's change-over (the module docs):
/// the spherical triangle `other`, `feet[0]`, `feet[1]` on the sphere about `centre`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ValleyLune {
    /// The ball's centre.
    pub centre: Point3,
    /// The ball's radius.
    pub radius: f64,
    /// The foot on the support that does not fold: the triangle's apex, where the two
    /// pieces' rounds' sections meet.
    pub other: Point3,
    /// The feet on the folded support: the near piece's, then the far piece's.
    pub feet: [Point3; 2],
    /// The folded support's knot line the pieces meet on (row PF5338 s4d: where it crosses
    /// the plane of the arc between the feet, the sliver's corner).
    pub line: KnotLine,
}

impl ValleyLune {
    /// The lune of `joint` where it is a valley's change-over: its near and far stations one
    /// ball, their centres within `reach` of each other and each `radius` from its feet
    /// within `reach`, their feet on the other support within `reach`, and their feet on
    /// the folded support (`joint.net`'s line's) apart by more than `reach`. `None` for any
    /// other joint: a ridge's, whose two balls stand apart, or one across a line the round
    /// crosses smoothly.
    #[must_use]
    pub fn of(joint: &RailJoint, reach: f64) -> Option<Self> {
        let (a, b) = (joint.near_knot.near(), joint.far_knot.near());
        let s = joint.net.line.support;
        let o = s ^ 1;
        let (pa, pb) = (*a.feet.get(s)?, *b.feet.get(s)?);
        let (wa, wb) = (*a.feet.get(o)?, *b.feet.get(o)?);
        let radius = a.offsets[0];
        let one = |p: Point3| (p.distance(a.centre) - radius).abs() <= reach;
        (a.centre.distance(b.centre) <= reach
            && a.offsets == b.offsets
            && a.offsets[0] == a.offsets[1]
            && radius > 0.0
            && wa.distance(wb) <= reach
            && pa.distance(pb) > reach
            && [pa, pb, wa].into_iter().all(one))
        .then_some(Self {
            centre: a.centre,
            radius,
            other: wa,
            feet: [pa, pb],
            line: joint.net.line,
        })
    }

    /// How far `q` stands outside the ball: its distance from the centre less the radius
    /// (below 0 inside). At a point of the fold's line, how far the ball misses it.
    #[must_use]
    pub fn off(&self, q: Point3) -> f64 {
        q.distance(self.centre) - self.radius
    }

    /// The angle at the apex between the arcs to the two feet: how far the centre curve
    /// turns about the axis from the centre to [`ValleyLune::other`] (the two rounds'
    /// sections' planes hold that axis). `None` where a foot lies on the axis.
    #[must_use]
    pub fn turn(&self) -> Option<f64> {
        let axis = (self.other - self.centre).normalized()?.as_vec();
        let across = |p: Point3| -> Option<Vec3> {
            let d = p - self.centre;
            Some((d - axis * d.dot(axis)).normalized()?.as_vec())
        };
        let (x, y) = (across(self.feet[0])?, across(self.feet[1])?);
        Some(scx_num::fmath::atan2(x.cross(y).length(), x.dot(y)))
    }

    /// The unit normal of the plane through the centre and the two feet, which holds the
    /// great arc from foot to foot (the triangle's side on the folded support), oriented
    /// from the near foot's side toward the far one's about the centre. `None` where the
    /// feet and the centre are in one line.
    #[must_use]
    pub fn side_normal(&self) -> Option<Vec3> {
        let (x, y) = (self.feet[0] - self.centre, self.feet[1] - self.centre);
        Some(x.cross(y).normalized()?.as_vec())
    }
}
