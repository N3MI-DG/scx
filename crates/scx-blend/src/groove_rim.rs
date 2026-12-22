// Written for solidcorex. Apache-2.0.
//! The round where a ball sits in a ring groove, its contact on the groove's wall past the
//! groove's sharp rim (row PF6362, beyond the pin, which refuses it by size): a concave round
//! turned about the axis of a torus wall and a sphere centred on it, the wall ending at flat
//! faces along the axis.
//!
//! Keeping the edges (the default) the ball rolls on the rim where the wall has run out; rolled
//! past ([`crate::EdgeOverflow::RollPast`]) the round keeps its torus, on the wall continued
//! past its rim, and the flat faces cut it. Both are written into the body's faces by
//! [`crate::groove_ring`]. A rim with no flat face along the axis (rounded or chamfered before)
//! is refused, naming the size that stays on the wall.
//!
//! **How far.** Past the size at which the contact reaches a corner of the rim no wall is left
//! at that corner and neither body is derived: refused, naming that size. In closed form: the
//! ball of radius `r` touching the wall at `q` (`n` the unit normal there towards the ball)
//! has its centre at `q + r n`, and touches the sphere (centre `s`, radius `R`) from outside
//! where `|q + r n - s| = R + r`, so `r = (|q - s|^2 - R^2) / (2 (R - (q - s).n))`; the least
//! over the rim's corners.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::{Bend, Plan};

/// The groove's two faces at a turned edge: its wall, a torus about the axis, and the ball in
/// it, a sphere centred on the axis.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Groove {
    /// The wall.
    pub(crate) face: FaceId,
    pub(crate) centre: Point3,
    pub(crate) axis: Vec3,
    /// The tube's circle: its radius, and the tube's radius.
    pub(crate) major: f64,
    pub(crate) minor: f64,
    pub(crate) ball: (Point3, f64),
}

impl Groove {
    /// The groove of `faces` about the line through `centre` along the unit `axis`; `None`
    /// where they are not one.
    pub(crate) fn of(
        body: &Brep,
        faces: [FaceId; 2],
        (centre, axis): (Point3, Vec3),
        tol: f64,
    ) -> Option<Self> {
        let off = |p: Point3| {
            let w = p - centre;
            (w - axis * w.dot(axis)).length()
        };
        let at = |k: usize| {
            faces
                .get(k)
                .and_then(|f| body.face(*f))
                .map(scx_brep::Face::surface)
        };
        let (wall, torus, sphere) = match (at(0)?, at(1)?) {
            (Surface::Torus(t), Surface::Sphere(s)) => (0, t, s),
            (Surface::Sphere(s), Surface::Torus(t)) => (1, t, s),
            _ => return None,
        };
        let tube = torus.frame().origin();
        let ball = sphere.frame().origin();
        if Vec3::from(torus.frame().z()).cross(axis).length() > crate::fill_past_rim::SQUARE
            || off(tube) > tol
            || off(ball) > tol
        {
            return None;
        }
        Some(Self {
            face: *faces.get(wall)?,
            centre: tube,
            axis,
            major: torus.major().mm(),
            minor: torus.minor().mm(),
            ball: (ball, sphere.radius().mm()),
        })
    }

    /// The largest round that touches the wall short of every corner of its rims, and the
    /// corner it reaches; `None` where no corner bounds it. The corners are the wall's
    /// vertices, off the sphere, where its rim passes from one face to another (not where the
    /// wall's own seam ends on the rim).
    pub(crate) fn limit(&self, body: &Brep, tol: f64) -> Option<(f64, Point3)> {
        let (s, big) = self.ball;
        let mut least: Option<(f64, Point3)> = None;
        for u in body.face(self.face)?.uses() {
            let e = body.edge(u.record().edge)?;
            for v in [e.start(), e.end()] {
                let q = v.point();
                if ((q - s).length() - big).abs() <= tol || !self.corner(v) {
                    continue;
                }
                // towards the tube's circle: the groove is the void inside the tube
                let w = q - self.centre;
                let out = w - self.axis * w.dot(self.axis);
                let Some(x) = crate::crease::unit(out) else {
                    continue;
                };
                let n = (self.centre + x * self.major - q) * (1.0 / self.minor);
                let d = q - s;
                let below = 2.0 * (big - d.dot(n));
                let r = (d.dot(d) - big * big) / below;
                if below > 0.0 && r > 0.0 && least.is_none_or(|(l, _)| r < l) {
                    least = Some((r, q));
                }
            }
        }
        least
    }

    /// Whether two or more faces other than the wall meet at `v`.
    fn corner(&self, v: scx_brep::Vertex<'_>) -> bool {
        let mut others: Vec<FaceId> = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .filter(|f| *f != self.face)
            .collect();
        others.sort_unstable();
        others.dedup();
        others.len() > 1
    }
}

/// Whether every chain of `plan` is a concave one on a groove's wall and the ball in it: the
/// plan whose rim [`crate::EdgeOverflow`] decides.
pub(crate) fn takes(body: &Brep, plan: &Plan, tol: f64) -> bool {
    !plan.chains().is_empty()
        && plan.chains().iter().all(|c| {
            c.bend() == Bend::Concave
                && c.chain()
                    .links()
                    .iter()
                    .all(|l| on_edge(body, l.edge(), tol).is_some())
        })
}

/// The groove at edge `e`, a circular arc.
pub(crate) fn on_edge(body: &Brep, e: EdgeId, tol: f64) -> Option<Groove> {
    let edge = body.edge(e)?;
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let [a, b] = faces.as_slice() else {
        return None;
    };
    let scx_brep::EdgeShape::Curve {
        curve: scx_curve::Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let about = (c.frame().origin(), Vec3::from(c.frame().z()));
    Groove::of(body, [*a, *b], about, tol)
}
