// Written for solidcorex. Apache-2.0.
//! A thread's end round kept on a cap that stays (row `PF3907` slice 3, `PF4279`; the pin's
//! `screw_reach::round_end`, #31238).
//!
//! A screw thread whose flanks run out on a cylindrical land can end in a circular round
//! between that land and a plane cap square to the thread's axis: a torus about the axis (the
//! pin's `circle_round_torus`; a stored blend is read here on its net, as an imported one is,
//! a net of revolution whose meridian is a circle). When the flanks, the land and the round are
//! offset by `d` and the cap is not asked, the pin keeps the round on the cap
//! (`offset_on_cap`): the round's offset is the torus whose tube is `r' = r + s d` about the
//! same centre circle, tangent to the moved land but standing `r' - r` off the cap; moved along
//! the axis until its contact circle lies on the cap again, it is tangent to both. It is the
//! round of radius `r'` between the moved land and the cap that stays: the offset followed by
//! a rigid move, as exact as the offset is.
//!
//! **Which rounds** ([`fixed_caps`]). An asked face whose surface reads as a torus (a NURBS
//! net of revolution with a circular meridian, or a torus); walked across its edges onto the
//! faces on the same torus, exactly one plane face across them holds the round's contact
//! circle, within the zone (the pin's `cap_fit`, `|n . (c + s r a - o)| + |n x a| R`, and
//! `terminal_round`). The pin takes this route only for a thread: a round asked with a screw
//! sweep's flank (`offset_faces_editing`'s `picked_round && picked_screw`) whose axis is not
//! square to the round's. Every piece of the round is asked at one distance, and the cap is
//! not asked: a cap asked too moves with the round, which the plain offset already makes.
//!
//! **The edges** ([`OnCap::rails`]). The cap's edge with the round keeps its curve: the moved
//! torus touches the cap on the circle of its major radius, where the old one did. The edge
//! with the land is the circle where the moved tube touches the moved land. Both are given to
//! the replacement: two surfaces tangent along an edge have no transverse section to meet
//! there. The round's other edges (with the flanks, and its seam) are made as any other.
//!
//! **Cost.** For each asked NURBS or torus face, one revolution reading of its net (one pass)
//! and its meridian's circle proof; for a torus, its neighbours' kinds and, once for the
//! asks, a screw reading of each asked net until one reads ([`scx_surface::as_screw`]). After
//! the offset, each kept round's offset (its net and the exact offset it stands in for) is
//! moved rigidly once.
//!
//! **Against the pin.** The pin reads the round's torus off its stored blend definition; the
//! record keeps a stored blend on its net here, so the torus is read off the net, proved a
//! revolution of a circle within the zone. The pin offsets the round and reads the new tube
//! back; here the new tube is the source's at `r + s d`, the same circle of centres, which is
//! what the offset is. The pin falls back to its other routes when the round is not kept on
//! its cap; here a round read as kept and not keepable is refused ([`crate::NetWhy`]).
//! The pin's `RoundedSeam` (its charts' seam turned or split pieces joined before the offset)
//! and `thread_extent` (its certified reach of the flanks past the round) have no part here:
//! the seam is the moved net's own, and the flanks' reach is the join's margins.
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Definition, Motion, Surface};

/// A torus read off a surface: the point of its axis at its tube's centre circle, the unit
/// axis, the major and the minor radius.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Tube {
    pub(crate) centre: Point3,
    pub(crate) axis: Vec3,
    pub(crate) major: f64,
    pub(crate) minor: f64,
}

/// `s` read as a torus (the pin's `circle_round_torus`): a torus, or a NURBS net of revolution
/// ([`scx_surface::net_revolution`]) whose meridian is proved a circle within `tol`
/// ([`Curve::as_arc`]) in a plane through the axis. `None` for any other surface.
pub(crate) fn tube(s: &Surface, tol: f64) -> Option<Tube> {
    match s {
        Surface::Torus(t) => {
            let f = t.frame();
            Some(Tube {
                centre: f.origin(),
                axis: f.z().as_vec(),
                major: t.major().mm(),
                minor: t.minor().mm(),
            })
        }
        Surface::Nurbs(n) => {
            let r = scx_surface::net_revolution(n)?;
            let meridian = Curve::Nurbs(r.meridian.clone().into());
            let (circle, _) = meridian.as_arc(r.meridian.domain(), tol)?;
            let axis = r.axis.normalized()?.as_vec();
            let c = circle.frame().origin();
            let height = (c - r.centre).dot(axis);
            let centre = r.centre + axis * height;
            let major = (c - centre).length();
            // the meridian's plane holds the axis
            (circle.frame().z().as_vec().dot(axis).abs() * circle.radius().mm() <= tol).then_some(
                Tube {
                    centre,
                    axis,
                    major,
                    minor: circle.radius().mm(),
                },
            )
        }
        _ => None,
    }
}

impl Tube {
    /// Whether `other` is this torus (the pin's equal centre, radii and axis up to its sense),
    /// within `tol`.
    fn same(&self, other: &Self, tol: f64) -> bool {
        (self.centre - other.centre).length() <= tol
            && (self.major - other.major).abs() <= tol
            && (self.minor - other.minor).abs() <= tol
            && self.axis.cross(other.axis).length() * self.major <= tol
    }

    /// Whether the plane through `origin` with unit normal `n` holds the circle of the major
    /// radius at `height` along the axis from the centre (the pin's `cap_fit`).
    fn fits(&self, (origin, n): (Point3, Vec3), height: f64, tol: f64) -> bool {
        let from = self.centre + self.axis * height - origin;
        n.dot(from).abs() + n.cross(self.axis).length() * self.major < tol
    }

    /// Whether `s` is a land of this tube: a cylinder about its axis whose radius is the major
    /// radius plus or less the minor (the pin's `inner_rail`), and which way.
    fn land(&self, s: &Surface, tol: f64) -> Option<f64> {
        let Surface::Cylinder(c) = s else {
            return None;
        };
        let f = c.frame();
        let z = f.z().as_vec();
        let off = f.origin() - self.centre;
        let off_axis = off - self.axis * off.dot(self.axis);
        if z.cross(self.axis).length() * self.major > tol || off_axis.length() > tol {
            return None;
        }
        let gap = c.radius().mm() - self.major;
        ((gap.abs() - self.minor).abs() <= tol).then_some(gap.signum())
    }
}

/// The plane a face's surface is, as a point and its unit normal.
fn plane_of(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// An asked round kept on its cap: the cap, which side of the tube's centre it lies on along
/// the axis, and the round's lands.
#[derive(Debug, Clone)]
pub(crate) struct FixedCap {
    cap: FaceId,
    side: f64,
    tube: Tube,
    /// Each land across an edge of the round, and which way it lies from the centre circle.
    lands: BTreeMap<FaceId, f64>,
}

/// The axis of a screw sweep among the asked faces (a procedural sweep, or a net read as
/// one), or `None` where none is asked.
fn asked_screw(body: &Brep, asked: &BTreeMap<FaceId, f64>) -> Option<Vec3> {
    asked.keys().find_map(|&f| {
        let s = body.face(f)?.surface();
        if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
            return None;
        }
        let (Surface::Procedural(p), _) = scx_surface::as_screw(s)? else {
            return None;
        };
        match p.definition() {
            Definition::Sweep(sweep) => match sweep.motion() {
                Motion::Screw(screw) => Some(screw.axis().as_vec()),
                _ => None,
            },
            _ => None,
        }
    })
}

/// The round through `start` on its torus, walked across its edges, and the one plane face
/// across them that holds its contact circle (the pin's `terminal_round`): the round's faces,
/// the cap, the side and the lands; `None` where there is no such plane or more than one.
pub(crate) fn terminal_round(
    body: &Brep,
    start: FaceId,
    t: Tube,
    tol: f64,
) -> Option<(Vec<FaceId>, FixedCap)> {
    let mut pending = vec![start];
    let mut seen = BTreeSet::from([start]);
    let mut members = Vec::new();
    let mut caps = BTreeSet::new();
    let mut lands = BTreeMap::new();
    while let Some(f) = pending.pop() {
        members.push(f);
        for u in body.face(f)?.uses() {
            for n in u.edge().fins().map(|n| n.face) {
                if !seen.insert(n) {
                    continue;
                }
                let next = body.face(n)?.surface();
                if let Some(way) = t.land(next, tol) {
                    lands.insert(n, way);
                } else if let Some(plane) = plane_of(next) {
                    // the side the plane lies on, along the axis (the pin's `side`)
                    let side = (plane.0 - t.centre).dot(t.axis).signum();
                    if t.fits(plane, side * t.minor, tol) {
                        caps.insert((n, side.to_bits()));
                    }
                } else if tube(next, tol).is_some_and(|o| t.same(&o, tol)) {
                    pending.push(n);
                }
            }
        }
    }
    match (caps.len(), caps.first()) {
        (1, Some(&(cap, side))) if !lands.is_empty() => Some((
            members,
            FixedCap {
                cap,
                side: f64::from_bits(side),
                tube: t,
                lands,
            },
        )),
        _ => None,
    }
}

/// The asked rounds kept on their caps (module docs, "Which rounds"), by face. Empty where no
/// asked face reads as a torus, so nothing more is read.
pub(crate) fn fixed_caps(body: &Brep, asked: &BTreeMap<FaceId, f64>) -> BTreeMap<FaceId, FixedCap> {
    let tol = body.resolution().zone().mm();
    let mut out = BTreeMap::new();
    let mut screw: Option<Option<Vec3>> = None;
    for (&f, &d) in asked {
        if d == 0.0 || out.contains_key(&f) {
            continue;
        }
        let Some(t) = body
            .face(f)
            .filter(|face| matches!(face.surface(), Surface::Nurbs(_) | Surface::Torus(_)))
            .and_then(|face| tube(face.surface(), tol))
        else {
            continue;
        };
        let Some((members, cap)) = terminal_round(body, f, t, tol) else {
            continue;
        };
        let asked_alike = |g: &FaceId| asked.get(g) == Some(&d);
        if asked.contains_key(&cap.cap)
            || !members.iter().all(asked_alike)
            || !cap.lands.keys().all(asked_alike)
        {
            continue;
        }
        let axis = *screw.get_or_insert_with(|| asked_screw(body, asked));
        if !axis.is_some_and(|a| a.dot(t.axis) != 0.0) {
            continue;
        }
        for g in members {
            out.insert(g, cap.clone());
        }
    }
    out
}

/// The rigid move along the round's axis that keeps the round `face`, offset by `along` its
/// natural normal, on its cap (the pin's `shift`), and its edges with the cap and its lands
/// (module docs, "The edges"). The offset's tube is the source's about the same centre circle,
/// its minor radius `r + s along` with `s` the sign of the source's normal against the tube's
/// radius at the face's middle. `None` where the tube collapses or reaches its axis, or the
/// moved tube does not fit the cap.
pub(crate) fn on_cap(
    body: &Brep,
    face: FaceId,
    fixed: &FixedCap,
    along: f64,
) -> Option<(Affine, BTreeMap<EdgeId, Curve>)> {
    let tol = body.resolution().zone().mm();
    let t = fixed.tube;
    let axis = t.axis;
    let source = body.face(face)?;
    let uv = source.uv_box()?.mid();
    let s = source.surface();
    let (p, n) = (s.point(uv), s.normal(uv, [Approach::Above; 2])?.as_vec());
    let q = p - t.centre;
    let radial = (q - axis * q.dot(axis)).normalized()?.as_vec();
    let out = n.dot(p - (t.centre + radial * t.major));
    let minor = t.minor + out.signum() * along;
    if out == 0.0 || minor <= 0.0 || minor >= t.major {
        return None;
    }
    let cap = plane_of(body.face(fixed.cap)?.surface())?;
    let (origin, normal) = cap;
    let contact = t.centre + axis * (fixed.side * minor);
    let shift = normal.dot(origin - contact) / normal.dot(axis);
    if !shift.is_finite() {
        return None;
    }
    let placed = Tube {
        centre: t.centre + axis * shift,
        minor,
        ..t
    };
    if !placed.fits(cap, fixed.side * minor, tol) {
        return None;
    }
    let mut rails = BTreeMap::new();
    for u in body.face(face)?.uses() {
        let edge = u.edge();
        let Some(other) = edge.fins().map(|n| n.face).find(|&g| g != face) else {
            continue;
        };
        if other == fixed.cap {
            if let EdgeShape::Curve { curve, .. } = edge.shape() {
                rails.insert(edge.id(), curve.clone());
            }
        } else if let Some(&way) = fixed.lands.get(&other) {
            let radius = placed.major + way * placed.minor;
            let frame = Frame::new(placed.centre, axis, perpendicular(axis))?;
            let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
            rails.insert(edge.id(), Curve::Circle(circle));
        }
    }
    Some((Affine::translation(axis * shift), rails))
}

/// A direction square to the unit `a`.
fn perpendicular(a: Vec3) -> Vec3 {
    let e = if a.x.abs() <= a.y.abs() && a.x.abs() <= a.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if a.y.abs() <= a.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    a.cross(e)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_surface::Cylinder;

    fn ring() -> Tube {
        Tube {
            centre: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            major: 5.0,
            minor: 2.0,
        }
    }

    fn cylinder(radius: f64) -> Surface {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(radius), Sense::Forward).unwrap())
    }

    /// The pin's `rounded_thread_uses_the_cylinder_on_the_occupied_side` (`inner_rail`): a
    /// land is the cylinder at the major radius plus or less the minor, within the tolerance.
    #[test]
    fn rounded_thread_uses_the_cylinder_on_the_occupied_side() {
        let tol = 1e-8;
        let t = ring();
        assert_eq!(t.land(&cylinder(7.0), tol), Some(1.0));
        assert_eq!(t.land(&cylinder(3.0), tol), Some(-1.0));
        assert_eq!(t.land(&cylinder(5.0), tol), None);
        assert_eq!(t.land(&cylinder(7.0 + 2.0 * tol), tol), None);
    }

    /// The pin's `cap_fit`: a plane square to the axis at the tube's top holds the contact
    /// circle; one off it by more than the tolerance, or tilted, does not.
    #[test]
    fn a_cap_holds_the_contact_circle_only_square_and_at_the_tube() {
        let tol = 1e-8;
        let t = ring();
        let z = Vec3::new(0.0, 0.0, 1.0);
        assert!(t.fits((Point3::new(3.0, -1.0, 2.0), z), 2.0, tol));
        assert!(!t.fits((Point3::new(0.0, 0.0, 2.0 + 2.0 * tol), z), 2.0, tol));
        let tilted = Vec3::new(1e-6, 0.0, 1.0).normalized().unwrap().as_vec();
        assert!(!t.fits((Point3::new(0.0, 0.0, 2.0), tilted), 2.0, tol));
    }
}
