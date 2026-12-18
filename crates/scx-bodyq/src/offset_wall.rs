// Written for solidcorex. Apache-2.0.
//! Walls between two faces of any surface kind (pin row PF4587, #32295): the surface halfway
//! through a wall of concentric spheres, coaxial cones of one half-angle (cylinders among
//! them) or tori of one ring ([`mid_revolution`]), and that surface read off a body's face
//! ([`wall_mid_revolution`]). Planes and coaxial cylinders read as pairs are
//! [`crate::face_pair`]'s.
//!
//! **The mid-surface of such a wall.** One face is the other's offset by the wall's
//! thickness `t`, so the points as far from one face as from the other are the first face's
//! offset by `t / 2` into the material: a surface of the same family about the same axis or
//! centre. It is made by turning its profile, a curve in a half-plane of the axis, once about
//! the axis ([`Revolution`]); the profile is found from one point `mid` halfway across the
//! wall, closed form, no search.
//!
//! | pin (`surface::offset_wall`, `query::offset_wall`) | here |
//! |---|---|
//! | `Profile` (a 3D line or arc), `Revolution { origin, axis, profile }` | [`Revolution`]: the frame the revolve reads (`x` the profile's half-plane, `y` the axis) and the profile as a planar [`Segment`] in it, so the revolve takes it as it is |
//! | `mid_revolution(&Implicit, mid, along)`: the implicit's sphere, cone (a cylinder as a cone of tangent 0) or torus | [`mid_revolution`] on the [`Surface`]'s analytic kinds, a cylinder its own kind |
//! | `wall_mid_revolution`: the face's outward sense from its face use's normal at the middle of its box | [`wall_mid_revolution`]: the outward sense from the side the material lies on ([`crate::face_pair`]'s reading), refused for a face with material on both sides or neither |
//! | the cone's span from the loose boxes of the face and the span faces (`face_bounding_box`, not tight) | the faces' boxes ([`scx_brep::Face::bounding_box`]), the loose box too |
//! | `surface_closest_point` over the whole surface | the surface's own inversion, closed form on the analytic kinds, over the whole surface |
//!
//! Sampled: none (every step is closed form).

use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, FaceId};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::face_pair::outward_of;
use crate::reach::{finite_point, positive};

/// A surface of revolution: [`Revolution::profile`], a curve in the `x, y` plane of
/// [`Revolution::frame`] on the side `x >= 0`, turned once about the frame's `y` axis (the
/// frame `scx_make::revolve_open` reads).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Revolution {
    /// The frame: its origin on the axis, `y` the axis, `x` toward the profile's half-plane.
    pub frame: Frame,
    /// The curve turned, in the frame's `x, y` coordinates.
    pub profile: Segment,
}

impl Revolution {
    /// The axis's point (the frame's origin) and unit direction (its `y`).
    #[must_use]
    pub fn axis(&self) -> (Point3, Vec3) {
        (self.frame.origin(), self.frame.y().as_vec())
    }
}

/// The frame whose origin is `origin`, `y` the unit `axis` and `x` the unit `out` square to it.
fn turning_frame(origin: Point3, axis: Vec3, out: Vec3) -> Option<Frame> {
    Frame::new(origin, out.cross(axis), out)
}

/// The whole surface halfway through a wall one of whose faces lies on the analytic
/// `surface`, through `mid`, a point halfway across the wall (the pin's
/// `surface::offset_wall::mid_revolution`). The wall is one of concentric spheres, coaxial
/// cones of one half-angle (cylinders among them) or tori of one ring, so its mid-surface is
/// one of the same family:
/// - about a sphere's centre `c`: the sphere of radius `|mid - c|`, the half circle from pole
///   to pole about the world z axis through `c` (any axis through the centre makes it; z, as
///   the pin makes it), in the half-plane toward -y;
/// - about a cone's axis (through `o` along `a`, radius `r(x) = r0 + x tan` at `o + x a`) or a
///   cylinder's (`tan = 0`): the cone of the same half-angle through `mid`, its radius at `o`
///   the distance `rho` of `mid` from the axis less `tan s`, `s = (mid - o) . a`: the apex
///   moves along the axis. Its generator runs over `along` (distances from `o` along `a`),
///   held on the open side of the apex;
/// - about a torus's ring (centre `c`, axis `a`, major radius `R`): the torus of the same ring
///   through `mid`, its minor radius the distance of `mid` from the ring,
///   `sqrt((rho - R)^2 + h^2)`, `h = (mid - c) . a`: its whole tube circle, seam on the outer
///   equator.
///
/// `None` for a plane or a free-form surface, a point `mid` on the axis or the centre (no
/// direction from it), a torus tube that would reach the axis, or a cone whose span is empty
/// on the open side of its apex.
#[must_use]
pub fn mid_revolution(surface: &Surface, mid: Point3, along: [f64; 2]) -> Option<Revolution> {
    match surface {
        Surface::Sphere(s) => {
            let centre = s.frame().origin();
            let radius = (mid - centre).length();
            if !(radius > 0.0 && radius.is_finite()) {
                return None;
            }
            // the pin's arc: normal x, angle 0 along z, so from the top pole through -y
            let frame = turning_frame(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, -1.0, 0.0))?;
            Some(Revolution {
                frame,
                profile: Segment::Arc {
                    centre: Point2::new(0.0, 0.0),
                    start: Point2::new(0.0, radius),
                    end: Point2::new(0.0, -radius),
                    sense: Sense::Reversed,
                },
            })
        }
        Surface::Cone(c) => cone_mid(
            c.frame().origin(),
            c.frame().z().as_vec(),
            c.slope(),
            mid,
            along,
        ),
        Surface::Cylinder(c) => {
            cone_mid(c.frame().origin(), c.frame().z().as_vec(), 0.0, mid, along)
        }
        Surface::Torus(t) => {
            let (centre, axis) = (t.frame().origin(), t.frame().z().as_vec());
            let major = t.major().mm();
            let d = mid - centre;
            let h = d.dot(axis);
            let (rho, out) = (d - axis * h).length_and_unit()?;
            let minor = fmath::hypot(rho - major, h);
            if !(minor > 0.0 && minor < major) {
                return None;
            }
            Some(Revolution {
                frame: turning_frame(centre, axis, out.as_vec())?,
                profile: Segment::Circle {
                    centre: Point2::new(major, 0.0),
                    radius: minor,
                    seam: UnitVec2::X,
                    sense: Sense::Forward,
                },
            })
        }
        // a plane, a free-form or procedural surface: no wall of one family about an axis
        _ => None,
    }
}

/// [`mid_revolution`] about the cone (or cylinder, `tan = 0`) whose radius at `origin + x axis`
/// is `r0 + x tan`.
fn cone_mid(
    origin: Point3,
    axis: Vec3,
    tan: f64,
    mid: Point3,
    along: [f64; 2],
) -> Option<Revolution> {
    let d = mid - origin;
    let s = d.dot(axis);
    let (rho, out) = (d - axis * s).length_and_unit()?;
    let r0 = rho - tan * s;
    let [mut x0, mut x1] = along;
    // the apex, where the radius is 0: the generator stays on the side it opens to
    if tan > 0.0 {
        x0 = x0.max(-r0 / tan);
    } else if tan < 0.0 {
        x1 = x1.min(-r0 / tan);
    }
    if !(x0.is_finite() && x1.is_finite() && x1 > x0) {
        return None;
    }
    let at = |x: f64| Point2::new((r0 + tan * x).max(0.0), x);
    Some(Revolution {
        frame: turning_frame(origin, axis, out.as_vec())?,
        profile: Segment::Line {
            start: at(x0),
            end: at(x1),
        },
    })
}

/// The whole surface halfway through the analytic wall `thickness` thick whose face `face`
/// of `body` holds (near) `inside` ([`mid_revolution`]; the pin's
/// `query::offset_wall::wall_mid_revolution`), and the point halfway across from `inside`:
/// `inside`'s foot on the face's surface taken `thickness / 2` into the material along the
/// outward normal there. A cone's (or cylinder's) generator spans the boxes of `face` and of
/// the faces `span` (its rims) along the axis, and one thickness past them each way, so that
/// every rim crosses it. `None` for a face that is not a sphere, cone, cylinder or torus, a
/// foot where the surface has no normal (a pole or an apex), or a surface [`mid_revolution`]
/// has none for there.
///
/// # Errors
///
/// [`BodyqRefusal::NotFinite`] or [`BodyqRefusal::NotPositive`] for a thickness that is not
/// finite and positive, [`BodyqRefusal::NotFinite`] for an `inside` that is not;
/// [`BodyqRefusal::NoEntity`] for a face the body does not have (`face` or one of `span`);
/// [`BodyqRefusal::NoMaterialSide`] for a face with material on both sides or neither (no
/// wall); [`BodyqDefect::NoFaceBox`] for a face of the span that cannot be boxed; the
/// inversion's exhaustion or cancellation.
pub fn wall_mid_revolution(
    body: &Brep,
    face: FaceId,
    span: &[FaceId],
    inside: Point3,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<(Revolution, Point3)>, BodyqError> {
    let t = positive(thickness)?;
    finite_point(inside)?;
    let (outward, surface) = outward_of(body, face)?;
    let cone_axis = match surface {
        Surface::Cone(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        Surface::Sphere(_) | Surface::Torus(_) => None,
        _ => return Ok(None),
    };
    let mut budget = cx.budget();
    let foot = surface
        .invert(inside, None, None, &mut budget, cx.stop)
        .map_err(|e| BodyqError::of_surface(e, face))?
        .into_foot();
    let Some(n) = surface.normal(foot.at, crate::geom::ABOVE) else {
        return Ok(None);
    };
    let mid = foot.point - n.as_vec() * (0.5 * t * outward);
    let along = match cone_axis {
        Some((origin, axis)) => {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for g in core::iter::once(face).chain(span.iter().copied()) {
                let e = body
                    .face(g)
                    .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                        entity: Entity::Face(g),
                    }))?
                    .bounding_box()
                    .ok_or(BodyqError::Defect(BodyqDefect::NoFaceBox { face: g }))?;
                let (a, b) = (e.min(), e.max());
                for x in [a.x, b.x] {
                    for y in [a.y, b.y] {
                        for z in [a.z, b.z] {
                            let at = (Point3::new(x, y, z) - origin).dot(axis);
                            lo = lo.min(at);
                            hi = hi.max(at);
                        }
                    }
                }
            }
            [lo - t, hi + t]
        }
        None => [0.0, 0.0],
    };
    Ok(mid_revolution(surface, mid, along).map(|r| (r, mid)))
}
