// Written for solidcorex. Apache-2.0.
//! Two reads of a set of faces that SolidCraft's drawing dimensions take on the exact body
//! (the pin's ops `measure::Body::face_boundary_ends` and
//! `measure::Body::cylinder_generator_meets_faces`, #33269):
//!
//! | pin | scx |
//! |---|---|
//! | `face_boundary_ends`: every edge of the faces' loops, each by the kernel's `Curve::directional_ends`, the least and farthest kept by `distance_along` | [`face_boundary_ends`]: the same edges in id order, each by [`Curve::ends_along`](scx_curve::Curve::ends_along) |
//! | `Curve::directional_ends`: the ends, a B-spline's knots, Bernstein isolation of the projected derivative's roots (Hermite and B-spline, the projection's rounding carried), perpendicular points of an analytic curve | [`Curve::ends_along`](scx_curve::Curve::ends_along): the ends, closed-form stationary angles of a circle or ellipse, a certified search on the projected derivative for the rest |
//! | an edge with no curve: `Unsupported` | a collapsed edge is its vertex's point |
//! | `cylinder_generator_meets_faces`: `line_covering_box` over `loose_bounds`, `outline_cuts_in_plane` with free rims allowed, `dedup`, `point_on_face` at each middle, then at each cut | [`cylinder_generator_meets_faces`]: the same, over `Brep::bounding_box`, by [`crate::outline_cuts`]'s plane cuts with [`FreeRims::Bound`] and [`crate::point_on_face`] |

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_curve::Line;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::outline_cuts::{FreeRims, cuts_in_plane};
use crate::reach::{finite_point, unit3};
use crate::reads::point_on_face;

/// The points of the trim curves of `faces` that reach least and farthest along `axis`,
/// `[least, farthest]` (see the module). For a planar face and a direction in its plane both
/// extremes of the face lie on its boundary, so they are the face's own. `None` where the
/// faces have no edge (a whole sphere).
///
/// Each edge is read once, however many of the faces use it; an edge collapsed to a point
/// gives its vertex. Ties keep the first edge in id order that reached the value.
///
/// # Errors
///
/// Refused for a face the body does not have ([`BodyqRefusal::NoEntity`]) and for an axis
/// that is not finite or has no length; Unsupported ([`BodyqUnsupported::Nurbs`]) for an
/// edge whose extremes the search cannot prove within its cell cap; Exhausted (one unit of
/// work per edge) or Cancelled.
pub fn face_boundary_ends(
    body: &Brep,
    faces: &[FaceId],
    axis: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point3; 2]>, BodyqError> {
    let axis = unit3(axis)?;
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let face = body
            .face(f)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(f),
            }))?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let mut span: Option<[Point3; 2]> = None;
    for e in edges {
        stop.check().map_err(|_| BodyqError::Cancelled)?;
        budget.charge(1).map_err(BodyqError::of_budget)?;
        let Some(edge) = body.edge(e) else { continue };
        let [lo, hi] = match edge.shape() {
            EdgeShape::Curve { curve, interval } => ends_of(curve, interval, axis).ok_or(
                BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                    at: Entity::Edge(e),
                }),
            )?,
            EdgeShape::Collapsed => {
                let p = edge.start().point();
                [p, p]
            }
        };
        let [low, high] = span.get_or_insert([lo, hi]);
        if axis.dot(lo - *low) < 0.0 {
            *low = lo;
        }
        if axis.dot(hi - *high) > 0.0 {
            *high = hi;
        }
    }
    Ok(span)
}

/// [`Curve::ends_along`] over the edge's interval.
fn ends_of(curve: &Curve, interval: &Extent1d, axis: Vec3) -> Option<[Point3; 2]> {
    curve.ends_along(interval.min(), interval.max(), axis)
}

/// Whether the generator of the common cylinder of `faces` through `through` along `axis`
/// reaches their trimmed area, each point read with `tolerance` (see the module).
///
/// The plane through the generator square to `plane_normal` holds the cylinder's axis too,
/// so it meets the cylinder in two parallel generators, and any stretch of the faces' rim in
/// it lies on one of them. The generator is drawn as a chord spanning the body's box seen
/// along `axis`, the rim cuts on it are found first ([`crate::outline_cuts`]'s plane cuts, a
/// sheet's free edge cut where it lies, the edge itself bounding the sheet), and only then is
/// each piece between two cuts asked whether its middle is on a face; last, each cut itself,
/// as a generator can just touch a trim where the face's angle is extreme. So short or
/// disconnected stretches are found without sampling the generator.
///
/// `false` for a body with nothing to box.
///
/// # Errors
///
/// Refused for a face the body does not have, a point or direction that is not finite, an
/// axis or normal with no length, and a tolerance that is not positive; and every refusal of
/// the cuts ([`crate::outline_cuts`]: not manifold, no cut on the face across) and of
/// [`point_on_face`]; Exhausted or Cancelled.
pub fn cylinder_generator_meets_faces(
    body: &Brep,
    faces: &[FaceId],
    through: Point3,
    axis: Vec3,
    plane_normal: Vec3,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    finite_point(through)?;
    let axis = unit3(axis)?;
    if !(tolerance.mm() > 0.0 && tolerance.mm().is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let Some(bx) = body.bounding_box() else {
        return Ok(false);
    };
    let [start, middle, end] = line_covering_box(through, axis, bx.min(), bx.max())
        .ok_or(BodyqError::Refused(BodyqRefusal::NotFinite))?;
    let chord = Curve::Line(
        Line::through(start, end).map_err(|_| BodyqError::Refused(BodyqRefusal::NotFinite))?,
    );
    let interval = Extent1d::new(0.0, 1.0).ok_or(BodyqError::Refused(BodyqRefusal::NotFinite))?;
    let mut cuts = cuts_in_plane(
        body,
        faces,
        &chord,
        &interval,
        middle,
        plane_normal,
        FreeRims::Bound,
        budget,
        stop,
    )?;
    cuts.dedup();
    let mut on_faces = |t: f64| -> Result<bool, BodyqError> {
        let p = chord.point(t);
        for &f in faces {
            if point_on_face(body, f, p, tolerance, budget, stop)?.is_some() {
                return Ok(true);
            }
        }
        Ok(false)
    };
    for pair in cuts.windows(2) {
        if let [a, b] = *pair
            && on_faces(0.5 * (a + b))?
        {
            return Ok(true);
        }
    }
    // A generator can just touch a trim where its angle is an extremum of the face.
    for &t in &cuts {
        if on_faces(t)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A chord of the line through `on` along the unit `axis` that spans the projection of the
/// box `[low, high]` onto that line, with its middle nearest the box's centre:
/// `[start, middle, end]` (the pin's `cad_geom::affine::line_covering_box`). Each end lies
/// the box's diagonal from the middle. `None` for a box of no size or an overflow.
fn line_covering_box(on: Point3, axis: Vec3, low: Point3, high: Point3) -> Option<[Point3; 3]> {
    let size = high - low;
    let reach = size.length();
    let center = low + size * 0.5;
    let middle = on + axis * axis.dot(center - on);
    let offset = axis * reach;
    let (start, end) = (middle - offset, middle + offset);
    (reach > 0.0 && start.is_finite() && end.is_finite() && start != end)
        .then_some([start, middle, end])
}
