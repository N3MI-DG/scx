// Written for solidcorex. Apache-2.0.
//! The sampled arms of stage 2's decision sites (row PF3627, research 105): the pin's seeds
//! and Newton for a vertex's foot on a NURBS face ([`DecisionSite::SurfaceFoot`]) and for the
//! middle foot of an edge's coincidence check against one
//! ([`DecisionSite::CoincidenceCheck`]). Each takes the arm's licence, so none can be called
//! from a Prove arm. A refusal is the Prove arm's own ([`Refusal`]): the budget, the stop, a
//! surface's defect.
//!
//! [`DecisionSite::SurfaceFoot`]: scx_num::cert::DecisionSite::SurfaceFoot
//! [`DecisionSite::CoincidenceCheck`]: scx_num::cert::DecisionSite::CoincidenceCheck

use scx_brep::Face;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::{CurveSurfaceHit, Surface, SurfaceError, intersect_curve_ranged_sampled};

use crate::contact::Refusal;
use crate::error::{BooleanDefect, BooleanError, NurbsSite};
use crate::geom::{FaceFoot, Side};

/// [`face_foot`](crate::geom::face_foot) in the sampled arm of `SurfaceFoot`: the foot on a
/// NURBS face is the pin's global point solve, seeds and Newton within `tol`
/// ([`Surface::invert_sampled`]), a local nearest only; any other kind's is the closed form
/// or certified search alike.
pub(crate) fn face_foot(
    licence: &Licence<'_>,
    face: Face<'_>,
    side: Side,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<FaceFoot>, Refusal> {
    budget.charge(1).map_err(|e| Refusal::of(e.into()))?;
    let operand = side.operand();
    let uv_box = face.uv_box().ok_or_else(|| {
        Refusal::of(BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: face.id(),
        }))
    })?;
    let inv = face
        .surface()
        .invert_sampled(licence, p, None, Some(&uv_box), tol, budget, stop)
        .map_err(|e| {
            Refusal::of(BooleanError::of_surface(
                e,
                operand,
                face.id(),
                NurbsSite::SurfaceFoot,
            ))
        })?;
    Ok(inv.map(|inv| {
        let foot = inv.into_foot();
        FaceFoot {
            uv: foot.at,
            point: foot.point,
            distance: foot.distance,
            side: face.contains_uv(foot.at),
        }
    }))
}

/// The coincidence check of curve `c` over `ce` against surface `s` over `se` (`at`) in the
/// sampled arm of `CoincidenceCheck`: the certified range search with its middle foot by the
/// pin's seeds and Newton ([`intersect_curve_ranged_sampled`]); a surface's error is read by
/// `on_surface`.
pub(crate) fn coincidence(
    licence: &Licence<'_>,
    (c, ce, s, se): (&Curve, &Extent1d, &Surface, &Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    on_surface: impl FnOnce(SurfaceError) -> BooleanError,
) -> Result<Unproved<(Vec<CurveSurfaceHit>, bool)>, Refusal> {
    intersect_curve_ranged_sampled(licence, c, ce, s, se, res, budget, stop)
        .map_err(|e| Refusal::of(on_surface(e)))
}
