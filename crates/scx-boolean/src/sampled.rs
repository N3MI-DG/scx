// Written for solidcorex. Apache-2.0.
//! The sampled arms of stage 2's decision sites (row PF3627, research 105): the pin's seeds
//! and Newton for a vertex's foot on a NURBS face ([`DecisionSite::SurfaceFoot`]) and for the
//! middle foot of an edge's coincidence check against one
//! ([`DecisionSite::CoincidenceCheck`]), and (row PF3756) for where that edge meets the face
//! ([`DecisionSite::CurveSurfaceSeeds`]). Each takes the arm's licence, so none can be called
//! from a Prove arm. A refusal is the Prove arm's own ([`Refusal`]): the budget, the stop, a
//! surface's defect.
//!
//! [`DecisionSite::SurfaceFoot`]: scx_num::cert::DecisionSite::SurfaceFoot
//! [`DecisionSite::CoincidenceCheck`]: scx_num::cert::DecisionSite::CoincidenceCheck
//! [`DecisionSite::CurveSurfaceSeeds`]: scx_num::cert::DecisionSite::CurveSurfaceSeeds

use scx_brep::Face;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Licence, Mark, Proofs, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::{
    CurveSurfaceHit, Surface, SurfaceError, intersect_curve_ranged_sampled,
    intersect_curve_ranged_seeded,
};

use crate::classify::Reading;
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

/// A curve-surface search's meetings and whether they are the stretches of a curve read as
/// lying on the surface ([`scx_surface::intersect_curve_ranged`]'s flag).
type Found = (Vec<CurveSurfaceHit>, bool);

/// [`coincidence`] whose search, too, is in the sampled arm of `CurveSurfaceSeeds` (row
/// PF3756; `seeds` is that arm's licence, `licence` the coincidence check's): a curve the check
/// does not read as lying on a NURBS surface is met by the pin's seeds and Newton
/// ([`intersect_curve_ranged_seeded`]), not by the certified search. The value owes both
/// decisions, so it leaves only through both forks.
#[allow(clippy::too_many_arguments)]
pub(crate) fn seeded(
    licence: &Licence<'_>,
    seeds: &Licence<'_>,
    (c, ce, s, se): (&Curve, &Extent1d, &Surface, &Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    on_surface: impl FnOnce(SurfaceError) -> BooleanError,
) -> Result<Unproved<Unproved<Found>>, Refusal> {
    intersect_curve_ranged_seeded(licence, seeds, c, ce, s, se, res, budget, stop)
        .map(|found| found.map(|v| licence.unproved(v)))
        .map_err(|e| Refusal::of(on_surface(e)))
}

/// The sampled arm of the coincidence check on a NURBS surface (`licence` its licence), with
/// the search after it forked as the decision site `DecisionSite::CurveSurfaceSeeds` (row
/// PF3756) inside it, since that search reads the check's answer: [`coincidence`] under its
/// prove arm, [`seeded`] under its sampled arm. The seeds' mark, where that arm ran, rides out
/// with the value, for the caller to keep beside the check's. (The inner arm names its function
/// by the `sampled` path for the site lint's L7.)
#[allow(clippy::too_many_arguments, unused_qualifications)]
pub(crate) fn checked_then_seeded(
    proofs: Proofs,
    licence: &Licence<'_>,
    run: &mut (&mut Budget, &Stop),
    at: (&Curve, &Extent1d, &Surface, &Extent2d),
    res: Resolution,
    on_surface: impl Fn(SurfaceError) -> BooleanError + Copy,
) -> Result<Unproved<(Found, Option<Mark>)>, Refusal> {
    let mut seeds = None;
    let found = proofs
        .fork_decision(
            DecisionSite::CurveSurfaceSeeds,
            run,
            at,
            |run, at| coincidence(licence, at, res, run.0, run.1, on_surface),
            |run, li, at| crate::sampled::seeded(licence, li, at, res, run.0, run.1, on_surface),
        )?
        .settle_with(|mark| seeds = Some(mark));
    Ok(found.map(|v| (v, seeds)))
}

/// The sampled arm of stage 6's classification (row PF3304, `licence` its licence): every
/// piece's point read by the pin's ray fire ([`Reading::sampled`]), as the pin's Boolean
/// reads its rays' crossings with "Certify geometry" off (#25788).
pub(crate) fn classified(
    licence: &Licence<'_>,
    ops: crate::geom::Operands<'_>,
    ff: &crate::faceface::FaceFace,
    m: &crate::imprint::Imprint,
    run: &mut (&mut Budget, &Stop),
) -> Result<Unproved<crate::classify::Classes>, Refusal> {
    crate::classify::classify(ops, ff, m, Reading::sampled(licence), run.0, run.1)
        .map(|c| licence.unproved(c))
        .map_err(Refusal::of)
}
