// Written for solidcorex. Apache-2.0.
//! The sampled arm of the decision site [`DecisionSite::BandSectionSolve`] (row `PF3746`):
//! the band check's sections read as the pin reads them. The blend is built once for the
//! edge (the trace's first station at its middle, or at the station nearest it that has one,
//! read as the Prove arm reads its stations: [`blend_of`]), and each station's section is the
//! pin's `f64` section solve on it, `ball_section_at` (the edge's point dropped on each
//! support, Newton from there, the last section's contacts where a drop finds none:
//! [`section_at`]). Where the section found takes all of the part between its rails, it is
//! solved again from the section before alone and the one nearer the edge's point judged (the
//! pin's `keeps_material_nearest`, T-4812). Each function takes the arm's licence, so none can
//! be called from the Prove arm.
//!
//!
//! It also holds the sampled arm of the decision site [`DecisionSite::PointClass`] (row
//! `PF3769`): the band check with each section's middle classified as the pin classifies it,
//! by its ray fire ([`scx_bodyq::classify_point_sampled`]). The judgement holds each arm's
//! licence ([`Judge`]'s `licence` and `solve`), so a Prove arm cannot reach either sampled
//! reading.
//!
//! [`DecisionSite::BandSectionSolve`]: scx_num::cert::DecisionSite::BandSectionSolve
//! [`DecisionSite::PointClass`]: scx_num::cert::DecisionSite::PointClass
//! [`Judge`]: super::Judge

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_num::budget::Budget;
use scx_num::cert::{Licence, Unproved};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::blend::{Blend, FeetNear, Section, Size as DefSize};

use super::{Ball, Judge, Station, foot_past_a_pole, judge, sections_read};
use crate::trace::{SETTLED, section_at};
use crate::{BlendAsk, InsertError, PlanError, Size, TraceError};

/// [`super::cuts_the_part`]'s sampled arm: the judgement with the sections of this module.
///
/// # Errors
///
/// As [`super::cuts_the_part`].
pub(super) fn cuts_the_part(
    licence: &Licence<'_>,
    class: Option<&Licence<'_>>,
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Unproved<Option<InsertError>>, InsertError> {
    judge(body, asks, cx, (class, Some(licence))).map(|cut| licence.unproved(cut))
}

/// [`super::cuts_the_part`]'s sampled arm of [`DecisionSite::PointClass`]: the judgement
/// with the middles classified by the pin's ray fire, its sections read at
/// [`DecisionSite::BandSectionSolve`] as either arm of that site reads them.
///
/// [`DecisionSite::PointClass`]: scx_num::cert::DecisionSite::PointClass
/// [`DecisionSite::BandSectionSolve`]: scx_num::cert::DecisionSite::BandSectionSolve
///
/// # Errors
///
/// As [`super::cuts_the_part`].
pub(super) fn classified(
    licence: &Licence<'_>,
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Unproved<Option<InsertError>>, InsertError> {
    sections_read(body, asks, cx, Some(licence)).map(|cut| licence.unproved(cut))
}

/// A blend with the faces of its feet and the feet's parameters at the station it was found
/// at (the edge's middle, or the station nearest it with a section: [`blend_of`]).
pub(super) type Built = (Blend, [scx_brep::FaceId; 2], [Point2; 2]);

/// The blend of the ball of `size` on edge `e` (a link of the chain `chain`), with the faces
/// of its feet and the feet's parameters where it was found: the trace's first station at the
/// edge's middle, or where the trace finds none there, at the station of `stations` nearest
/// the middle that has one, each read without its proof as the Prove arm reads its stations
/// ([`crate::trace::blends_along`], row `PF3811`). The pin's solver holds the blend whatever
/// station a section is found at, so an edge the Prove arm finds a section on is judged
/// whether or not its middle has one. `None` where the trace finds none at any station (no
/// station judged, as the Prove arm judges none: the pin's solver finds no section where the
/// trace finds no blend).
fn blend_of(
    _licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    chain: &[EdgeId],
    e: EdgeId,
    (size, section): (&Size, Section),
    stations: &[Station],
    budget: &mut Budget,
) -> Result<Option<Built>, InsertError> {
    // the middle first, then the stations outward from it (the stations are equal steps
    // of the edge, so the middle lies halfway between the two central ones)
    let half = (stations.len() as f64 - 1.0) / 2.0;
    let mut order: Vec<(f64, f64)> = stations
        .iter()
        .enumerate()
        .filter(|(_, s)| s.plane.is_some())
        .map(|(k, s)| ((k as f64 - half).abs(), s.t))
        .collect();
    // a stable sort: of two stations as near the middle, the earlier first
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    let asked: Vec<Option<f64>> = std::iter::once(None)
        .chain(order.iter().map(|&(_, t)| Some(t)))
        .collect();
    // perf: an edge with no section at its middle traces stations outward until one is found,
    // at most the Prove arm's one trace per station (before row PF3746 slice 2 it traced
    // only the middle and judged nothing)
    let mut first = None;
    let read = crate::trace::blends_along(
        j.body,
        chain,
        e,
        size,
        section,
        j.tolerance,
        &asked,
        budget,
        j.stop,
        &j.rims,
        |c| match c {
            crate::trace::At::Contact(c) => {
                first = Some(c);
                false
            }
            crate::trace::At::None | crate::trace::At::Unsolved => true,
        },
    );
    if !j.read(read)? {
        return Ok(None);
    }
    Ok(first.map(|c| (c.blend, c.section.faces, c.section.near.uv)))
}

/// The pin's section solve at `t` on `blend` ([`section_at`]), `near` the guess where a drop
/// finds no foot.
fn solve(
    _licence: &Licence<'_>,
    j: &Judge<'_, '_, '_>,
    (blend, e): (&Blend, EdgeId),
    t: f64,
    near: [Point2; 2],
    budget: &mut Budget,
) -> Result<Option<FeetNear>, InsertError> {
    section_at(blend, t, near, j.tolerance.mm(), budget, j.stop).map_err(|cause| match cause {
        TraceError::Exhausted(x) => InsertError::Exhausted(x),
        TraceError::Stopped => InsertError::Stopped,
        cause => InsertError::Plan(PlanError::Read { edge: e, cause }),
    })
}

/// The pin's `ball_section_from`: the section at `t` solved from `near` alone.
fn solve_from(
    _licence: &Licence<'_>,
    j: &Judge<'_, '_, '_>,
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
) -> Option<FeetNear> {
    blend
        .feet_from(t, near)
        .ok()
        .filter(|n| n.residual <= SETTLED * j.tolerance.mm())
}

/// Whether material is kept behind the section at station `s` on `blend` (the pin's
/// `keeps_material_nearest`): the section solved with the guess `near` (the section before,
/// or `fallback` where there is none); where it takes all of the part and a section before
/// it was found, the section solved from that alone, and of the two the one whose centre lies
/// nearer the edge's point judged. `None` where no section is found (not judged); `near`
/// becomes the section judged.
#[allow(clippy::too_many_arguments)] // the station, its blend and guesses, the judgement's
fn keeps_nearest(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    (blend, faces, e): (&Blend, [scx_brep::FaceId; 2], EdgeId),
    s: &mut Station,
    near: &mut Option<[Point2; 2]>,
    fallback: [Point2; 2],
    chord: bool,
    budget: &mut Budget,
) -> Result<Option<bool>, InsertError> {
    let Some((at, _)) = s.plane else {
        return Ok(None);
    };
    let previous = *near;
    let Some(first) = solve(
        licence,
        j,
        (blend, e),
        s.t,
        previous.unwrap_or(fallback),
        budget,
    )?
    else {
        return Ok(None);
    };
    let ball = |n: &FeetNear| Ball {
        faces,
        uv: n.uv,
        feet: n.feet,
        centre: n.centre,
    };
    let mut judged = ball(&first);
    *near = Some(first.uv);
    // row PF2688: a foot past a pole of its surface is another root, not judged
    if foot_past_a_pole(j.body, &judged) {
        return Ok(None);
    }
    let mut keeps = j.keeps(s, &judged, chord, budget)?;
    if !keeps
        && let Some(previous) = previous
        && let Some(other) = solve_from(licence, j, blend, s.t, previous)
        && at.distance(other.centre) < at.distance(judged.centre)
        && !foot_past_a_pole(j.body, &ball(&other))
    {
        judged = ball(&other);
        *near = Some(other.uv);
        keeps = j.keeps(s, &judged, chord, budget)?;
    }
    s.reach = at.distance(judged.centre);
    Ok(Some(keeps))
}

/// The sections of `stations` along edge `e` (a link of the chain `chain`) of the ask
/// `(size, section)`, judged ([`Judge::sections`]'s sampled arm). A station whose section the
/// pin's solve does not find on the edge's blend is not judged, and the judgement then owes
/// `BandCutSections`. The blend they were solved on, `None` where the trace finds no ball at
/// any station (none judged, nothing owed, as the Prove arm).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn sections(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    chain: &[EdgeId],
    e: EdgeId,
    ask: (&Size, Section),
    stations: &mut [Station],
    budget: &mut Budget,
) -> Result<Option<Built>, InsertError> {
    // no station judged where the trace finds no ball at any of them: as the Prove arm,
    // which skips a station with no ball there (a ball standing still, one that collapses on
    // a face) and owes nothing for it; a trace that refuses has marked the judgement
    // unjudged already ([`Judge::along`])
    let Some((blend, faces, seed)) = blend_of(licence, j, chain, e, ask, stations, budget)? else {
        return Ok(None);
    };
    let chord = ask.1 == Section::Chord;
    let mut near = None;
    for s in stations {
        if s.plane.is_none() {
            continue;
        }
        let pair = (&blend, faces, e);
        match keeps_nearest(licence, j, pair, s, &mut near, seed, chord, budget)? {
            Some(keeps) => {
                s.keeps = Some(keeps);
                s.near = near;
            }
            None => j.unjudged = true,
        }
    }
    Ok(Some((blend, faces, seed)))
}

/// Whether the section of the size times `f` at `station` of edge `e` is found and keeps
/// material ([`Judge::keeps_at`]'s sampled arm): on the edge's blend `built` remade at that
/// size (the pin's `set_ball_radius` on its solver), the guess the station's section as
/// last judged (the pin's `nears`), which becomes this one. Not kept where the blend takes no
/// such size.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn keeps_at(
    licence: &Licence<'_>,
    j: &mut Judge<'_, '_, '_>,
    (blend, faces, seed): &Built,
    e: EdgeId,
    f: f64,
    station: &mut Station,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    let section = blend.section();
    let times = |l: Length| Length::from_mm(l.mm() * f);
    let trial = match blend.size() {
        DefSize::Constant(l) => DefSize::Constant(times(l)),
        DefSize::ChordWidth(l) => DefSize::ChordWidth(times(l)),
        DefSize::Offsets(o) => DefSize::Offsets(o.map(times)),
        DefSize::Setbacks(o) => DefSize::Setbacks(o.map(times)),
        _ => return Ok(false),
    };
    let supports = blend.supports().clone();
    let Ok(blend) = Blend::new(supports, blend.spine().clone(), trial, section) else {
        return Ok(false);
    };
    let (faces, seed) = (*faces, *seed);
    let chord = section == Section::Chord;
    let mut near = station.near;
    let reach = station.reach;
    let pair = (&blend, faces, e);
    let keeps = keeps_nearest(licence, j, pair, station, &mut near, seed, chord, budget)?;
    // the station's own section's reach stays the one judged at the blend's size
    station.reach = reach;
    station.near = near;
    Ok(keeps == Some(true))
}
