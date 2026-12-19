// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-forms/src/form_cage/pull.rs` (pin a04dce878a, #32523), which has no upstream.
// Changes: places (points, feet, crossings, starts, landings) are `Point3` and directions
// (normals, gradients, lines, ways, moves) `Vec3`; the pin's `InvalidInput { operation: "form
// cage", .. }` is `CageError::Invalid { op: "cage", .. }` with the pin's reasons. The pin's ops
// wrappers (`solidcore_ops::form_cage::pull`) only convert record types and are not ported:
// scx callers call this module.
//! Pull: where a Form point lands when it is pulled onto a target body.
//!
//! The caller measures the target on its exact geometry. For any point it reports a [`Probe`]:
//! the target's nearest point (the foot), the side of the target's material the point lies on,
//! and the target's outward normal there when the point lies on the target. From probes this
//! module works out the signed distance from the material and the direction in which it grows
//! fastest (its gradient), and lands points where that distance is the offset:
//!
//! - A point pulled to its nearest target point first goes the offset off its foot, on the side
//!   it lies on next to the foot ([`first_guess`]), then follows the distance field ([`land`])
//!   until its measured distance is the offset. Off a convex edge it keeps the offset from the
//!   edge (the rounded offset); next to a concave edge or in an inner corner, where the first
//!   place lies nearer another face, it moves on until it is the offset from all of them.
//! - A point pulled along a line starts where the line crosses the target, on the side the
//!   offset lies on ([`line_start`], [`sheet_line_start`]), and walks the line to a place at the
//!   offset. Where the line meets the distance's gradient squarely enough it takes Newton's
//!   step; where it grazes (the distance hardly changes along it) it takes the distance still
//!   missing, then twice, four times and so on as much while the offset stays ahead, so a place
//!   far along a grazing line is reached in a few steps. A step that passes the offset brackets
//!   the place. Where the line runs along the target (at the distance's slope along it the
//!   offset lies farther on than two points of a Form can be apart) the steps do not grow.
//!
//!   A walk measures only where it stops. Between two stops short of the offset it sees neither
//!   a place where the distance comes to the offset and falls back, nor that the line went
//!   through the target (a wall thinner than the step). So the place it finds is the nearest one
//!   wherever the distance keeps growing along the line up to it.
//!
//! - No walk knows the target's faces, only distances. A place it finds can lie behind a part of
//!   the target thinner than a step, or thinner than the offset a point pulled to its nearest
//!   place begins off its foot ([`first_guess`]). So the caller looks for the target's faces
//!   between the place on the target the point is pulled to (its foot, or the line's crossing)
//!   and the place found ([`way_between`], [`crosses_target`]): a place behind one is not the
//!   point's.
//!
//! Every landing is measured. A place at the offset the walk cannot find (a gap narrower than
//! twice the offset, a line that runs along a face at less than the offset for good) is reported
//! as [`Landing::Missed`], with the distance the point came to, never guessed.
//!
//! An open target (a surface body) has no inside: its caller reports every point off it as
//! outside, so a point keeps its own side of the sheet.
//!
//! The walks are the pin's adaptive steps to a measured stop (Newton's, doubling grazing steps,
//! an Illinois bracket), each refined by the measured miss, not a retry: a walk that runs out of
//! steps reports [`Landing::Missed`].
//!
//! | pin (`form_cage::pull`) | here |
//! |---|---|
//! | `MAX_OFFSET`, `Side`, `Probe`, `Distance`, `Aim`, `Start`, `Landing`, `Inverse` | same names |
//! | `signed_distance`, `side_probe`, `first_guess`, `line_probes`, `line_start`, `sheet_line_start` | same names |
//! | `land`, `raise_ways`, `point_normals`, `raised`, `largest_move`, `way_between`, `crosses_target`, `lever` | same names |
//! | `Walk`, `missed`, `step`, `bracketed`, `raise_direction`, `check_offset`, `bounded` | private, same names |

use std::collections::BTreeMap;

use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, bad, control_normals, unit};
use crate::error::Result;

/// Largest offset from the target a pull accepts, in mm (the pin's `MAX_OFFSET`).
pub const MAX_OFFSET: f64 = 1_000.0;
/// Most measuring steps one landing takes (the pin's `MAX_STEPS`).
const MAX_STEPS: usize = 64;
/// A line meeting the distance's gradient at a smaller cosine than this grazes: it is walked in
/// steps of the distance still missing, each in a row twice as many times it ([`step`]), not in
/// Newton's, and a raise along it moves at most `1 / GRAZING` times the raise (the pin's
/// `GRAZING`).
const GRAZING: f64 = 0.05;
/// The farthest two points within the coordinate budget are apart (mm): the budget's diagonal,
/// with sqrt(3) rounded up to 1.75. A place farther along a line than this is none a walk can
/// land at (the pin's `LONGEST_WAY`).
const LONGEST_WAY: f64 = 2.0 * 1.75 * COORDINATE_LIMIT;
/// How far on (mm) a landed point is looked at again for another face as near (the pin's
/// `LOOK_ON`).
const LOOK_ON: f64 = 0.01;
/// The least step (mm) of a side or line probe off the target (the pin's `1e-6`).
const PROBE_STEP: f64 = 1e-6;
/// How many times the target tolerance a side or line probe steps off the target (the pin's
/// `16.0`).
const PROBE_TIMES: f64 = 16.0;
/// A control that moves less than this (mm) is left out of a lever (the pin's `1e-9`).
const LEVER_STILL: f64 = 1e-9;
/// Two gradients whose cosine is at least this are one face's (the pin's `0.99`).
const SAME_FACE: f64 = 0.99;
/// How many looks a raise way takes for faces as near (the pin's `3`).
const RAISE_LOOKS: usize = 3;

/// Which side of the target's material a measured point lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// Outside the material (for an open target: off it).
    Outside,
    /// In the material.
    Inside,
    /// On the target, within its modelling tolerance.
    On,
}

/// What the caller measured at a point against the target's exact geometry.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Probe {
    /// The target's point nearest the measured point.
    pub foot: Point3,
    /// The side of the material the measured point lies on.
    pub side: Side,
    /// The target's outward normal at the foot, where the caller has it. A point [`Side::On`]
    /// the target needs it.
    pub normal: Option<Vec3>,
}

/// The signed distance of a point from the target's material and its gradient.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Distance {
    /// Distance from the material in mm: positive outside, negative inside, zero on it.
    pub value: f64,
    /// Unit direction in which the distance grows fastest: away from the foot outside, towards
    /// it inside, the outward normal on the target.
    pub gradient: Vec3,
}

/// The signed distance of `point` from the target, as `probe` measured it there. `None` where it
/// has no direction: a point on the target, or as near its foot as no direction can be told,
/// without a normal.
#[must_use]
pub fn signed_distance(point: Point3, probe: Probe) -> Option<Distance> {
    if !point.is_finite() || !probe.foot.is_finite() {
        return None;
    }
    let normal = probe.normal.filter(|n| n.is_finite()).and_then(unit);
    let away = point - probe.foot;
    let length = away.length();
    let sign = match probe.side {
        Side::On => {
            return normal.map(|gradient| Distance {
                value: 0.0,
                gradient,
            });
        }
        Side::Outside => 1.0,
        Side::Inside => -1.0,
    };
    let gradient = unit(away).map(|a| a * sign).or(normal)?;
    Some(Distance {
        value: sign * length,
        gradient,
    })
}

/// How far a side or line probe steps off the target: 16 times `on_target`, at least 1e-6 mm.
fn probe_step(on_target: f64) -> f64 {
    (PROBE_TIMES * on_target).max(PROBE_STEP)
}

/// The point to classify to learn which side of the target `point` lies on next to `foot`, its
/// nearest point on the picked faces: a hair off the foot towards the point (the point itself
/// when it is that near). That side is the material's side at the foot even where faces other
/// than the picked ones lie between the foot and the point. `None` for a point on the target
/// within `on_target`, which has no direction from its foot.
#[must_use]
pub fn side_probe(point: Point3, foot: Point3, on_target: f64) -> Option<Point3> {
    let away = point - foot;
    let length = away.length();
    if !(length.is_finite() && on_target.is_finite() && length > on_target) {
        return None;
    }
    let step = probe_step(on_target).min(length);
    Some(foot + away * (step / length))
}

/// Where a point pulled to its nearest target point `foot` goes first: `offset` mm off the foot
/// on the side `side` of the material the point lies on next to the foot (as [`side_probe`]'s
/// point was classified), out of the material for a point inside it. A point on the target
/// (within `on_target`, or classified [`Side::On`]) goes along `normal`, the target's outward
/// normal at the foot. [`land`] then makes the distance the offset where this place lies nearer
/// another part of the target.
///
/// # Errors
/// [`crate::CageError::Invalid`] for coordinates outside the Form budget, an offset that is not
/// finite or larger than [`MAX_OFFSET`], an `on_target` that is negative or not finite, and a
/// nonzero offset for a point on the target where the target has no normal.
pub fn first_guess(
    point: Point3,
    foot: Point3,
    side: Side,
    normal: Option<Vec3>,
    offset: f64,
    on_target: f64,
) -> Result<Point3> {
    check_offset(offset)?;
    if !bounded(point) || !bounded(foot) {
        return Err(out_of_budget());
    }
    if !(on_target.is_finite() && on_target >= 0.0) {
        return Err(bad("pull target tolerance must be finite and not negative"));
    }
    if offset == 0.0 {
        return Ok(foot);
    }
    let from_foot = point - foot;
    let away = match side {
        Side::Outside if from_foot.length() > on_target => unit(from_foot),
        Side::Inside if from_foot.length() > on_target => unit(-from_foot),
        _ => normal.filter(|n| n.is_finite()).and_then(unit),
    }
    .ok_or_else(|| {
        bad(
            "the target has no outward normal where the point meets it, so no offset can be measured",
        )
    })?;
    let guess = foot + away * offset;
    if !bounded(guess) {
        return Err(out_of_budget());
    }
    Ok(guess)
}

/// The two points to classify, a hair ahead of and behind `crossing` along unit `direction`, to
/// learn which way along the line the material lies ([`line_start`]). `None` for a direction of
/// no length or a point that is not finite.
#[must_use]
pub fn line_probes(crossing: Point3, direction: Vec3, on_target: f64) -> Option<[Point3; 2]> {
    let direction = unit(direction)?;
    if !crossing.is_finite() || !on_target.is_finite() {
        return None;
    }
    let step = probe_step(on_target);
    Some([crossing + direction * step, crossing - direction * step])
}

/// Where a walk along the line through `crossing` (where the line crosses a solid target) with
/// unit `direction` starts: [`line_probes`]' point on the side of the material `offset` lies on,
/// outside for a positive offset and inside for a negative one, as `ahead` and `behind` were
/// classified. `None` where the line only touches the target there (both probes on one side)
/// and for an unusable line.
#[must_use]
pub fn line_start(
    crossing: Point3,
    direction: Vec3,
    ahead: Side,
    behind: Side,
    offset: f64,
    on_target: f64,
) -> Option<Point3> {
    let [front, back] = line_probes(crossing, direction, on_target)?;
    if offset == 0.0 {
        return Some(crossing);
    }
    let (want, other) = if offset > 0.0 {
        (Side::Outside, Side::Inside)
    } else {
        (Side::Inside, Side::Outside)
    };
    match (ahead, behind) {
        (a, b) if a == want && b != want => Some(front),
        (a, b) if b == want && a != want => Some(back),
        (Side::On, b) if b == other => Some(front),
        (a, Side::On) if a == other => Some(back),
        _ => None,
    }
}

/// Where a walk along the line through `crossing` with unit `direction` starts when the target
/// is open (a surface body): a hair off the sheet on the side `point`, the pulled point, came
/// from, or on the side `normal` (the sheet's normal there) faces for a point on the sheet
/// (within `on_target`). `None` for a point on the sheet where the sheet has no normal, or an
/// unusable line.
#[must_use]
pub fn sheet_line_start(
    point: Point3,
    crossing: Point3,
    direction: Vec3,
    normal: Option<Vec3>,
    on_target: f64,
) -> Option<Point3> {
    let [front, back] = line_probes(crossing, direction, on_target)?;
    let direction = unit(direction)?;
    let along = (point - crossing).dot(direction);
    let toward = if (point - crossing).length() > on_target && along != 0.0 {
        along
    } else {
        normal
            .filter(|n| n.is_finite())
            .and_then(unit)?
            .dot(direction)
    };
    if toward > 0.0 {
        Some(front)
    } else if toward < 0.0 {
        Some(back)
    } else {
        None
    }
}

/// How a point is walked to its offset.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Aim {
    /// Along the distance's gradient (a point pulled to its nearest target point).
    Nearest,
    /// Along this line (either way, as the distance asks).
    Line(Vec3),
}

/// A point to land: where its walk starts and how it walks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Start {
    /// Where the walk starts: [`first_guess`]'s point, a line start, or an earlier landing.
    pub point: Point3,
    /// How it walks.
    pub aim: Aim,
}

/// Where a point landed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Landing {
    /// At this point, measured at the offset within the tolerance.
    At(Point3),
    /// No place at the offset was found; where the walk came nearest it, the distance from the
    /// material was this.
    Missed(f64),
    /// The target could not be measured at a point the walk reached.
    Unmeasured,
}

/// One point's walk.
#[derive(Clone, Copy)]
enum Walk {
    /// Along the gradient from `at`.
    Gradient { at: Point3 },
    /// Along the line `direction` through `origin`, at `t`; `grazed` steps in a row were taken
    /// where the line grazes.
    March {
        origin: Point3,
        direction: Vec3,
        t: f64,
        grazed: u32,
    },
    /// Along the line, between `lo` (still short of the offset, missing `miss_lo`) and `hi`
    /// (past it, `miss_hi` < 0), the Illinois way. Until `hi` is measured (`miss_hi` is NaN) it
    /// is a march's step, the `grazed`-th in a row where the line grazes.
    Bracket {
        origin: Point3,
        direction: Vec3,
        lo: f64,
        miss_lo: f64,
        hi: f64,
        miss_hi: f64,
        t: f64,
        grazed: u32,
    },
}

impl Walk {
    fn at(&self) -> Point3 {
        match *self {
            Walk::Gradient { at } => at,
            Walk::March {
                origin,
                direction,
                t,
                ..
            }
            | Walk::Bracket {
                origin,
                direction,
                t,
                ..
            } => origin + direction * t,
        }
    }
}

/// Land each of `starts` `offset` mm from the target's material (negative: in it). `measure` is
/// given the points to measure, all the walks' next points at once, and answers a [`Probe`] for
/// each (`None` where the target could not be measured there). A walk ends where the measured
/// distance is the offset within `tolerance`, or after 64 measurements ([`Landing::Missed`]). An
/// offset of zero lands on the start without measuring (a foot or a crossing is on the target
/// already).
///
/// # Errors
/// [`crate::CageError::Invalid`] for a tolerance that is not finite and positive, a start outside
/// the Form budget, an offset that is not finite or larger than [`MAX_OFFSET`], a line of no
/// length, and a `measure` that does not answer one probe a point.
pub fn land<F>(
    starts: &[Start],
    offset: f64,
    tolerance: f64,
    mut measure: F,
) -> Result<Vec<Landing>>
where
    F: FnMut(&[Point3]) -> Vec<Option<Probe>>,
{
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(bad("pull landing tolerance must be finite and positive"));
    }
    check_offset(offset)?;
    let mut walks = Vec::with_capacity(starts.len());
    let mut outcomes = Vec::with_capacity(starts.len());
    for start in starts {
        if !bounded(start.point) {
            return Err(out_of_budget());
        }
        let walk = match start.aim {
            Aim::Nearest => Walk::Gradient { at: start.point },
            Aim::Line(direction) => Walk::March {
                origin: start.point,
                direction: unit(direction)
                    .ok_or_else(|| bad("pull direction must be finite and nonzero"))?,
                t: 0.0,
                grazed: 0,
            },
        };
        walks.push(walk);
        outcomes.push((offset == 0.0).then_some(Landing::At(start.point)));
    }
    // Nearest the offset so far, for a walk that misses: (|miss|, distance).
    let mut best: Vec<Option<(f64, f64)>> = vec![None; starts.len()];
    for _ in 0..MAX_STEPS {
        let active: Vec<usize> = outcomes
            .iter()
            .enumerate()
            .filter_map(|(i, o)| o.is_none().then_some(i))
            .collect();
        if active.is_empty() {
            break;
        }
        let points: Vec<Point3> = active
            .iter()
            .filter_map(|&i| walks.get(i).map(Walk::at))
            .collect();
        let probes = measure(&points);
        if probes.len() != points.len() {
            return Err(unanswered());
        }
        for ((&i, &point), probe) in active.iter().zip(&points).zip(probes) {
            let (Some(walk), Some(outcome), Some(best)) =
                (walks.get_mut(i), outcomes.get_mut(i), best.get_mut(i))
            else {
                return Err(bad("invalid pull walk"));
            };
            let Some(distance) = probe.and_then(|p| signed_distance(point, p)) else {
                *outcome = Some(Landing::Unmeasured);
                continue;
            };
            let miss = offset - distance.value;
            if best.is_none_or(|(b, _)| miss.abs() < b) {
                *best = Some((miss.abs(), distance.value));
            }
            if miss.abs() <= tolerance {
                *outcome = Some(Landing::At(point));
                continue;
            }
            *walk = step(*walk, miss, distance.gradient);
            if !bounded(walk.at()) {
                *outcome = Some(missed(*best));
            }
        }
    }
    Ok(outcomes
        .into_iter()
        .zip(best)
        .map(|(o, b)| o.unwrap_or_else(|| missed(b)))
        .collect())
}

fn missed(best: Option<(f64, f64)>) -> Landing {
    best.map_or(Landing::Unmeasured, |(_, distance)| {
        Landing::Missed(distance)
    })
}

/// The walk's next point, from where it is: `miss` (offset minus distance) still to go and the
/// distance's `gradient` there.
fn step(walk: Walk, miss: f64, gradient: Vec3) -> Walk {
    match walk {
        // Newton's step on the distance: exact while the foot stays, and short of the offset
        // where another face comes nearer, which the next step measures.
        Walk::Gradient { at } => Walk::Gradient {
            at: at + gradient * miss,
        },
        Walk::March {
            origin,
            direction,
            t,
            grazed,
        } => {
            let slope = direction.dot(gradient);
            // A safe step goes `|miss|` the way the distance changes: the distance changes no
            // faster than the step, so it cannot pass the nearest place at the offset. Along a
            // grazing line that step gains only `slope` of what is missing, so each one in a row
            // takes twice as many times what is missing as the one before: a place the distance
            // grows to is passed after a few, and bracketed. Where at this slope the offset lies
            // farther on than a walk can go ([`LONGEST_WAY`]) there is no place to hurry to: that
            // is a line along the target, whose slope is rounding alone and tells no way, and
            // there the step stays the safe one.
            let safe = if slope >= 0.0 { miss } else { -miss };
            let (next, grazed) = if slope.abs() >= GRAZING {
                (t + miss / slope, 0)
            } else if slope.abs() * LONGEST_WAY >= miss.abs() {
                let times = f64::from(1_u32 << grazed.min(31));
                (t + safe * times, grazed.saturating_add(1))
            } else {
                (t + safe, 0)
            };
            Walk::Bracket {
                origin,
                direction,
                lo: t,
                miss_lo: miss,
                hi: next,
                miss_hi: f64::NAN,
                t: next,
                grazed,
            }
        }
        Walk::Bracket {
            origin,
            direction,
            lo,
            miss_lo,
            hi,
            miss_hi,
            t,
            grazed,
        } => {
            if miss_hi.is_nan() {
                // The step from `lo` has been measured: on the same side of the offset it is the
                // walk's new place; past it, the place is bracketed.
                if miss.signum() == miss_lo.signum() {
                    return step(
                        Walk::March {
                            origin,
                            direction,
                            t,
                            grazed,
                        },
                        miss,
                        gradient,
                    );
                }
                return bracketed(origin, direction, lo, miss_lo, t, miss);
            }
            // Within the bracket: keep the end on this side, halve the other end's miss.
            if miss.signum() == miss_lo.signum() {
                bracketed(origin, direction, t, miss, hi, miss_hi * 0.5)
            } else {
                bracketed(origin, direction, lo, miss_lo * 0.5, t, miss)
            }
        }
    }
}

/// The next point inside a bracket: where the line through its ends' misses crosses zero, or the
/// middle when that falls outside.
fn bracketed(
    origin: Point3,
    direction: Vec3,
    lo: f64,
    miss_lo: f64,
    hi: f64,
    miss_hi: f64,
) -> Walk {
    let span = miss_lo - miss_hi;
    let t = if span == 0.0 {
        f64::NAN
    } else {
        lo + (hi - lo) * (miss_lo / span)
    };
    let inside = (t - lo) * (t - hi) < 0.0;
    Walk::Bracket {
        origin,
        direction,
        lo,
        miss_lo,
        hi,
        miss_hi,
        t: if inside { t } else { (lo + hi) * 0.5 },
        grazed: 0,
    }
}

/// How far a landed point moves when its offset grows by 1 mm, where the distance's gradient at
/// it is `gradient`: along the gradient for a point pulled to its nearest target point, along its
/// line for a point pulled along one (at most `1 / GRAZING` mm where the line grazes). `None` for
/// a gradient or line of no length.
fn raise_direction(aim: Aim, gradient: Vec3) -> Option<Vec3> {
    let gradient = unit(gradient)?;
    match aim {
        Aim::Nearest => Some(gradient),
        Aim::Line(direction) => {
            let direction = unit(direction)?;
            let slope = direction.dot(gradient);
            let slope = if slope.abs() >= GRAZING {
                slope
            } else if slope < 0.0 {
                -GRAZING
            } else {
                GRAZING
            };
            Some(direction / slope)
        }
    }
}

/// The way each landed point goes on from `offset`, as long as it has to go for 1 mm more
/// (deeper into the material for a negative offset); `None` where no distance could be measured.
/// A point as near to several faces (in an inner corner, or in a corner from inside) goes away
/// from all of them: a look a little on the way finds the next one. `measure` is as for [`land`].
///
/// # Errors
/// [`crate::CageError::Invalid`] for a `measure` that does not answer one probe a point.
pub fn raise_ways<F>(landed: &[Start], offset: f64, mut measure: F) -> Result<Vec<Option<Vec3>>>
where
    F: FnMut(&[Point3]) -> Vec<Option<Probe>>,
{
    let on = if offset < 0.0 { -1.0 } else { 1.0 };
    let sum = |gradients: &[Vec3]| gradients.iter().fold(Vec3::ZERO, |sum, &g| sum + g);
    let mut gradients: Vec<Vec<Vec3>> = vec![Vec::new(); landed.len()];
    for _ in 0..RAISE_LOOKS {
        let points: Vec<Point3> = landed
            .iter()
            .zip(&gradients)
            .map(|(start, g)| start.point + sum(g) * (on * LOOK_ON))
            .collect();
        let probes = measure(&points);
        if probes.len() != points.len() {
            return Err(unanswered());
        }
        for ((known, probe), &point) in gradients.iter_mut().zip(probes).zip(&points) {
            let found = probe.and_then(|p| signed_distance(point, p));
            let found = found.map(|distance| distance.gradient);
            known.extend(found.filter(|g| known.iter().all(|k| k.dot(*g) < SAME_FACE)));
        }
    }
    Ok(landed
        .iter()
        .zip(&gradients)
        .map(|(start, g)| raise_direction(start.aim, sum(g)).map(|way| way * on))
        .collect())
}

/// The Form's unit normal at each of `points`: the sum of the vector areas of the faces around
/// the point (each face's normal weighted by its area, so a small sliver does not tilt it), or
/// `None` for a point no face uses or whose faces cancel out. Faces may have any number of
/// corners; their winding gives the normal's sense.
///
/// # Errors
/// [`crate::CageError::Invalid`] for a cage past its budget and a face with fewer than three
/// corners, an index past the points or a corner that is not finite.
pub fn point_normals(points: &[Point3], faces: &[Vec<usize>]) -> Result<Vec<Option<Vec3>>> {
    let normals = control_normals(points, faces)?;
    Ok(normals.into_iter().map(unit).collect())
}

/// The landed points raised: each of `landed` moved its `raise` along its `way`
/// ([`raise_ways`]). The lists go together; what one has beyond the shortest is left out.
#[must_use]
pub fn raised(landed: &[Point3], ways: &[Vec3], raises: &[f64]) -> Vec<Point3> {
    landed
        .iter()
        .zip(ways)
        .zip(raises)
        .map(|((&point, &way), &raise)| point + way * raise)
        .collect()
}

/// The farthest any point went from where it was in `from` to where it is in `to`; 0 for none.
#[must_use]
pub fn largest_move(from: &[Point3], to: &[Point3]) -> f64 {
    from.iter()
        .zip(to)
        .map(|(&a, &b)| (b - a).length())
        .fold(0.0, f64::max)
}

/// The straight way from `from` to `to`, the direction of the ray that [`crosses_target`]'s
/// crossings are cast along; `None` where they are one point, or not finite.
#[must_use]
pub fn way_between(from: Point3, to: Point3) -> Option<Vec3> {
    let way = to - from;
    (way.is_finite() && way.length() > 0.0).then_some(way)
}

/// Whether a point that went straight from `from` to `to` passed the target on its way: one of
/// `crossings` (where the ray from `from` along [`way_between`] meets the target's faces) lies
/// between the two, more than `on_target` from either. An open target has no inside to tell its
/// sides apart by ([`Side`]): its distance is the offset on the far side of a fold as well, and
/// only a crossing tells that a point ended there.
#[must_use]
pub fn crosses_target(from: Point3, to: Point3, crossings: &[Point3], on_target: f64) -> bool {
    let length = from.distance(to);
    crossings.iter().any(|&crossing| {
        let along = from.distance(crossing);
        along > on_target && along < length - on_target
    })
}

/// The inverse of how the surface points one edit moves follow their controls: the points, and a
/// row a control with how much of each point's own move that control takes ([`lever`]).
pub type Inverse<'a> = (&'a [usize], &'a [Vec<f64>]);

/// How the controls move when a pulled point goes one unit of its way: `rest` is where the point
/// and the points that follow it (its symmetry partners) stand, `moved` where they stand after
/// that unit. Control points move as their points do. Surface points (`inverse`) move the
/// controls of the edit that placed them, each by its share of every point's move; a point that
/// edit did not place moves nothing. Controls that move less than 1e-9 are left out.
#[must_use]
pub fn lever(
    rest: &[(usize, Point3)],
    moved: &[(usize, Point3)],
    inverse: Option<Inverse<'_>>,
) -> Vec<(usize, Vec3)> {
    let mut controls: BTreeMap<usize, Vec3> = BTreeMap::new();
    for &(id, to) in moved {
        let Some(&(_, from)) = rest.iter().find(|(at, _)| *at == id) else {
            continue;
        };
        let by = to - from;
        match inverse {
            None => *controls.entry(id).or_insert(Vec3::ZERO) += by,
            Some((points, shares)) => {
                let Some(column) = points.iter().position(|&point| point == id) else {
                    continue;
                };
                for (&control, row) in points.iter().zip(shares) {
                    let share = row.get(column).copied().unwrap_or(0.0);
                    *controls.entry(control).or_insert(Vec3::ZERO) += by * share;
                }
            }
        }
    }
    controls
        .into_iter()
        .filter(|(_, by)| by.length() > LEVER_STILL)
        .collect()
}

fn check_offset(offset: f64) -> Result<()> {
    if offset.is_finite() && offset.abs() <= MAX_OFFSET {
        Ok(())
    } else {
        Err(bad("pull offset must be finite and at most 1000 mm"))
    }
}

const fn out_of_budget() -> crate::CageError {
    bad("pulled points must be finite and within the Form coordinate budget")
}

const fn unanswered() -> crate::CageError {
    bad("pull measurement must answer every point")
}

/// Finite and within the Form coordinate budget, each coordinate on its own as the cage checks
/// it.
fn bounded(point: Point3) -> bool {
    point.is_finite() && point.x.abs().max(point.y.abs()).max(point.z.abs()) <= COORDINATE_LIMIT
}

#[cfg(test)]
mod tests;
