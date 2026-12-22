// Written for solidcorex. Apache-2.0.
//! Copies along a path spaced by a straight line, as a chain's links sit on their pins: each copy
//! starts where a straight line of the spacing from the previous copy's start meets the path
//! further on ([`next_station`]). On a straight run that is the spacing along the path; on a bend
//! of radius `r` each copy takes `2 r asin(step / 2r)` of it. [`chord_copies`] gives every copy's
//! station, its move from the original and, when the copies turn with the path, its turn.
//!
//! The path is given as `point(d)`, its point at a distance `d` along it, and `tangent(d)`, its
//! direction there; the caller owns the path (lines, arcs, a closed loop).
//!
//! | pin (`cad_geom::chord_step`) | here |
//! |---|---|
//! | `next_station`, `chord_copies`, `ChordCopy`, `ChordStepError` | the same names |
//! | `chord_copies(.., normal, orient, from, step, n, end)` | [`ChordRun`]; `orient` and its normal are one `turned_about` |

use scx_num::certified::UNIT;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::Caused;

/// Most steps along the path [`next_station`] looks for its point in before it gives up: past
/// them the path turns too tightly for the spacing (the pin's figure).
pub const MAX_REACH_STEPS: usize = 64;

/// Probes per step [`next_station`] takes along the path (the pin's figure): a bend that brings
/// the path back within the spacing between two probes a whole step apart is found, and one that
/// does so between two of these is not.
pub const PROBES_PER_STEP: usize = 8;

/// Most halvings [`next_station`] narrows the station down by (the pin's figure). It bounds the
/// iterations, not the width: two doubles with none between them are halved no further.
pub const BISECTIONS: usize = 64;

/// The most copies [`chord_copies`] reserves room for up front; more still come, the lists
/// growing as they are found.
const MAX_PREALLOCATED: usize = 4096;

/// Why [`chord_copies`] found no copies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChordStepError {
    /// No point the spacing away within [`MAX_REACH_STEPS`] steps along the path: it turns too
    /// tightly.
    TooTight,
    /// The copies run past the end of an open path.
    PastEnd,
    /// The spacing or the first station is not finite, or the spacing not above zero.
    Spacing,
    /// The path gave no finite point or direction at a station.
    Path,
}

impl Caused for ChordStepError {
    fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    fn name(&self) -> &'static str {
        match self {
            Self::TooTight => "too_tight",
            Self::PastEnd => "past_end",
            Self::Spacing => "spacing",
            Self::Path => "path",
        }
    }
}

/// What [`chord_copies`] lays along the path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChordRun {
    /// How far along the path the original starts.
    pub from: f64,
    /// The straight line from each start to the next.
    pub step: f64,
    /// How many there are in all, the original with them.
    pub count: usize,
    /// The furthest a copy may start: an open path's end.
    pub end: Option<f64>,
    /// The axis the copies turn about with the path; `None` for copies that are only moved.
    pub turned_about: Option<UnitVec3>,
}

/// One copy along the path ([`chord_copies`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChordCopy {
    /// How far along the path the copy starts.
    pub station: f64,
    /// The move from the original's start to the copy's.
    pub offset: Vec3,
    /// The angle (radians, right-handed about [`ChordRun::turned_about`]) that turns the original
    /// onto the copy about the original's start; 0 for a copy that is only moved.
    pub turn: f64,
}

/// The path's point at `d`, a finite one.
fn point_at(point: &impl Fn(f64) -> Option<Point3>, d: f64) -> Result<Point3, ChordStepError> {
    point(d)
        .filter(|p| p.is_finite())
        .ok_or(ChordStepError::Path)
}

/// The first distance past `s` found whose point is `step` from `s`'s in a straight line, narrowed
/// down by up to [`BISECTIONS`] halvings. A straight line is never longer than the path, so it is at
/// least `step` further on; from there the path is probed every `step / `[`PROBES_PER_STEP`] up
/// to the first probe that far away, then bisected. `end` is the furthest an open path's points
/// go and its last probe: `point` is never asked past it. An end nearer than `step` is the station
/// only when rounding alone can account for what is missing: that of `s`, of `end` and of the
/// distance between their points. An `s` past `end`, by however little, is refused.
///
/// A path that comes `step` away and back within one probe is stepped over: the probes are the
/// pin's sampling, not a proof that the station is the first.
///
/// # Errors
///
/// [`ChordStepError::PastEnd`] when the path ends before a point `step` away,
/// [`ChordStepError::TooTight`] when none is found within [`MAX_REACH_STEPS`] steps,
/// [`ChordStepError::Spacing`] and [`ChordStepError::Path`] for what they say.
pub fn next_station(
    point: &impl Fn(f64) -> Option<Point3>,
    s: f64,
    step: f64,
    end: Option<f64>,
) -> Result<f64, ChordStepError> {
    Ok(next_rounded(point, Station::given(s), step, end)?.at)
}

/// A station, and the most rounding can have moved it by.
#[derive(Debug, Clone, Copy)]
struct Station {
    at: f64,
    rounding: f64,
}

impl Station {
    /// A station as its caller gives it: the double nearest the one meant.
    fn given(at: f64) -> Self {
        Self {
            at,
            rounding: UNIT * at.abs(),
        }
    }
}

/// The most rounding can move the distance between the points `a` and `b`, about `step` apart.
/// Each coordinate is a double nearest the path's own; the differences, squares, sums and root
/// of [`Point3::distance`] then move it by a share of at most 3.5 [`UNIT`], taken as 4.
fn distance_rounding(a: Point3, b: Point3, step: f64) -> f64 {
    let size = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
    UNIT * size(a) + UNIT * size(b) + 4.0 * UNIT * step
}

/// [`next_station`] from a start that carries rounding of its own. The station found carries that
/// on, with the last halving's width and the rounding of the distance it was found by.
fn next_rounded(
    point: &impl Fn(f64) -> Option<Point3>,
    from: Station,
    step: f64,
    end: Option<f64>,
) -> Result<Station, ChordStepError> {
    let s = from.at;
    if !(step.is_finite() && step > 0.0 && s.is_finite()) {
        return Err(ChordStepError::Spacing);
    }
    if end.is_some_and(|end| s > end) {
        return Err(ChordStepError::PastEnd);
    }
    let at = point_at(point, s)?;
    let away = |d: f64| -> Result<f64, ChordStepError> { Ok(point_at(point, d)?.distance(at)) };
    let up_to_end = |d: f64| end.map_or(d, |end| d.min(end));
    let probe = step / PROBES_PER_STEP as f64;
    let (mut lo, mut hi) = (s, up_to_end(s + step));
    let mut tries = 0;
    let rounding = loop {
        let there = point_at(point, hi)?;
        let reached = there.distance(at);
        let rounding = from.rounding + distance_rounding(at, there, step);
        if reached >= step {
            break rounding;
        }
        // An open path's points stop at its end, so none past it is any further away.
        if let Some(end) = end
            && hi >= end
        {
            let last = Station::given(end);
            return if hi > s && step - reached <= rounding + last.rounding {
                Ok(last)
            } else {
                Err(ChordStepError::PastEnd)
            };
        }
        lo = hi;
        hi = up_to_end(hi + probe);
        tries += 1;
        if tries > MAX_REACH_STEPS * PROBES_PER_STEP {
            return Err(ChordStepError::TooTight);
        }
    };
    for _ in 0..BISECTIONS {
        let mid = lo.midpoint(hi);
        if away(mid)? < step {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(Station {
        at: hi,
        // two doubles side by side are at most twice the unit roundoff apart
        rounding: rounding + 2.0 * UNIT * hi.abs(),
    })
}

/// How far past an open path's `end` an original may be asked to start and still start at the end
/// (the pin's figures, `beyond`). It is for the start a caller gives and for nothing else: no
/// spacing is shortened by it.
fn start_allowance(end: f64) -> f64 {
    end * 1e-5 + 1e-6
}

/// The copies of an original laid along the path by `run`, the original left out.
///
/// Copies that turn each lie along the line to the next copy's start, as the original lies along
/// the line to its own next, so every copy's far end is the next one's start. The last one, with
/// no start after it on the path, turns with the path (`tangent`) instead.
///
/// Each start is found by [`next_station`]'s probes, [`PROBES_PER_STEP`] a step, so where the path
/// comes the spacing away and back between two probes that start is stepped over, and the copy and
/// all after it lie further on. An open path is never asked for anything past its end.
///
/// The original's start is held to the path: one past the end by no more than the pin's allowance
/// (`1e-5` of the end and `1e-6`) is moved back to the end. [`next_station`] moves no start, and
/// refuses any past the end. Neither shortens a spacing: the last copy may start at an end nearer
/// than the step only by what rounding can have gathered over the copies before it.
///
/// # Errors
///
/// Those of [`next_station`], and [`ChordStepError::PastEnd`] when the original starts past
/// [`ChordRun::end`].
pub fn chord_copies(
    point: impl Fn(f64) -> Option<Point3>,
    tangent: impl Fn(f64) -> Option<Vec3>,
    run: &ChordRun,
) -> Result<Vec<ChordCopy>, ChordStepError> {
    let ChordRun {
        from,
        step,
        count,
        end,
        turned_about,
    } = *run;
    let from = match end {
        Some(end) if from > end + start_allowance(end) => return Err(ChordStepError::PastEnd),
        Some(end) if from > end => end,
        _ => from,
    };
    let mut starts = Vec::with_capacity(count.saturating_add(1).min(MAX_PREALLOCATED));
    let mut s = Station::given(from);
    starts.push(s.at);
    for _ in 1..count {
        s = next_rounded(&point, s, step, end)?;
        starts.push(s.at);
    }
    // The start after the last copy, which the last one lies toward, when the path has one.
    if turned_about.is_some()
        && let Ok(after) = next_rounded(&point, s, step, end)
    {
        starts.push(after.at);
    }
    // The direction copy `i` lies along: to the next copy's start, else the path's.
    let along = |i: usize| -> Result<Vec3, ChordStepError> {
        let a = starts.get(i).copied().unwrap_or(from);
        if let Some(b) = starts.get(i + 1) {
            let d = point_at(&point, *b)? - point_at(&point, a)?;
            // (the pin's least length)
            if d.length() > 1e-12 {
                return Ok(d);
            }
        }
        tangent(a)
            .filter(|t| t.is_finite())
            .ok_or(ChordStepError::Path)
    };
    let p0 = point_at(&point, from)?;
    let turning = turned_about.map(|axis| Ok((axis, along(0)?))).transpose()?;
    starts
        .iter()
        .enumerate()
        .take(count)
        .skip(1)
        .map(|(i, &station)| {
            let turn = match turning {
                Some((axis, d0)) => {
                    let d = along(i)?;
                    fmath::atan2(d0.cross(d).dot(*axis), d0.dot(d))
                }
                None => 0.0,
            };
            Ok(ChordCopy {
                station,
                offset: point_at(&point, station)? - p0,
                turn,
            })
        })
        .collect()
}
