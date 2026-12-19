// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-forms/src/form_clearance/raise.rs` (pin
// a04dce878a, #32523), which has no upstream. Changes: the cage is scx's [`Cage`] with its
// rounding bound beside it; the cancel is the caller's [`Stop`]; errors are [`ClearanceError`].
//! The smallest raises that bring a surface to its offset ([`raise`]).
//!
//! Each raise moves some points a fixed way, so the surface is linear in the raises. The places
//! found too low ([`crate::clearance`]'s look at the cells) become conditions: each is a fixed
//! place of the surface, kept to the end, whose distance must reach the aim. The smallest raises
//! that meet all conditions to first order ([`least_raises`]) are solved for in total, not added
//! to the last ones, so a raise goes down again where it was too much; then the conditions are
//! looked at where they are now and solved again, and once they hold the whole surface is looked
//! at for places not yet among them (an exchange method of semi-infinite programming; Hettich
//! and Kortanek 1993).
//!
//! Nothing here proves anything: the caller makes the raises and asks
//! [`crate::clearance::clearance`].

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::Brep;
use scx_forms_model::Cage;
use scx_forms_model::cells::Weights;
use scx_num::budget::Stop;
use scx_num::vector3d::{Point3, Vec3};

use crate::clearance::{Depth, Find, Form, Goal, Want, Work, about, asked, common_origin};
use crate::error::ClearanceError;
use crate::target::Target;

const OP: &str = "clearance::raise";

/// The most times the whole surface is looked at.
const MAX_ROUNDS: usize = 40;
/// Rounds without a gain of a twentieth of what is missing, after which it is given up. What is
/// missing goes up and down on the way: new places dip where the raises pull the old ones up.
const STALLED: usize = 8;
/// The most times the conditions are solved for between two looks.
const SOLVES: usize = 8;
/// The raises are settled once none changes by more than this, in mm.
const SETTLED: f64 = 0.1;
/// The most places of one face that become conditions in a round.
const PER_FACE: usize = 4;
/// The most conditions.
const MAX_CONDITIONS: usize = 4096;
/// The most sweeps of one solve.
const SWEEPS: usize = 2_000;

/// The raises found.
#[derive(Clone, Debug, PartialEq)]
pub struct Raises {
    /// Each raise in mm, none negative. All zero when there was nothing to raise.
    pub raises: Vec<f64>,
    /// Whether nothing too low was found with them.
    pub enough: bool,
    /// How often the whole surface was looked at.
    pub rounds: usize,
}

/// One place's need for [`least_raises`]: how much each raise lifts it, by raise index, and how
/// much it must rise.
#[derive(Clone, Debug, PartialEq)]
struct Row {
    /// `(raise, lift per mm of that raise)`; a negative lift lowers the place.
    weights: Vec<(usize, f64)>,
    /// How far the place must rise, in mm; a negative need is how far it may fall.
    need: f64,
}

/// The smallest raises, in the least-squares sense, that lift every row at least its need:
/// `count` raises, none negative and none above `cap`. Solved by Hildreth's method (a cyclic
/// projection onto each row's need, and onto each raise's floor and cap, on the dual), which
/// ends when a sweep changes no raise by more than a nanometre or after a bounded number of
/// sweeps. A row no raise lifts cannot be met and is left out; where rows conflict, or the cap
/// is too low, the raises end between them. The caller measures what the raises did.
///
/// # Errors
///
/// [`ClearanceError::Cancelled`] once `stop` is set: the only one.
fn least_raises(
    stop: &Stop,
    rows: &[Row],
    count: usize,
    cap: f64,
) -> Result<Vec<f64>, ClearanceError> {
    let norms: Vec<f64> = rows
        .iter()
        .map(|row| row.weights.iter().map(|(_, w)| w * w).sum())
        .collect();
    let mut duals = vec![0.0_f64; rows.len()];
    let mut bounds = vec![0.0_f64; count];
    let mut raises = vec![0.0_f64; count];
    for _ in 0..SWEEPS {
        stop.check()?;
        let mut largest = 0.0_f64;
        for ((row, &norm), dual) in rows.iter().zip(&norms).zip(duals.iter_mut()) {
            if norm.is_nan() || norm <= 1e-12 {
                continue;
            }
            let lifted: f64 = row
                .weights
                .iter()
                .map(|&(j, w)| w * raises.get(j).copied().unwrap_or(0.0))
                .sum();
            let next = (*dual + (row.need - lifted) / norm).max(0.0);
            let change = next - *dual;
            if change == 0.0 {
                continue;
            }
            *dual = next;
            for &(j, w) in &row.weights {
                if let Some(r) = raises.get_mut(j) {
                    *r += change * w;
                    largest = largest.max((change * w).abs());
                }
            }
        }
        // Each raise's floor of zero and its cap are rows of their own; at most one holds it, so
        // one number is their share: what is added to it at the floor, or taken off at the cap.
        for (raise, bound) in raises.iter_mut().zip(bounds.iter_mut()) {
            let free = *raise - *bound;
            let held = free.max(0.0).min(cap);
            let change = held - *raise;
            *bound = held - free;
            *raise = held;
            largest = largest.max(change.abs());
        }
        if largest <= 1e-9 {
            break;
        }
    }
    Ok(raises.into_iter().map(|r| r.max(0.0).min(cap)).collect())
}

/// A place that must reach the aim.
struct Condition {
    find: Find,
    /// Where it is with no raise.
    at: Vec3,
    /// How it moves a millimetre of each raise that moves it.
    moves: Vec<(usize, Vec3)>,
}

impl Condition {
    fn with(&self, raises: &[f64]) -> Vec3 {
        self.moves
            .iter()
            .filter_map(|&(k, by)| Some(by * *raises.get(k)?))
            .fold(self.at, |x, by| x + by)
    }
}

/// The smallest raises that bring the surface over `faces` of `cage` (each coordinate within
/// `error` of its exact value) to `want` from `body` (module docs), with at most half of the
/// `looks` left, which it counts down. Each of `raises` names the control points it moves and how
/// far each goes a millimetre of it; none is made larger than `cap`.
///
/// # Errors
///
/// [`ClearanceError::Invalid`] for a raise of a point the cage does not have, one that is not
/// finite, or a cap that is not a distance; those of [`crate::clearance::clearance`].
pub fn raise(
    body: &Brep,
    (cage, error): (&Cage, f64),
    faces: &[usize],
    want: Want,
    (raises, cap): (&[Vec<(usize, Vec3)>], f64),
    looks: &mut usize,
    stop: &Stop,
) -> Result<Raises, ClearanceError> {
    let count = raises.len();
    let mut out = Raises {
        raises: vec![0.0; count],
        enough: false,
        rounds: 0,
    };
    let known = |&(id, by): &(usize, Vec3)| id < cage.points.len() && by.is_finite();
    if !(cap >= 0.0 && cap.is_finite() && raises.iter().flatten().all(known)) {
        return Err(ClearanceError::Invalid {
            op: OP,
            why: "a raise moves points of the cage by finite amounts, up to a finite cap",
        });
    }
    // (before the answers below that find nothing to raise: they are for a request that is one)
    let inc = asked(cage, faces, want)?;
    // what moves each control point: the raise, and how far a millimetre of it
    let mut movers: BTreeMap<usize, Vec<(usize, Vec3)>> = BTreeMap::new();
    for (k, raise) in raises.iter().enumerate() {
        for &(id, by) in raise {
            movers.entry(id).or_default().push((k, by));
        }
    }
    let origin = common_origin(body, cage)?;
    let ask = &mut || Ok::<(), ClearanceError>(stop.check()?);
    let Some(target) = Target::new(body, origin, ask)? else {
        return Ok(out);
    };
    let Ok(goal) = Goal::new(want, &target) else {
        return Ok(out);
    };
    let (surface, error) = about(cage, error, origin);
    let form = Form {
        cage: &surface,
        error,
        inc: &inc,
    };
    let mut work = Work::new(body, target, goal, looks, stop);
    let shadow = work.shadow(form, faces)?;
    let mut weights = Weights::new(&surface, &inc);
    let aim = goal.aim;
    let missing = 0.1 * goal.tolerance;
    let mut conditions: Vec<Condition> = Vec::new();
    let mut raises = vec![0.0; count];
    let mut best = f64::NEG_INFINITY;
    let mut stalled = 0;
    while out.rounds < MAX_ROUNDS && *work.looks > work.spared {
        out.rounds += 1;
        let mut trial = shadow.clone();
        for (&id, moved_by) in &movers {
            if let Some(p) = trial.points.get_mut(id) {
                for &(k, by) in moved_by {
                    *p += by * raises.get(k).copied().unwrap_or(0.0);
                }
            }
        }
        let mut low = Vec::new();
        let trial_form = Form {
            cage: &trial,
            ..form
        };
        let exam = work.examine(trial_form, faces, Depth::Coarse, Some(&mut low))?;
        if exam.blind {
            break;
        }
        let worst = low.iter().map(|f| f.value).fold(aim, f64::min);
        stalled = if worst > best + 0.05 * (aim - best) {
            0
        } else {
            stalled + 1
        };
        if worst > best {
            best = worst;
            out.raises.clone_from(&raises);
        }
        if low.is_empty() || worst >= goal.floor && exam.clear {
            out.raises = raises;
            out.enough = true;
            break;
        }
        if stalled >= STALLED {
            break;
        }
        let taken = take(&mut conditions, low, |find| {
            let row =
                weights.of_watched(&find.place, || Ok::<(), ClearanceError>(stop.check()?))?;
            let at = row
                .iter()
                .filter_map(|&(id, w)| Some((*shadow.points.get(id)? - Point3::ORIGIN) * w))
                .fold(Vec3::ZERO, |x, p| x + p);
            let mut moves: BTreeMap<usize, Vec3> = BTreeMap::new();
            for (id, w) in &row {
                for &(k, by) in movers.get(id).into_iter().flatten() {
                    *moves.entry(k).or_insert(Vec3::ZERO) += by * *w;
                }
            }
            let moves = moves.into_iter().filter(|(_, by)| by.length() > 1e-4);
            Ok(Condition {
                find,
                at,
                moves: moves.collect(),
            })
        })?;
        if !taken {
            break;
        }
        // a distance grows no faster than its point moves: one no raises can lift is given up
        let hopeless = conditions.iter().any(|c| {
            let reach: f64 = c.moves.iter().map(|(_, by)| by.length()).sum();
            let from = (c.with(&raises) - c.at).length();
            c.find.value + from + cap * reach < goal.floor
        });
        if hopeless {
            break;
        }
        let mut change = f64::INFINITY;
        for solve in 0..SOLVES {
            if solve > 0 {
                for c in &mut conditions {
                    if !work.look()? {
                        return Ok(out);
                    }
                    let x = c.with(&raises);
                    if let Some(seen) = work.seen(x, 0.02 * goal.tolerance)? {
                        c.find.value = goal.side * seen.distance;
                        c.find.away = seen.away * goal.side;
                    }
                }
            }
            let low = conditions.iter().map(|c| c.find.value).fold(aim, f64::min);
            if low >= aim - missing && change < SETTLED {
                break;
            }
            let rows: Vec<Row> = conditions
                .iter()
                .map(|c| {
                    let weights: Vec<(usize, f64)> = c
                        .moves
                        .iter()
                        .map(|&(k, by)| (k, by.dot(c.find.away)))
                        .filter(|(_, w)| w.abs() > 1e-4)
                        .collect();
                    let now: f64 = weights
                        .iter()
                        .filter_map(|&(k, w)| Some(w * raises.get(k)?))
                        .sum();
                    Row {
                        weights,
                        need: aim + 2.0 * missing - c.find.value + now,
                    }
                })
                .collect();
            let next = least_raises(stop, &rows, count, cap)?;
            change = next
                .iter()
                .zip(&raises)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            raises = next;
        }
    }
    Ok(out)
}

/// Adds the lowest of `low` to the conditions, few a face; whether any was new.
fn take(
    conditions: &mut Vec<Condition>,
    mut low: Vec<Find>,
    mut made: impl FnMut(Find) -> Result<Condition, ClearanceError>,
) -> Result<bool, ClearanceError> {
    low.sort_by(|a, b| {
        a.value
            .total_cmp(&b.value)
            .then_with(|| a.place.cmp(&b.place))
    });
    let known: BTreeSet<_> = conditions.iter().map(|c| c.find.place.clone()).collect();
    let before = conditions.len();
    let mut taken: BTreeMap<usize, usize> = BTreeMap::new();
    for find in low {
        let here = taken.entry(find.place.face).or_default();
        if *here < PER_FACE && conditions.len() < MAX_CONDITIONS && !known.contains(&find.place) {
            *here += 1;
            conditions.push(made(find)?);
        }
    }
    Ok(conditions.len() > before)
}

#[cfg(test)]
#[path = "raise_tests.rs"]
mod tests;
