// Written for solidcorex. Apache-2.0.
//! The largest size of a blend that builds, searched by building candidates
//! ([`largest_that_fits`], row `PF4351`, the pin's `blend::fit_search`): for a caller's
//! "reduce to fit", whose blend is refused as too large naming, where it can, the largest
//! size the kernel estimates fits.
//!
//! The caller builds each candidate and says how it failed ([`FitRefusal`]); this module
//! holds the grid (three significant digits of the size asked, [`fit_step`]), the order of
//! the candidates and the budget, a count of candidates. It reads no clock, so the size found
//! is the same on every computer and however busy it is. A caller searching this way asks
//! its blends with [`NamedFit::Estimated`](crate::NamedFit::Estimated): each refusal names the
//! kernel's estimate without the one blend more that shows it builds, since the search builds
//! the sizes itself (the pin's `with_estimated_sizes`).
//!
//! Not a retry: every candidate is the caller's own blend at another size, and the answer is
//! the largest size built (or none), as the caller asked; the search is the pin's.

use std::collections::BTreeSet;

use scx_num::fmath;

use crate::InsertError;
use crate::error::PlanError;
use scx_num::error::ErrorKind;

/// The most candidates [`largest_that_fits`] builds by default (the pin's `FIT_CANDIDATES`):
/// enough to bisect the grid of up to 10,000 sizes (14), with room for the estimates and the
/// exploration below a failed first midpoint.
pub const FIT_CANDIDATES: usize = 22;

/// How a candidate of [`largest_that_fits`] failed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FitRefusal {
    /// The size is refused as too large: another size may build. `named`: the largest size
    /// the refusal estimates fits, where it names one (the next candidate where it says where
    /// the largest lies).
    TooLarge {
        /// The size the refusal names as the largest that fits.
        named: Option<f64>,
    },
    /// The blend failed as an operation at this size: another size may build.
    Failed,
    /// Not a size the blend could not take (bad input, an exhausted budget, a stop): the
    /// search ends with it.
    Stop,
}

impl FitRefusal {
    /// How the search reads a blend's refusal `e`: as too large (naming its fit where above
    /// 0); bad input (another document's body, an ask with no edges, a vertex not in the body,
    /// an edge asked twice, a swept turn of no round), a stop, an exhausted budget and the
    /// kernel's own fault end the search; any other refusal is a failure at that size (the
    /// pin's application reads its kernel's errors the same way: too large, failed, or stop).
    #[must_use]
    pub fn of(e: &InsertError) -> Self {
        match e {
            InsertError::TooLarge { fits, .. } => Self::TooLarge {
                named: (*fits > 0.0).then_some(*fits),
            },
            InsertError::OtherDocument
            | InsertError::Plan(
                PlanError::NoEdges { .. }
                | PlanError::NoVertex { .. }
                | PlanError::Twice { .. }
                | PlanError::SweptNotRound { .. },
            ) => Self::Stop,
            _ if matches!(
                e.kind(),
                ErrorKind::Exhausted | ErrorKind::Cancelled | ErrorKind::Defect
            ) =>
            {
                Self::Stop
            }
            _ => Self::Failed,
        }
    }
}

/// What [`largest_that_fits`] found: the largest size it built, with its result, or (none
/// built) the smallest size it tried and that candidate's own refusal, so a caller can say
/// what was tried instead of repeating the first refusal's estimate.
#[derive(Debug)]
pub struct FitSearch<B, E> {
    /// The largest size built, with its result.
    pub found: Option<(f64, B)>,
    /// When nothing built: the smallest size tried and how it failed.
    pub smallest_refused: Option<(f64, E)>,
    /// How many candidates were built or refused (the search's work).
    pub tried: usize,
}

/// The grid step of [`largest_that_fits`] for `size`: three significant digits of it.
#[must_use]
pub fn fit_step(size: f64) -> f64 {
    fmath::powf(10.0, fmath::log10(size).floor() - 3.0)
}

/// The candidate of [`largest_that_fits`] for a blend asked at `size` that lies next under
/// the open bound `bound` (the pin's `candidate_under`, SolidCraft #27832): the size that
/// search ends on where every size under the bound builds and none at or past it does. Under
/// the bound by more than rounding, so a bound that is itself a candidate (3, for a round
/// asked at 3.5) gives the one before it (2.999). `None` where it is not past `past` (an
/// estimate of the largest that fits, a margin under the bound) by more than rounding, not
/// under `size`, or no size at all (a bound within a step of 0, or not finite).
#[must_use]
pub fn candidate_under(bound: f64, size: f64, past: f64) -> Option<f64> {
    if !(bound.is_finite() && bound > 0.0 && size.is_finite() && size > 1e-6) {
        return None;
    }
    let q = fit_step(size);
    // `n as f64 * q` is the search's own candidate, bit for bit
    let n = (bound / q * (1.0 - 1e-9)).floor();
    let candidate = n * q;
    (n >= 1.0 && candidate > past * (1.0 + 1e-9) && candidate < size).then_some(candidate)
}

/// The largest size `n q` below `size` (`q` its [`fit_step`]) at which `blend` builds, over at
/// most `budget` blends (the pin's `largest_that_fits`). `refusal` says how a candidate
/// failed. A candidate refused ([`FitRefusal::TooLarge`] or [`FitRefusal::Failed`]) narrows the
/// search: a size that does not build is not one that fits, so the size found is one that
/// was built, and (unless the budget stops the search) the next size up was refused. With
/// none built, the smallest size tried and its failure are kept
/// ([`FitSearch::smallest_refused`]). A candidate's [`FitRefusal::Stop`] is the error.
///
/// The first midpoint bisects; its refusal does not discard the upper half: before anything
/// builds, the search samples integer geometric midpoints between halving levels, capped by
/// the grid intervals the remaining probes can bisect, so the smallest grid size stays
/// reachable. Once a candidate builds, the search brackets it with the nearest larger refusal
/// and refines by bisection: a validated local maximum, not every disconnected band. A
/// refusal as too large naming the size it estimates fits (`hint` for the request's own
/// refusal) is tried next, unless within 1% of the size refused (which says nothing of where
/// the largest lies); once it builds the sizes above it are tried 1, 2, 4, ... steps up until
/// one is refused. Where building is monotone in the size the size found is the one
/// bisection finds. Building is not always monotone, so a search that found nothing has not
/// shown that nothing smaller builds.
///
/// # Errors
///
/// The refusal of the first candidate `refusal` reads as [`FitRefusal::Stop`].
pub fn largest_that_fits<B, E>(
    size: f64,
    hint: Option<f64>,
    budget: usize,
    mut blend: impl FnMut(f64) -> Result<B, E>,
    refusal: impl Fn(&E) -> FitRefusal,
) -> Result<FitSearch<B, E>, E> {
    if !(size.is_finite() && size > 1e-6) {
        return Ok(FitSearch {
            found: None,
            smallest_refused: None,
            tried: 0,
        });
    }
    let q = fit_step(size);
    // sizes n q for n in [0, hi): hi is too large (the request, or above it), lo works
    let mut hi = (size / q).ceil() as u64;
    let mut lo = 0_u64;
    let mut best: Option<B> = None;
    let mut smallest_refused: Option<(f64, E)> = None;
    let mut attempted = BTreeSet::new();
    // the step on the grid at or below an estimate (a hair over, so 1.24 / 0.001 is 1240),
    // for an estimate that says where the largest size lies: at least 1% below the size
    // refused. An estimate a margin below it says only that the size was refused, and the
    // blend just under such a limit can be the slowest to try.
    let lead = |estimate: f64, refused: f64| {
        (estimate < 0.99 * refused).then(|| (estimate / q * (1.0 + 1e-12)).floor() as u64)
    };
    let mut next_hint = hint.and_then(|e| lead(e, size));
    // steps up from `lo` while climbing from a built estimate
    let mut climb: Option<u64> = None;
    // the budget shared between exploration and refinement: enough calls kept to bisect the
    // remaining grid even when an estimate fails without narrowing it
    let (mut led, mut tried) = (0, 0);
    let mut failed_hint = false;
    let last = u32::try_from(budget.saturating_sub(1)).unwrap_or(u32::MAX);
    while hi - lo > 1 && tried < budget {
        let cap =
            2_u64.saturating_pow(last.saturating_sub(u32::try_from(tried).unwrap_or(u32::MAX)));
        let guided = if led < 6 && hi - lo <= cap && (best.is_some() || !failed_hint) {
            match next_hint
                .take()
                .filter(|h| lo < *h && *h < hi && !attempted.contains(h))
            {
                Some(h) => Some((h, true)),
                None => climb.map(|step| (lo.saturating_add(step).min(hi - 1), false)),
            }
        } else {
            None
        };
        let (n, from_hint) = if let Some(g) = guided {
            led += 1;
            g
        } else {
            let n = if best.is_some() || tried == 0 {
                lo + (hi - lo) / 2
            } else {
                // floor(hi / sqrt 2): a probe between each pair of halving levels in exact
                // integer arithmetic; either outcome leaves at most `cap` grid intervals
                (hi.saturating_mul(hi) / 2).isqrt().min(cap)
            };
            (n, false)
        };
        let was_guided = guided.is_some();
        if !attempted.insert(n) {
            // a refused estimate met again as an ordinary probe: its refusal already bounds
            hi = n;
            climb = None;
            continue;
        }
        tried += 1;
        match blend(n as f64 * q) {
            Ok(b) => {
                let step = n - lo;
                lo = n;
                best = Some(b);
                // only refusals above this built size bound its upward refinement
                hi = attempted
                    .range(n.saturating_add(1)..)
                    .next()
                    .copied()
                    .unwrap_or(hi)
                    .min(hi);
                // climb from a built estimate, doubling the step each time one builds
                climb = if from_hint {
                    Some(1)
                } else if was_guided {
                    Some(step.saturating_mul(2))
                } else {
                    None
                };
            }
            Err(e) => {
                let named = match refusal(&e) {
                    FitRefusal::TooLarge { named } => Some(named),
                    FitRefusal::Failed => None,
                    FitRefusal::Stop => return Err(e),
                };
                // the first midpoint can fail below a working band: the upper interval stays
                // for exploration, as with an unvalidated estimate
                if best.is_some() || (!from_hint && tried > 1) {
                    hi = n;
                } else if from_hint {
                    // a failed estimate is no evidence for another estimate chain
                    failed_hint = true;
                }
                climb = None;
                if let Some(named) = named {
                    next_hint = named.and_then(|est| lead(est, n as f64 * q));
                }
                if smallest_refused
                    .as_ref()
                    .is_none_or(|(at, _)| n as f64 * q < *at)
                {
                    smallest_refused = Some((n as f64 * q, e));
                }
            }
        }
    }
    let found = best.map(|b| (lo as f64 * q, b));
    let smallest_refused = if found.is_some() {
        None
    } else {
        smallest_refused
    };
    Ok(FitSearch {
        found,
        smallest_refused,
        tried,
    })
}

#[cfg(test)]
mod tests {
    use super::{FitRefusal, candidate_under, fit_step, largest_that_fits};

    /// The pin's `the_candidate_under_a_bound_is_the_search_s_size_next_below_it` (#27832).
    #[test]
    fn the_candidate_under_a_bound_is_the_search_s_size_next_below_it() {
        // a round asked at 2 is searched in steps of 0.001: under 1.004347 (its estimate 0.01
        // less), 1.004
        let q = fit_step(2.0);
        assert_eq!(candidate_under(1.004_347, 2.0, 0.994_347), Some(1004.0 * q));
        // a bound that is itself a step, exactly or within rounding: the step before it
        assert_eq!(candidate_under(3.0, 3.5, 2.99), Some(2999.0 * q));
        assert_eq!(
            candidate_under(3.000_000_000_000_000_4, 3.01, 2.99),
            Some(2999.0 * q)
        );
        // a round asked at 85 is searched in steps of 0.01: 24.99 under 25 is the estimate
        assert_eq!(candidate_under(25.0, 85.355_339, 24.99), None);
        // not under the size asked; within a step of 0; not a size
        assert_eq!(candidate_under(5.0, 2.0, 1.0), None);
        assert_eq!(candidate_under(0.0005, 2.0, 0.0), None);
        assert_eq!(candidate_under(f64::NAN, 2.0, 0.0), None);
        assert_eq!(candidate_under(1.0, 0.0, 0.0), None);
    }

    /// Where every size under a limit builds, the search ends on the grid's size next under
    /// it, the next size up refused; an estimate a margin under the limit leads it there in a
    /// few blends.
    #[test]
    fn a_monotone_blend_is_searched_to_the_size_next_under_its_limit() {
        let refused = |e: &f64| FitRefusal::TooLarge { named: Some(*e) };
        for (size, limit, hint) in [
            (8.0, 3.0, None),
            (8.0, 3.0, Some(2.99)),
            (2.0, 1.0043, None),
        ] {
            let s = largest_that_fits(
                size,
                hint,
                super::FIT_CANDIDATES,
                |at| {
                    if at <= limit {
                        Ok(at)
                    } else {
                        Err(limit - 0.01)
                    }
                },
                refused,
            )
            .unwrap();
            let (at, built) = s.found.unwrap();
            assert_eq!(at, built);
            let q = fit_step(size);
            assert!(at <= limit && at + q > limit, "{size} {limit}: {at}");
            assert!(s.tried <= super::FIT_CANDIDATES, "{}", s.tried);
        }
        // nothing builds: the smallest size tried, with its refusal
        let s = largest_that_fits(
            2.0,
            None,
            22,
            |_| Err::<f64, f64>(0.0),
            |_| FitRefusal::Failed,
        )
        .unwrap();
        assert!(s.found.is_none());
        assert!(
            s.smallest_refused.is_some_and(|(at, _)| at < 0.01),
            "{:?}",
            s.smallest_refused
        );
        // a stop ends the search with its error
        let e = largest_that_fits(
            2.0,
            None,
            22,
            |_| Err::<f64, f64>(7.0),
            |_| FitRefusal::Stop,
        );
        assert_eq!(e.err(), Some(7.0));
    }
}
