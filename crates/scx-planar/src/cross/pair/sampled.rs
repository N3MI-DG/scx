// Written for solidcorex. Apache-2.0.
//! The sampled arm of `DecisionSite::CrossPairSeeded` (row PF4960) beside [`super::run`]:
//! where two curves of which neither has an implicit form meet, as the pin's
//! `global_curve_intersect` finds them (`Owed::CrossPairSeeded`).
//!
//! Both curves become NURBS curves and are met by [`Curve::meetings_under`] under
//! [`Proofs::Sample`] (the pin's seeded leaf search, `DecisionSite::MeetingsSeeded`), the reach
//! the resolution. The pin gives no multiplicity, so each point is read here:
//! - two ends that are one point, to the bit, are the exact end meet the Prove arm gives
//!   ([`super::end_meet`]);
//! - any other point is one simple crossing where the Krawczyk operator over the box of its
//!   parameters, widened by the resolution over each curve's speed there, proves exactly one
//!   crossing in it ([`super::krawczyk`]); otherwise it is a touch of multiplicity 2, not exact
//!   (a tangency, a near miss within the resolution, or a crossing too shallow for the box).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Curve::global_curve_intersect`: points and coincident ranges, no multiplicity | the same search ([`Curve::meetings_under`]); multiplicity from exact ends and the Krawczyk operator |

use std::sync::Arc;

use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Licence, Proofs, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::{Bz, Kraw, end_meet, krawczyk, point_and_slope};
use crate::cross::{CrossError, Crossings, Meet, Overlap, Which};

/// The meets and stretches of `a` and `b` (in this order, `which` the caller's curve of `a`)
/// by the pin's route (module docs), `proofs` the caller's mode (Sample, where this arm runs).
#[allow(
    clippy::too_many_arguments,
    reason = "the pair's inputs, the licence and the mode the arm runs under"
)]
pub(super) fn run(
    licence: &Licence<'_>,
    proofs: Proofs,
    a: &Bz<'_>,
    b: &Bz<'_>,
    which: Which,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Crossings>, CrossError> {
    let undecided = CrossError::Undecided {
        curve: which,
        range: [0.0, 1.0],
    };
    let (Some(ca), Some(cb), Some(whole)) = (
        nurbs(licence, a),
        nurbs(licence, b),
        Extent1d::new(0.0, 1.0),
    ) else {
        return Err(undecided);
    };
    let reach = res.zone().mm();
    let met = ca
        .meetings_under(proofs, whole, &cb, whole, reach, budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => CrossError::Exhausted(x),
            CurveError::Stopped => CrossError::Stopped(Stopped),
            _ => undecided,
        })?;
    let mut meets = Vec::new();
    let mut overlaps = Vec::new();
    for m in met.meets {
        match m {
            Meeting::Point { t: [s, t], .. } => meets.push(point_meet(licence, a, b, s, t, reach)),
            Meeting::Overlap { over, reversed, .. } => {
                let (lo, hi) = (over[1].min(), over[1].max());
                overlaps.push(Overlap {
                    a: [over[0].min(), over[0].max()],
                    b: if reversed { [hi, lo] } else { [lo, hi] },
                });
            }
        }
    }
    meets.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]).then(x.a[1].total_cmp(&y.a[1])));
    Ok(licence.unproved(Crossings {
        meets,
        overlaps,
        owed: None,
    }))
}

/// The meet at `a`'s `s` and `b`'s `t` (module docs).
fn point_meet(_: &Licence<'_>, a: &Bz<'_>, b: &Bz<'_>, s: f64, t: f64, reach: f64) -> Meet {
    let ends = [0.0, 1.0];
    if ends.contains(&s) && ends.contains(&t) && a.end(s) == b.end(t) {
        return end_meet(a, b, s, t, a.end(s));
    }
    let (_, da) = point_and_slope(&a.h, s);
    let (_, db) = point_and_slope(&b.h, t);
    let half = |d: scx_num::vector2d::Point2| reach / scx_num::fmath::hypot(d.x, d.y);
    let (ha, hb) = (half(da), half(db));
    let simple = ha.is_finite()
        && hb.is_finite()
        && matches!(
            krawczyk(&a.h, &b.h, [[s - ha, s + ha], [t - hb, t + hb]]),
            Kraw::One(_)
        );
    Meet {
        a: [s, s],
        b: [t, t],
        at: a.rat.point_at([s, s]),
        multiplicity: if simple { 1 } else { 2 },
        exact: simple,
    }
}

/// The curve as a NURBS curve of one span in the plane `z = 0`.
fn nurbs(_: &Licence<'_>, c: &Bz<'_>) -> Option<Curve> {
    let n = c.rat.points.len().checked_sub(1)?;
    let knots: Vec<f64> = core::iter::repeat_n(0.0, n + 1)
        .chain(core::iter::repeat_n(1.0, n + 1))
        .collect();
    let points = c.rat.points.iter().map(|p| [p.x, p.y, 0.0]).collect();
    let weights = (!c.polynomial).then(|| c.rat.weights.clone());
    let knots = KnotVector::new(n, knots).ok()?;
    NurbsCurve::new(knots, points, weights)
        .ok()
        .map(|n| Curve::Nurbs(Arc::new(n)))
}
