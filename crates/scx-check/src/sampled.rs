// Written for solidcorex. Apache-2.0.
//! The sampled arms of scx-check's sites: each takes the fork's [`Licence`] (site lint L8).

use std::collections::BTreeSet;

use scx_brep::Entity;
use scx_num::cert::{Licence, Owed, Unproved};

use crate::Undecided;

use crate::findings::FeatureScope;
use crate::radial::{Edgewise, Verdict};

/// Where the pin reads an edge's radial order, the way along its interval (its
/// `extent.evaluate(0.456)`).
const PIN_RADIAL_AT: f64 = 0.456;

/// The sampled arm of `BoundSite::CrossPairs` ([`crate::check_feature`], row PF3765, ruled
/// 12-13): under Defer and Sample a feature's result is asked at [`crate::Scope::Feature`]
/// against the body it started from, the face pairs of the faces the feature made or changed,
/// and every other pair is owed, not asked. The pin asks no face pair at any level, so there
/// is no pin method; Prove asks every pair ([`FeatureScope::Full`]).
///
/// # Errors
///
/// None: the scope is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) const fn owed_pairs_scope(
    lic: &Licence<'_>,
) -> Result<Unproved<FeatureScope>, core::convert::Infallible> {
    Ok(lic.unproved(FeatureScope::FullExceptOwedPairs))
}

/// The sampled arm of `BoundSite::RadialOrderAtPoint` (row PF4440): the radial order of
/// the pairs `ask` read at the pin's one point ([`PIN_RADIAL_AT`] of the interval, its
/// `radial_order`) beside the middle's reading ([`Edgewise::new`]), not certified along the
/// edge. A pair whose angle there and at the middle are both outside its spread with
/// opposite signs, the shorter way between them through zero, has crossed between the two:
/// [`Verdict::Swapped`] over that stretch. A
/// reading that cannot be taken (no tangent or normal there) decides nothing against the
/// middle's, as the pin's walk passes over an evaluation that fails; otherwise
/// [`Verdict::Kept`].
///
/// # Errors
///
/// None: the order is read, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn radial_order_at_point(
    lic: &Licence<'_>,
    w: &Edgewise<'_>,
    ask: &[usize],
) -> Result<Unproved<Verdict>, core::convert::Infallible> {
    let s = w.along(PIN_RADIAL_AT);
    let mid = w.along(0.5);
    let Some(thetas) = w.thetas_at(s) else {
        return Ok(lic.unproved(Verdict::Kept));
    };
    for &k in ask {
        let (Some(p), Some(&t)) = (w.pairs().get(k), thetas.get(k)) else {
            continue;
        };
        if crate::radial::crossed(p.theta, t, p.spread)
            && let Some(fins) = w.fins(k)
        {
            return Ok(lic.unproved(Verdict::Swapped {
                fins,
                at: scx_num::interval::Ivl::new(s.min(mid), s.max(mid)),
            }));
        }
    }
    Ok(lic.unproved(Verdict::Kept))
}

/// The sampled arm of `DecisionSite::OwnEdgeCross` (row PF5138): each NURBS edge whose search
/// against itself ([`Undecided::LoopsCross`] with one edge as both `a` and `b`) a face's loop
/// test could not settle is owed (its site's kind, `OwnEdgeCross`, listed in `Findings::unchecked`),
/// not undecided; the items of `open` of any other kind stay undecided. The pin's loop test
/// (`loop_crosses_itself`, its face test 38) pairs two different edges of a loop and never an
/// edge with itself, so the pin asks nothing here; a proved crossing is a finding before this
/// runs and stays one.
///
/// # Errors
///
/// None: the open items are filed, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
// perf: none added; the edge is searched as under Prove, only its open answer is filed.
pub(crate) fn owed_own_edges(
    lic: &Licence<'_>,
    open: Vec<Undecided>,
) -> Result<Unproved<OwnEdges>, core::convert::Infallible> {
    let mut edges = BTreeSet::new();
    let mut rest = Vec::new();
    for u in open {
        match u {
            Undecided::LoopsCross { a, b, .. } if a == b => {
                edges.insert(a);
            }
            other => rest.push(other),
        }
    }
    let kind = lic.site().owed();
    let owed = edges.into_iter().map(|e| (Entity::Edge(e), kind)).collect();
    Ok(lic.unproved((owed, rest)))
}

/// What the own-edge site gives: the edges owed, and the loop test's other open items.
pub(crate) type OwnEdges = (Vec<(Entity, Owed)>, Vec<Undecided>);
