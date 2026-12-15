// Written for solidcorex. Apache-2.0.
//! Faces split on one surface made one in an inward shell's cavity source (row PF3906, the
//! pin's offset as one arrangement merged whole: `offset_executive::merge`, SolidCraft
//! #29686).
//!
//! A bore that breaks out through a wall leaves its cylinder in pieces: a record may split it
//! at the cylinder's own seam angle into a sliver and the rest. Inward, the opening widens by
//! the wall on each side, and a sliver narrower than that is consumed by the faces beside it:
//! the face-by-face offset moves each piece's edges and the sliver's ends pass each other
//! (`ReplaceRefusal::EndsPassed`), a change of topology a replacement does not make. The pin
//! offsets the faces as one arrangement and merges the result, so the consumed piece is gone
//! and the bore is one face in the shell (its outer skin and its cavity).
//!
//! So the cavity's source has each such pair made one before the offset
//! ([`Draft::merge_faces_across`](scx_brep::Draft::merge_faces_across): equal surfaces, the
//! same sides), and the edges left meeting at a vertex nothing else ends at joined there
//! ([`Draft::join_edges_at_anew`](scx_brep::Draft::join_edges_at_anew)): the point set is the
//! same, only a split nothing needed goes. A pair is merged only where the edge between them
//! is its surface's own parameter seam (one face's extent ends on a seam value, the other's
//! starts on one): the chart's cut, which the pin's face crosses as one; a split of the model
//! (a side split by a cut plane, `PF1686`) stays split in the lining, as in the pin. A pair is
//! merged where the two faces meet across that one edge only, so the merged face never wraps its surface (two halves of a whole
//! cylinder are left as they are: the seam step owns a wrapping face), and where neither is
//! open (an open face is its own rim). Decided up front from the topology and the surfaces'
//! own `==`, before anything is offset; only the cavity's source changes, so the outer skin
//! keeps the body's faces. A pair the draft refuses to merge, or a vertex it refuses to join
//! at, is left split, as the body was; nothing is retried.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, Face, FaceId, VertexId};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;

/// Whether two faces on one surface meet across its parameter seam: in a periodic direction
/// one face's extent ends on a seam value (`base` plus whole periods) and the other's starts
/// on one, so the edge between them is the chart's cut, not a split of the model; and the two
/// together are shorter than the period, so the merged face does not wrap its surface (two
/// halves of a torus whose second seam edge a notch breaks stay two). Neither may be a whole
/// period across the other direction (a band, not a patch): the pin keeps two bands of a
/// closed net that meet across its other seam as two faces. Within a billionth of the period,
/// the extents' own reading (`Face::uv_extent`).
fn across_seam(f: Face<'_>, g: Face<'_>) -> bool {
    let (Some(a), Some(b)) = (f.uv_extent(), g.uv_extent()) else {
        return false;
    };
    let d = f.surface().domain();
    let on = |dom: ParamDomain, x: Extent1d, y: Extent1d| match dom {
        ParamDomain::Periodic { period, base, .. } => {
            let seam = |t: f64| {
                let k = ((t - base) / period).round();
                (t - (base + k * period)).abs() <= 1e-9 * period
            };
            let short = x.length() + y.length() < period * (1.0 - 1e-9);
            short && ((seam(x.max()) && seam(y.min())) || (seam(y.max()) && seam(x.min())))
        }
        _ => false,
    };
    // A whole period across: a band, not a patch; its pieces stay as they are.
    let band = |dom: ParamDomain, x: Extent1d, y: Extent1d| match dom {
        ParamDomain::Periodic { period, .. } => x.length().max(y.length()) >= period * (1.0 - 1e-9),
        _ => false,
    };
    let (au, bu, av, bv) = (
        a.x_interval(),
        b.x_interval(),
        a.y_interval(),
        b.y_interval(),
    );
    (on(d.u, au, bu) && !band(d.v, av, bv)) || (on(d.v, av, bv) && !band(d.u, au, bu))
}

/// The edges of `body` between two faces on one surface that meet across it alone, neither
/// in `open` (module docs).
fn splits(body: &Brep, open: &BTreeSet<FaceId>) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for e in body.edges() {
        let mut fins = e.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        let (f, g) = (a.face, b.face);
        if f == g || open.contains(&f) || open.contains(&g) {
            continue;
        }
        let (Some(ff), Some(gf)) = (body.face(f), body.face(g)) else {
            continue;
        };
        if ff.surface() != gf.surface() || !across_seam(ff, gf) {
            continue;
        }
        let shared = ff
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|x| x.fins().any(|fin| fin.face == g))
            .map(scx_brep::Edge::id)
            .collect::<BTreeSet<_>>();
        if shared.len() == 1 {
            out.push(e.id());
        }
    }
    out
}

/// `body` with its faces split on one surface made one (module docs); `None` where there are
/// none to merge.
pub(crate) fn unsplit(body: &Brep, open: &BTreeSet<FaceId>, cx: &Cx<'_>) -> Option<Brep> {
    let edges = splits(body, open);
    if edges.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let none = BTreeSet::new();
    let mut freed: BTreeSet<VertexId> = BTreeSet::new();
    let mut merged = false;
    for e in edges {
        let Some(ends) = draft.edge(e).map(scx_brep::Edge::ends) else {
            continue;
        };
        // A refused merge writes nothing: the pair stays split.
        if draft.merge_faces_across(e, &none, cx.doc).is_ok() {
            merged = true;
            freed.extend(ends);
        }
    }
    if !merged {
        return None;
    }
    for v in freed {
        if draft.vertex(v).is_some() {
            // A refused join writes nothing: the vertex stays.
            let _left = draft.join_edges_at_anew(v, cx.doc);
        }
    }
    draft.finish(cx.doc).ok().map(|(made, _)| made)
}
