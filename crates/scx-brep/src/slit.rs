// Written for solidcorex. Apache-2.0.
//! Taking a bare slit out of a face (rows `PF3770`, `PF3771`).
//!
//! A face may use an edge twice, once each way, with pcurves naming one place of its
//! surface: the face lies on both sides of the edge in space, and the edge is a cut into it
//! (scx-check's `Finding::Slit`). Where another face also uses the edge, that is a line the
//! body touches itself along, held by right. Where no other face does (the faces that met
//! the line were removed: a part leaving its neighbour lump, a union filling the faces a
//! wall stood on a floor with), the face runs on across the line and the edge bounds
//! nothing: [`Draft::take_out_slits`] takes it out, the points the face covers unchanged.
//!
//! A slit's two uses part the loop holding them in two runs: the run between them and the
//! rest. Where one run runs out and back alone (every edge in it used in it once each way: a
//! spur, or nothing), the loop keeps the other run and the out-and-back run becomes a loop
//! of its own (a contact edge the spur led to, still used by another face) or goes (empty).
//! A slit whose runs both enclose something (a cut joining a loop to a hole) is left: which
//! run is the outer one is not read from the uses alone, and the check names it.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;

use crate::draft::Draft;
use crate::id::{EdgeId, FaceId};
use crate::record::{EdgeShape, EdgeUse, LoopRecord, UseGeom};
use crate::tables::Tables;

/// Whether face `f` uses edge `e` twice, in opposite senses, with pcurves at one place of
/// its surface at the edge's middle: under half the surface's wrap apart along both
/// directions (its period, the width of a domain with two ends), so not a seam.
pub(crate) fn slit_in(t: &Tables, f: FaceId, e: EdgeId) -> bool {
    let (Some(face), Some(edge)) = (t.faces.get(f), t.edges.get(e)) else {
        return false;
    };
    let EdgeShape::Curve { interval, .. } = &edge.shape else {
        return false;
    };
    let s = 0.5 * (interval.min() + interval.max());
    let uses: Vec<_> = face
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .filter(|u| u.edge == e)
        .collect();
    let [a, b] = uses.as_slice() else {
        return false;
    };
    let (UseGeom::Pcurve { curve: ca, .. }, UseGeom::Pcurve { curve: cb, .. }) = (&a.geom, &b.geom)
    else {
        return false;
    };
    if a.sense == b.sense {
        return false;
    }
    let (pa, pb) = (ca.point(s), cb.point(s));
    let dom = face.surface.domain();
    let wrap = |p: ParamDomain| match p {
        ParamDomain::Periodic { period, .. } => period,
        ParamDomain::Bounded(x) => x.length(),
        _ => f64::INFINITY,
    };
    (pb.x - pa.x).abs() < 0.5 * wrap(dom.u) && (pb.y - pa.y).abs() < 0.5 * wrap(dom.v)
}

/// A face's `loops` with every edge of `slits` taken out (module docs), or `None` where one
/// of them cannot come out whole (no run between its uses runs out and back): the face is
/// then left as it is, all its slits with it, for the check to name. So an edge is never
/// removed while its face still uses it.
pub(crate) fn without(loops: &[LoopRecord], slits: &BTreeSet<EdgeId>) -> Option<Vec<LoopRecord>> {
    let mut loops = loops.to_vec();
    split_out(&mut loops, slits);
    let left = |e: EdgeId| loops.iter().flat_map(|l| &l.uses).any(|u| u.edge == e);
    (!slits.iter().any(|&e| left(e))).then_some(loops)
}

/// Takes the uses of the edges in `slits` out of `loops` where a run between them runs out
/// and back (module docs); a loop left empty goes, a run split off is appended. The order
/// of the loops kept is unchanged, so an outer loop stays first.
fn split_out(loops: &mut Vec<LoopRecord>, slits: &BTreeSet<EdgeId>) {
    let mut k = 0;
    while k < loops.len() {
        let Some(l) = loops.get_mut(k) else {
            break;
        };
        match split_one(&mut l.uses, slits) {
            Some(run) if !run.is_empty() => loops.push(LoopRecord::new(run)),
            Some(_) => {}
            None => k += 1,
        }
    }
    loops.retain(|l| !l.uses.is_empty());
}

/// Takes one slit out of the loop `uses` (cyclic): `None` where none could be; else the
/// out-and-back run it split off (empty where the two uses lay side by side).
fn split_one(uses: &mut Vec<EdgeUse>, slits: &BTreeSet<EdgeId>) -> Option<Vec<EdgeUse>> {
    for (i, a) in uses.iter().enumerate() {
        if !slits.contains(&a.edge) {
            continue;
        }
        let Some(j) = (i + 1..uses.len()).find(|&j| uses.get(j).is_some_and(|b| b.edge == a.edge))
        else {
            continue;
        };
        if uses.get(j).is_some_and(|b| b.sense == a.sense) {
            continue;
        }
        let inner: Vec<EdgeUse> = uses.get(i + 1..j)?.to_vec();
        let outer: Vec<EdgeUse> = uses
            .get(j + 1..)?
            .iter()
            .chain(uses.get(..i)?)
            .cloned()
            .collect();
        let (keep, run) = if out_and_back(&inner) {
            (outer, inner)
        } else if out_and_back(&outer) {
            (inner, outer)
        } else {
            continue;
        };
        *uses = keep;
        return Some(run);
    }
    None
}

/// Whether every edge in `run` is used in it once each way.
fn out_and_back(run: &[EdgeUse]) -> bool {
    let mut senses: BTreeMap<EdgeId, [usize; 2]> = BTreeMap::new();
    for u in run {
        let c = senses.entry(u.edge).or_default();
        let i = usize::from(u.sense == Sense::Forward);
        if let Some(n) = c.get_mut(i) {
            *n += 1;
        }
    }
    senses.values().all(|&[a, b]| a == 1 && b == 1)
}

impl Draft {
    /// Takes out of their face each edge of `edges` that one face alone uses, twice, as a
    /// slit (module docs), where the face's loops let all its slits go whole ([`without`]);
    /// such an edge is then removed. Returns the edges removed, in id order; their ends stay,
    /// for the caller's cleanup. A face is written only where its slits go.
    pub fn take_out_slits(&mut self, edges: impl IntoIterator<Item = EdgeId>) -> Vec<EdgeId> {
        let mut by_face: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
        for e in edges {
            let Some(adj) = self.tables().adjacency.get(e) else {
                continue;
            };
            if let [a, b] = adj.fins.as_slice()
                && a.face == b.face
                && slit_in(self.tables(), a.face, e)
            {
                by_face.entry(a.face).or_default().insert(e);
            }
        }
        let mut gone = Vec::new();
        for (f, slits) in by_face {
            let Some(rec) = self.tables().faces.get(f) else {
                continue;
            };
            let Some(loops) = without(&rec.loops, &slits) else {
                continue;
            };
            if let Some(face) = self.face_mut(f) {
                face.loops = loops;
                gone.extend(slits);
            }
        }
        gone.sort_unstable();
        for &e in &gone {
            self.remove_edge(e);
        }
        gone
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector2d::{Point2, Vec2};

    use super::*;

    /// A use of edge `e` (a stand-in pcurve: `without` reads ids and senses only).
    fn u(e: u32, forward: bool) -> EdgeUse {
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let sense = if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        EdgeUse::new(EdgeId::from_raw(e), sense, geom)
    }

    fn ids(loops: &[LoopRecord]) -> Vec<Vec<(u32, bool)>> {
        loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|x| (x.edge.raw(), x.sense == Sense::Forward))
                    .collect()
            })
            .collect()
    }

    fn slits(e: &[u32]) -> BTreeSet<EdgeId> {
        e.iter().map(|&e| EdgeId::from_raw(e)).collect()
    }

    /// A slit whose uses part a spur off the loop: the loop keeps the rest, the spur
    /// (`[t+, t-]`, a contact edge another face uses) becomes its own loop (PF3771).
    #[test]
    fn a_slit_leading_to_a_spur_leaves_the_spur_its_own_loop() {
        let l = LoopRecord::new(vec![
            u(1, true),
            u(2, true),
            u(9, true),
            u(3, true),
            u(3, false),
            u(9, false),
        ]);
        let got = without(&[l], &slits(&[9])).unwrap();
        assert_eq!(
            ids(&got),
            vec![vec![(1, true), (2, true)], vec![(3, true), (3, false)]]
        );
    }

    /// A slit whose two runs both enclose something (a cut from the loop to a hole) is not
    /// taken out, and with it every other slit of the face: no edge goes while the face still
    /// uses it (slit review of PF3770: the take-out once removed such an edge, its uses kept).
    #[test]
    fn a_slit_joining_two_runs_that_enclose_stays_and_keeps_the_face_whole() {
        let l = LoopRecord::new(vec![
            u(1, true),
            u(9, true),
            u(2, true),
            u(4, true),
            u(9, false),
            u(3, true),
            u(8, true),
            u(8, false),
        ]);
        assert!(without(std::slice::from_ref(&l), &slits(&[9])).is_none());
        // 8 alone would come out (side by side), but not while 9 stays
        assert!(without(std::slice::from_ref(&l), &slits(&[8, 9])).is_none());
        let got = without(&[l], &slits(&[8])).unwrap();
        assert_eq!(
            ids(&got),
            vec![vec![
                (1, true),
                (9, true),
                (2, true),
                (4, true),
                (9, false),
                (3, true)
            ]]
        );
    }
}
