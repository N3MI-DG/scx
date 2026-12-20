// Written for solidcorex. Apache-2.0.
//! First-round parts across consecutive display requests. Recheck the
//! wireframe and run the ordinary closure and repair passes every time.

use super::{Part, Parts};
use crate::curved::{Lines, Points, Rules};
use crate::face::flipped;
use crate::{EdgePolyline, Mesh, TessSpec};
use scx_brep::Brep;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use std::sync::Arc;

/// Optional cache for [`crate::display_mesh_cached`]. A clone shares
/// one immutable snapshot. Updating either copy leaves the other alone.
/// Only successful first-round plane and cylinder parts are retained.
/// Requests with a minimum angle or a size field always run from scratch.
#[derive(Clone, Debug, Default)]
pub struct DisplayCache {
    last: Option<Arc<Snapshot>>,
    reused: usize,
}

#[derive(Debug)]
struct Snapshot {
    body: Brep,
    spec: TessSpec,
    most: f64,
    positions: Vec<Point3>,
    edges: Vec<EdgePolyline>,
    params: Vec<Vec<f64>>,
    parts: Vec<Option<Part>>,
}

impl DisplayCache {
    /// Number of faces put back in the last call's first round, before
    /// checking how they meet. An edge cut may require another round.
    #[must_use]
    pub const fn reused_faces(&self) -> usize {
        self.reused
    }

    pub(crate) fn begin(
        &mut self,
        body: &Brep,
        spec: &TessSpec,
        most: f64,
        mesh: &Mesh,
        lines: &Lines<'_>,
        parts: &mut Parts,
    ) {
        self.reused = 0;
        let Some(old) = self.last.take() else { return };
        if old.spec != *spec || old.body.resolution() != body.resolution() {
            return;
        }
        // A changed edge can shift the indices of every later sample.
        // Match a whole line at once, including its curve parameters.
        // A common point must keep one image and the numbering must
        // preserve order, as it does between rounds in Parts::keep.
        let mut stable = vec![false; body.edge_slots()];
        let mut moved = vec![None; old.positions.len()];
        for (i, line) in mesh.edges.iter().enumerate() {
            let Some(before) = old.edges.get(i) else {
                continue;
            };
            if before.edge != line.edge
                || before.chord != line.chord
                || before.points.len() != line.points.len()
                || old.params.get(i) != lines.params.get(i)
            {
                continue;
            }
            let pairs = before.points.iter().zip(&line.points);
            if !pairs.clone().all(|(&x, &y)| {
                old.positions
                    .get(x as usize)
                    .zip(mesh.positions.get(y as usize))
                    .is_some_and(|(a, b)| {
                        a.to_array().map(f64::to_bits) == b.to_array().map(f64::to_bits)
                    })
            }) {
                continue;
            }
            for (&x, &y) in pairs {
                let Some(slot) = moved.get_mut(x as usize) else {
                    return;
                };
                if slot.replace(y).is_some_and(|was| was != y) {
                    return;
                }
            }
            if let Some(s) = stable.get_mut(line.edge.index()) {
                *s = true;
            }
        }
        let mut prev = None;
        for &idx in moved.iter().flatten() {
            if prev.replace(idx).is_some_and(|p| p >= idx) {
                return;
            }
        }
        let Ok(wire) = u32::try_from(mesh.positions.len()) else {
            return;
        };
        parts.kept.resize_with(body.face_slots(), || None);
        for f in body.faces() {
            let i = f.id().index();
            let Some(part) = old.parts.get(i).and_then(Option::as_ref) else {
                continue;
            };
            let Some(prior) = old.body.face(f.id()) else {
                continue;
            };
            if !f.same_content(prior) || flipped(f) != flipped(prior) {
                continue;
            }
            // The body extent can change even on a bore drag. A cylinder
            // has constant bend, so one cap covers its entire chart. A
            // different spacing needs the same structured split decisions.
            // Other lattices also read the spacing in their chart scale.
            if let Surface::Cylinder(_) = f.surface()
                && old.most != most
            {
                let Some(rules) = Rules::of(f.surface(), spec) else {
                    continue;
                };
                let step = |limit| rules.clone().with_most(limit).spacing([0.0; 2]);
                let now = step(most);
                if step(old.most) != now
                    && !part
                        .notes
                        .spacing
                        .zip(now)
                        .is_some_and(|(span, e)| span.accepts(e))
                {
                    continue;
                }
            }
            if f.uses().zip(prior.uses()).all(|(a, b)| {
                let e = a.edge();
                e.id() == b.edge().id()
                    && stable.get(e.id().index()) == Some(&true)
                    && e.same_content(b.edge())
            }) && let Some(slot) = parts.kept.get_mut(i)
            {
                let mut part = part.clone();
                let from = part.from;
                if !part.renumber(|idx| {
                    if idx >= from {
                        (idx - from).checked_add(wire)
                    } else {
                        moved.get(idx as usize).copied().flatten()
                    }
                }) {
                    continue;
                }
                part.from = wire;
                *slot = Some(part);
                self.reused += 1;
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn finish(
        &mut self,
        body: &Brep,
        spec: &TessSpec,
        most: f64,
        wire: usize,
        mesh: &Mesh,
        lines: &Lines<'_>,
        points: &Points,
        parts: &Parts,
    ) {
        // Quality refinement can change later decisions even if the
        // samples around a face agree. Do not retain such a round.
        if spec.min_angle().is_some() || spec.size_field().is_some() {
            return;
        }
        let mut saved = Vec::new();
        saved.resize_with(body.face_slots(), || None);
        for m in &parts.made {
            if m.notes.made.is_err()
                || m.notes.unresolved != 0
                || m.end.unresolved != 0
                || m.end.splits != m.at.splits
                || m.end.stations != m.at.stations
                || m.at.flat != m.end.flat
            {
                continue;
            }
            if let Some(face) = body.face(m.face)
                && matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_))
                && let Some(slot) = saved.get_mut(m.face.index())
            {
                *slot = Part::of(m.clone(), mesh, points);
            }
        }
        self.last = Some(Arc::new(Snapshot {
            body: body.clone(),
            spec: spec.clone(),
            most,
            positions: mesh.positions.iter().take(wire).copied().collect(),
            edges: mesh.edges.clone(),
            params: lines.params.to_vec(),
            parts: saved,
        }));
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use crate::{display_mesh, display_mesh_cached};
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{block, cylinder};

    #[test]
    fn cached_first_round_matches_a_fresh_display() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let spec = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let shaft = |h| cylinder(&Frame::WORLD, mm(5.), mm(h), &doc).unwrap().body;
        let mut cache = DisplayCache::default();
        let stop = Stop::new();
        let check = |cache: &mut DisplayCache, b: &Brep, s: &TessSpec| {
            let full = display_mesh(b, s, &mut Budget::unlimited(), &stop).unwrap();
            let kept = display_mesh_cached(b, s, cache, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(kept, full);
            cache.reused_faces()
        };
        let a = shaft(6.);
        assert_eq!(check(&mut cache, &a, &spec), 0);
        let mut fork = cache.clone();
        let b = shaft(8.);
        assert_eq!(check(&mut cache, &b, &spec), 1);
        assert_eq!(check(&mut fork, &a, &spec), 3);
        let finer = TessSpec::new(mm(0.005), doc.resolution()).unwrap();
        assert_eq!(check(&mut cache, &b, &finer), 0);
        let other = block(&Frame::WORLD, [mm(10.); 3], &doc).unwrap().body;
        assert_eq!(check(&mut cache, &other, &finer), 0);
        let shaped = spec.clone().with_min_angle(0.35).unwrap();
        assert_eq!(check(&mut fork, &a, &shaped), 0);
        assert_eq!(check(&mut fork, &a, &shaped), 0);
        let cancelled = Stop::new();
        cancelled.set();
        assert!(
            display_mesh_cached(&a, &spec, &mut cache, &mut Budget::unlimited(), &cancelled)
                .is_err()
        );
        assert_eq!(check(&mut cache, &other, &finer), 6);
    }

    #[test]
    fn cylinder_spacing_and_budget_follow_the_current_display() {
        use scx_num::{frame::Sense, vector2d::Point2};
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};

        let doc = Document::default();
        let mm = Length::from_mm;
        let plate = |width: f64, drag: f64| {
            let pt = Point2::new;
            let [a, b, c, d] = [pt(0., 0.), pt(width, 0.), pt(width, 60.), pt(0., 60.)];
            let outer = [(a, b), (b, c), (c, d), (d, a)]
                .into_iter()
                .map(|(p, q)| Segment::line(p, q))
                .collect();
            let holes = (0..25)
                .map(|i| {
                    let x = 10. + 20. * f64::from(i % 5);
                    let y = 6. + 12. * f64::from(i / 5);
                    let by = if i == 0 { drag } else { 0. };
                    vec![Segment::circle(
                        pt(x - 0.2 * by, y - 0.1 * by),
                        2.,
                        Sense::Reversed,
                    )]
                })
                .collect();
            let section = Region::new(outer, holes, doc.resolution()).unwrap();
            extrude(&section, &Frame::WORLD, Span::new(mm(0.), mm(10.)), &doc)
                .unwrap()
                .body
        };
        let stop = Stop::new();
        let fine = TessSpec::new(mm(0.01), doc.resolution()).unwrap();
        let coarse = TessSpec::new(mm(0.05), doc.resolution())
            .unwrap()
            .with_angle(0.35)
            .unwrap();
        for spec in [&fine, &coarse] {
            let mut cache = DisplayCache::default();
            for (width, drag) in [
                (100., 0.),
                (120., 0.),
                (102.895, 0.),
                (102.895, 1.),
                (102.895, 2.),
            ] {
                let body = plate(width, drag);
                let mut fresh = Budget::unlimited();
                let expected = display_mesh(&body, spec, &mut fresh, &stop).unwrap();
                for repeated in [false, true] {
                    let mut budget = Budget::new(fresh.used());
                    let actual =
                        display_mesh_cached(&body, spec, &mut cache, &mut budget, &stop).unwrap();
                    assert!(
                        actual == expected,
                        "width {width}, drag {drag}, repeated {repeated}"
                    );
                    assert_eq!(budget.used(), fresh.used());
                    if repeated || drag > 0. {
                        assert!(cache.reused_faces() >= 24);
                    }
                }
            }
            let body = plate(102.895, 2.);
            let mut full = Budget::unlimited();
            display_mesh(&body, spec, &mut full, &stop).unwrap();
            for limit in [full.used() * 9 / 10, full.used() - 1] {
                let mut fresh = Budget::new(limit);
                let mut warm = Budget::new(limit);
                let expected = display_mesh(&body, spec, &mut fresh, &stop).unwrap_err();
                let err =
                    display_mesh_cached(&body, spec, &mut cache, &mut warm, &stop).unwrap_err();
                assert_eq!(err, expected);
                assert_eq!(warm.used(), fresh.used());
            }
        }
    }
}
