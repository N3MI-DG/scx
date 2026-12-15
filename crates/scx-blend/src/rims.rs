// Written for solidcorex. Apache-2.0.
//! The rims of a face a concave chamfer fills over whole (row `PF4500`; the pin's
//! `concave_blend_rims_of_face`, `fillet_solver::p5::rails_fit`, #24779).
//!
//! A concave chamfer whose rail is nowhere on its face (the face narrower than the chamfer
//! everywhere: a slot's floor beside the wall it is chamfered to, its far side the body's
//! outline) fills the void over the whole face, and each wall past the face's rims, continued
//! into the void, trims it there. The pin takes that fill only where every other edge of the
//! face is a rim: manifold, not concave, and between the face and one other face (its wall).
//! A round's ball over the consumed face is not this construction, and nor is a chamfer that
//! takes material off. Where the face has no such rims, the pin judges the rail off its face
//! (`!on_face`) and the overflow is refused by its class.
//!
//! Topology and the edges' convexity only: no sampling.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::Section;

use crate::plan::{Character, character};
use crate::{Bend, InsertError, PlanError};

/// Each rim of `face` with its wall, where a chamfer (`section`) of the concave (`bend`) edge
/// `chamfered`, of size `size`, fills over the whole face (module docs); `None` for a round, a
/// convex chamfer, a face with another concave edge or an edge not between it and one other
/// face, or a face with no other edge. An edge whose convexity does not read is taken as not
/// a rim.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn rims_of_face(
    body: &Brep,
    face: FaceId,
    chamfered: EdgeId,
    (section, bend, size): (Section, Bend, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(EdgeId, FaceId)>>, InsertError> {
    if section != Section::Chord || bend != Bend::Concave {
        return Ok(None);
    }
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let mut edges: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
    edges.sort_unstable();
    edges.dedup();
    let mut walls: Vec<(EdgeId, FaceId)> = Vec::new();
    for rim in edges.into_iter().filter(|e| *e != chamfered) {
        let Some(x) = body.edge(rim) else {
            return Ok(None);
        };
        let faces: Vec<FaceId> = x.fins().map(|fin| fin.face).collect();
        let wall = match faces.as_slice() {
            [a, b] if *a == face && *b != face => *b,
            [a, b] if *b == face && *a != face => *a,
            _ => return Ok(None),
        };
        budget.charge(1)?;
        match character(body, rim, size, budget, stop) {
            Ok(Character::Sharp(Bend::Concave)) => return Ok(None),
            Ok(_) => {}
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        }
        if !walls.contains(&(rim, wall)) {
            walls.push((rim, wall));
        }
    }
    Ok((!walls.is_empty()).then_some(walls))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    /// `pts` in the plane z = 0 run up to z = 10.
    fn prism(pts: &[[f64; 2]]) -> Brep {
        let doc = Document::default();
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        made::extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            &doc,
        )
        .unwrap()
        .body
    }

    /// The edge whose middle is `q`.
    fn edge_at(b: &Brep, q: Point3) -> EdgeId {
        b.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap_or_else(|| panic!("no edge at {q:?}"))
            .id()
    }

    /// The face of `e` whose other edges hold `q` at a middle.
    fn face_of(b: &Brep, e: EdgeId, q: Point3) -> FaceId {
        let other = edge_at(b, q);
        b.edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|f| b.face(*f).unwrap().uses().any(|u| u.record().edge == other))
            .unwrap()
    }

    fn rims(
        b: &Brep,
        face: FaceId,
        e: EdgeId,
        ask: (Section, Bend),
    ) -> Option<Vec<(EdgeId, FaceId)>> {
        rims_of_face(
            b,
            face,
            e,
            (ask.0, ask.1, 1.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// An L block's step (`y` 0..20 at `x` 10, `x` 10..20 at `y` 5): the inside edge at
    /// `(10, 5)` is concave, the step's other three edges convex rims, each with its wall.
    /// A round of that edge, or a chamfer read as convex, takes no rims.
    #[test]
    fn a_step_beside_its_wall_has_three_rims() {
        let b = prism(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 5.0],
            [10.0, 5.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]);
        let e = edge_at(&b, Point3::new(10.0, 5.0, 5.0));
        let step = face_of(&b, e, Point3::new(20.0, 5.0, 5.0));
        let got = rims(&b, step, e, (Section::Chord, Bend::Concave)).unwrap();
        assert_eq!(got.len(), 3, "{got:?}");
        assert!(got.iter().all(|(r, w)| *r != e && *w != step));
        assert!(rims(&b, step, e, (Section::Circle, Bend::Concave)).is_none());
        assert!(rims(&b, step, e, (Section::Chord, Bend::Convex)).is_none());
    }

    /// A slot's floor (`x` 10..20 at `y` 5) between two walls: chamfering one of its concave
    /// edges, the other is concave too, so the floor has no rims (the pin's overflow).
    #[test]
    fn a_slot_floor_between_two_walls_has_none() {
        let b = prism(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [20.0, 10.0],
            [20.0, 5.0],
            [10.0, 5.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ]);
        let e = edge_at(&b, Point3::new(10.0, 5.0, 5.0));
        let floor = face_of(&b, e, Point3::new(20.0, 5.0, 5.0));
        assert!(rims(&b, floor, e, (Section::Chord, Bend::Concave)).is_none());
    }
}
