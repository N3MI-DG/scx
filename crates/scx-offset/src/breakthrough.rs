// Written for solidcorex. Apache-2.0.
//! A pocket or cavity grown until it breaks out through a wall it shares no edge with (the
//! pin's `offset_executive/breakthrough.rs`, #32905, row PF4854): the wall opens, as the
//! Boolean cut by the grown hole does, never left closed with the moved face standing out of
//! the solid.
//!
//! **The pin's route.** A local operation is stitched unmerged. Where a moved face crosses
//! the inside of a face that is not its edge neighbour (`moved_breaks_through_non_neighbour`,
//! read on the built offset), the pin merges the offset's faces into one arrangement and keeps
//! the regions whose winding number is positive (`material_regions_by_winding`).
//!
//! **Here.** The same reading decides the route: the gate's crossing of a moved face with a
//! face that shares no edge with it, every asked face moved into the material (a hole grown)
//! by one distance, and some asked face not a plane (planes are the winding route of
//! `crate::planar`). scx has no merge of one self-crossing body; the winding number is
//! written as a Boolean instead. The offset `S` keeps the body's faces with the asked ones
//! moved and their neighbours run to them, so as chains `S = ∂F − ∂V'`, where `F` is the
//! body with the hole filled (its neighbours closed over it) and `V'` the hole's own solid
//! with the same faces moved (its lids on the neighbours run to them, as in `S`). So
//! `W(S) = [F] − [V']`, and the regions of positive winding are `F − V'`:
//! - a cavity (the asked faces are one void's whole shell): `F` is the solid without that
//!   cavity and `V` the cavity turned solid ([`crate::by_shell`]'s pieces);
//! - a pocket open through its neighbours: `F` is the body with the asked faces deleted, the
//!   neighbours closing the gap (`scx_local::delete_faces`), and `V = F − body`.
//!
//! `V` is offset by the opposite distance (it grows) and `F − V'` is the result. A hole that
//! cannot be filled (the deletion refuses) keeps the gate's refusal.
//!
//! perf: the route runs only on a move the gate refused; it is a deletion, two Booleans and
//! the hole's own offset (measured in the PF4854 hand-back).

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Entity, FaceId, Origin};
use scx_num::units::Length;
use scx_planar::{LoopId, PlanarError, Region};
use scx_surface::Surface;

use crate::by_shell::{cavities, cavity_solid, outer};
use crate::error::{OffsetError, OffsetUnsupported};
use crate::join::{Join, Offset, offset_faces_by};
use crate::shell::{offset_origins, operands_as, solid_boolean};

/// The faces that share an edge with `face` in `body`, `face` among them (the pin's
/// `moved_adjacent`).
fn beside(body: &Brep, face: FaceId) -> BTreeSet<FaceId> {
    let mut near = BTreeSet::from([face]);
    if let Some(f) = body.face(face) {
        for u in f.record().loops.iter().flat_map(|l| &l.uses) {
            if let Some(e) = body.edge(u.edge) {
                near.extend(e.fins().map(|fin| fin.face));
            }
        }
    }
    near
}

/// The one distance of `asks` when every face is moved into the material by it.
fn one_inward(asks: &[(FaceId, Length)]) -> Option<f64> {
    let d = asks.first()?.1.mm();
    (d.is_finite() && d < 0.0 && asks.iter().all(|&(_, x)| x.mm().to_bits() == d.to_bits()))
        .then_some(d)
}

/// The gate checks a plane face's loops before it asks pairs of faces. Where the
/// rim of a hole crosses the outer rim, the refusal therefore names the plane
/// alone. Read the proved crossing on it: [`crate::join::plane_loops`] emits one
/// segment per use, in order, and the region names them before any reversal.
/// The walls across those two uses meet at the crossing.
fn across_rims(done: &Done<Offset>, f: FaceId) -> Option<[FaceId; 2]> {
    let face = done.body.face(f)?;
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let fr = pl.frame();
    let mut loops =
        crate::join::plane_loops(face, fr.origin(), fr.x().as_vec(), fr.y().as_vec())?.into_iter();
    let Err(PlanarError::Crossing { a, b }) =
        Region::new(loops.next()?, loops.collect(), done.body.resolution())
    else {
        return None;
    };
    let (LoopId::Outer, LoopId::Hole(i)) = (a.in_loop, b.in_loop) else {
        return None;
    };
    let wall = |k: usize, j: usize| {
        let u = face.record().loops.get(k)?.uses.get(j)?;
        let edge = done.body.edge(u.edge)?;
        if edge.fins().len() != 2 {
            return None;
        }
        let other = edge.fins().find(|fin| fin.face != f)?.face;
        match offset_origins(&done.changes, Entity::Face(other)).as_slice() {
            [Origin::Offset(Entity::Face(id))] => Some(*id),
            _ => None,
        }
    };
    Some([wall(0, a.segment)?, wall(i + 1, b.segment)?])
}

/// Whether `refused` is the gate's crossing of an asked face with a face that shares no edge
/// with it (the pin's `detect_breakthrough` on the stitched offset).
fn breaks_through(
    body: &Brep,
    asked: &BTreeSet<FaceId>,
    done: &Done<Offset>,
    refused: &OffsetError,
) -> bool {
    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces }) = refused else {
        return false;
    };
    let [a, b] = match faces[..] {
        [a, b] => [a, b],
        [f] => {
            let Some([outer, hole]) = across_rims(done, f) else {
                return false;
            };
            return asked.contains(&hole)
                && !asked.contains(&outer)
                && body.face(outer).is_some()
                && !beside(body, hole).contains(&outer);
        }
        _ => return false,
    };
    (asked.contains(&a) && !beside(body, a).contains(&b))
        || (asked.contains(&b) && !beside(body, b).contains(&a))
}

/// The offset of `asks` on `body` read by winding number where the gate refused it as
/// `refused` and the move breaks through a face it shares no edge with (module docs); `None`
/// where the route does not apply, and the gate's refusal stands.
///
/// # Errors
///
/// The refusals of the hole's offset and of the Booleans, once the route is taken.
pub(crate) fn opened(
    body: &Brep,
    asks: &[(FaceId, Length)],
    done: &Done<Offset>,
    refused: &OffsetError,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(d) = one_inward(asks) else {
        return Ok(None);
    };
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let curved = asked.iter().any(|&f| {
        body.face(f)
            .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)))
    });
    if !curved || !breaks_through(body, &asked, done, refused) {
        return Ok(None);
    }
    let out = Length::from_mm(-d);
    if let Some(c) = cavities(body).into_iter().find(|c| c.faces == asked) {
        let (filled, cut) = outer(body, core::slice::from_ref(&c), cx)?;
        let room = cavity_solid(body, &c, cx)?;
        let every: Vec<(FaceId, Length)> = room.faces().map(|f| (f.id(), out)).collect();
        let grown = offset_faces_by(&room, &every, Join::Extend, cx)?;
        let report: Report<Offset> = grown.report.kind();
        let made = grown.changes;
        return less(
            &filled,
            cut,
            &grown.body,
            report,
            |x| offset_origins(&made, x),
            cx,
        )
        .map(Some);
    }
    let picks: Vec<FaceId> = asked.iter().copied().collect();
    // A pocket its neighbours cannot close over is not read here: the gate's refusal stands.
    let Ok(filled) = scx_local::delete_faces(body, &picks, cx) else {
        return Ok(None);
    };
    let hole =
        solid_boolean(&filled.body, body, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    let moved: Vec<(FaceId, Length)> = hole
        .body
        .faces()
        .filter(|f| {
            of_body(&hole.changes, Entity::Face(f.id()))
                .is_some_and(|e| matches!(e, Entity::Face(a) if asked.contains(&a)))
        })
        .map(|f| (f.id(), out))
        .collect();
    if moved.is_empty() {
        return Ok(None);
    }
    let grown = offset_faces_by(&hole.body, &moved, Join::Extend, cx)?;
    let report: Report<Offset> = filled
        .report
        .kind()
        .then(hole.report.kind())
        .then(grown.report.kind());
    let (made, cut) = (grown.changes, hole.changes);
    less(
        &filled.body,
        filled.changes,
        &grown.body,
        report,
        |x| {
            offset_origins(&made, x)
                .into_iter()
                .map(|o| match o {
                    Origin::Offset(v) => of_body(&cut, v).map_or(Origin::Free, Origin::Offset),
                    _ => Origin::Free,
                })
                .collect()
        },
        cx,
    )
    .map(Some)
}

/// The body's entity the hole's entity `v` came from (operand 1 of `F − body`).
fn of_body(hole: &Changes, v: Entity) -> Option<Entity> {
    let origins = match v {
        Entity::Face(f) => hole.faces.origins(f),
        Entity::Edge(e) => hole.edges.origins(e),
        Entity::Vertex(p) => hole.vertices.origins(p),
        Entity::Region(_) | Entity::Shell(_) => None,
    }?;
    origins.iter().find_map(|&o| match o {
        Origin::Operand(op, e) if op.raw() == 1 => Some(e),
        _ => None,
    })
}

/// `filled − grown`, its changes against the body (`cut`: the body to `filled`), the grown
/// hole's entities named by `as_own`.
fn less(
    filled: &Brep,
    cut: Changes,
    grown: &Brep,
    report: Report<Offset>,
    as_own: impl Fn(Entity) -> Vec<Origin>,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let done =
        solid_boolean(filled, grown, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    if done.body.faces().len() == 0 {
        return Err(OffsetError::NoSolid);
    }
    let report = report.then(done.report.kind());
    let changes = cut.then(operands_as(done.changes, as_own), &done.body, |o| o);
    Ok(Done::new(done.body, changes, report))
}
