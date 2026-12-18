// Written for solidcorex. Apache-2.0.
//! A cylinder face's seam taken off a smooth curve the Boolean cut it on (row PF5460, Brett's
//! `cylinder_intersect`; beyond the pin, which leaves the curve in two edges).
//!
//! A face that wraps its cylinder's axis keeps one seam edge, a ruling from a closed rim
//! about the axis to the face's other boundary. Where a cut takes the top of the wall away,
//! the seam's ruling ends wherever the cut's curve crosses it: a post cut across by a
//! cylinder whose lowest point lies on the post's seam line has its one smooth intersection
//! curve split there into two edges, the vertex holding only the seam and the two pieces.
//! The split is the surface's parameterisation, not a feature of the body (#2864): a pick on
//! the curve names half of it, and a round along it is two faces meeting across a cross edge.
//!
//! Such a seam is turned through an end of the curve its end split ([`turn_seam_through_fitting`],
//! the pieces joined at the vertex it left): a vertex the face's loop already has, so the
//! turn splits no other edge. Which faces, decided from the draft before the turn:
//!
//! - the face is on a cylinder and has one seam edge, a line, one of whose ends lies on a
//!   closed circle about the axis (the turn's rim) and the other at a vertex `v` held by the
//!   seam and exactly two other edges;
//! - those two edges lie between the face and one other face, and run on at `v` (their
//!   tangents there parallel within [`PARALLEL_ANGLE_RAD`]), so `v` is no corner of the body;
//! - the target is the far end of either piece, the one whose angle about the axis is
//!   nearer the seam (the lower vertex id on a tie).
//!
//! The turn proves that the turned seam crosses no other edge of the face (every edge's hull
//! of angles clear of the new ruling, an edge ending at the target strictly monotone in angle
//! next to it), and the join that the pieces are one curve. Where no vertex of the loop takes
//! the seam (the turned ruling would meet the curve again: Brett's own cut, whose curve's
//! angle peaks at 90 degrees below the top and comes back), the turn refuses and the face is
//! left as the build made it, its curve in two pieces: the valid split is kept (row PF5460's
//! review, t2 12-18). That is the only route; nothing else is tried after the refusal.
//! Geometry and the other edges' ids are kept; the join records the absorbed piece
//! ([`scx_brep::EdgeJoin`]) for the result's changes.

use scx_brep::seam::turn_seam_through_fitting;
use scx_brep::{Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::imprint::Imprint;

/// One face's seam to turn: the face and the vertex it is turned through.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Plan {
    face: FaceId,
    to: VertexId,
}

/// Turns, in `m`'s draft, each cylinder face's seam that ends on a smooth curve (module docs)
/// through an end of that curve, the curve's pieces joined. Returns the faces turned.
pub(super) fn turn_off_curves(
    m: &mut Imprint,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Vec<FaceId> {
    let plans: Vec<Plan> = m
        .draft
        .faces()
        .map(scx_brep::Face::id)
        .filter_map(|f| plan(m, f))
        .collect();
    let mut turned = Vec::new();
    for p in plans {
        // Declared (honesty rule): a turn or join refused leaves the face as the build made
        // it, its curve in two pieces; the draft is unchanged by a refused turn.
        if turn_seam_through_fitting(&mut m.draft, p.face, p.to, true, &doc, budget, stop).is_ok() {
            turned.push(p.face);
        }
    }
    turned
}

/// The turn for face `f`, where its seam ends on a smooth curve (module docs).
fn plan(m: &Imprint, f: FaceId) -> Option<Plan> {
    let d = &m.draft;
    let face = d.face(f)?;
    let Surface::Cylinder(cyl) = face.surface() else {
        return None;
    };
    let frame = cyl.frame();
    let uses: Vec<EdgeId> = face
        .record()
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let held = |e: EdgeId| uses.iter().filter(|&&x| x == e).count();
    let mut seams = uses.iter().copied().filter(|&e| held(e) == 2);
    let seam = seams.next()?;
    if seams.any(|e| e != seam) {
        return None;
    }
    let s = d.edge(seam)?;
    let sg = s.geometry();
    if !matches!(
        &sg.shape,
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return None;
    }
    let at = |v: VertexId| -> Vec<EdgeId> {
        d.edges()
            .filter(|e| e.geometry().ends.contains(&v))
            .map(scx_brep::Edge::id)
            .collect()
    };
    let axis: Vec3 = frame.z().into();
    let origin = frame.origin();
    // A closed circle about the axis: the rim a seam end may lie on.
    let rim = |e: EdgeId| {
        d.edge(e).is_some_and(|x| {
            let g = x.geometry();
            g.ends[0] == g.ends[1]
                && matches!(&g.shape, EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if c.frame().z().as_vec().cross(axis).length() <= PARALLEL_ANGLE_RAD)
        })
    };
    let [a, b] = sg.ends;
    let (v, other) = if at(a).iter().any(|&e| rim(e)) {
        (b, a)
    } else if at(b).iter().any(|&e| rim(e)) {
        (a, b)
    } else {
        return None;
    };
    if v == other {
        return None;
    }
    let pieces: Vec<EdgeId> = at(v).into_iter().filter(|&e| e != seam).collect();
    let &[p, q] = pieces.as_slice() else {
        return None;
    };
    let faces_of = |e: EdgeId| -> Option<Vec<FaceId>> {
        let mut on: Vec<FaceId> = d.edge(e)?.fins().map(|x| x.face).collect();
        on.sort_unstable();
        Some(on)
    };
    let (fp, fq) = (faces_of(p)?, faces_of(q)?);
    if fp != fq || fp.len() != 2 || !fp.contains(&f) {
        return None;
    }
    // The pieces' tangents at `v`, and their far ends.
    let end = |e: EdgeId| -> Option<(Vec3, VertexId)> {
        let g = d.edge(e)?.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return None;
        };
        let (t, side, far) = if g.ends[0] == v {
            (interval.min(), Approach::Above, g.ends[1])
        } else {
            (interval.max(), Approach::Below, g.ends[0])
        };
        let tangent: Vec3 = curve.jet::<1>(t, side).d[0].normalized()?.into();
        Some((tangent, far))
    };
    let ((tp, wp), (tq, wq)) = (end(p)?, end(q)?);
    if tp.cross(tq).length() > fmath::sin(PARALLEL_ANGLE_RAD) || wp == v || wq == v {
        return None;
    }
    // The far end nearer the seam's line in angle about the axis.
    let x: Vec3 = frame.x().into();
    let y: Vec3 = frame.y().into();
    let angle = |w: VertexId| -> Option<f64> {
        let r: Point3 = d.vertex(w)?.point();
        let u = r - origin;
        let t = fmath::atan2(u.dot(y), u.dot(x)).abs();
        Some(t)
    };
    let (ap, aq) = (angle(wp)?, angle(wq)?);
    let to = if ap < aq || (ap == aq && wp < wq) {
        wp
    } else {
        wq
    };
    Some(Plan { face: f, to })
}
