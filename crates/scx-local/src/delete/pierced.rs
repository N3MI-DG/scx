// Written for solidcorex. Apache-2.0.
//! A deleted wall whose rails are whole hole loops, pierced by a hole (a
//! bore a cross hole runs through). The sibling of [`super::mouths`], where the deleted face is
//! a rim round between a side and a plane.
//!
//! **The gap's cycles.** Each is either a *whole loop* of one neighbour, an inner loop whose
//! face, run on over it, covers it (the bore's rims on the top and the bottom), or a *mouth*:
//! one run of a neighbour's loop from a vertex round to it again, where the pierced hole's wall
//! comes out through the deleted face. The mouths come in one pair, on two faces of one surface
//! (the cross hole's wall on either side of the bore), each run standing between that face's
//! seam uses, the vertex it starts and ends at on the seam.
//!
//! **The closure.** Each whole loop is dropped: its face runs on over it. The hole's wall runs
//! on through the gap between its mouths: the first face's mouth gives way to the seam carried
//! across the gap, the second face's mouth edges, and the seam back. Those edges stay, shared by
//! the two faces, so the first face uses each against the way the second does, both read the way
//! out ([`Bound`]); the heal makes the two one face.
//!
//! **The reach** (`PT39`). The two faces of the hole's wall are one surface, so any split of the
//! gap between their mouths closes it, as a ring's two supports on one surface do
//! ([`crate::reach`]): where a face has a reach, the two together must cover the longest gap
//! along a ruling ([`longest_gap`]). The dropped loops grow nothing and meet any reach.
//!
//! **What is decided, not tried**, before the plan is touched. The cycles' kinds are read off the
//! gap. The two mouths are then shown to be the two ends of one tube:
//! - each goes once round the axis, by the change of `u` along its pcurves, which are
//!   continuous on the turn unrolled ([`round`]), and the two go opposite ways, read the way out;
//! - each stands between the two uses of its own face's seam, and both seams run along one
//!   ruling: every point of each, so both its ends, and in the order first seam, gap, second
//!   seam. The first face's whole seam becomes the line of that ruling.
//!
//! Anything else leaves the gap to the routes after this one.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeUse, FaceId, FaceRecord, UseGeom, VertexId};
use scx_curve::{Curve, Line};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_surface::{Cylinder, Surface};

use super::{
    Bound, Ins, Plan, Reach, bound_use, gap_box, loop_cover, nth, on_axis, one_surface,
    out_reversed, span, whole_loop,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// A mouth: a run of one face's loop from a vertex on the face's seam round to it again.
struct Mouth {
    face: FaceId,
    lp: usize,
    /// The run, read the way out.
    run: Vec<Bound>,
    /// The vertex the run starts and ends at.
    at: VertexId,
    /// The seam, and its other end.
    seam: EdgeId,
    end: VertexId,
}

/// The cycle `c` as a mouth: one run of its face's loop, starting and ending at one vertex,
/// between the two uses of one edge along a ruling of the face's cylinder; `None` where it is
/// not.
fn mouth(work: &Work<'_, '_>, c: &[Bound]) -> Result<Option<Mouth>, LocalError> {
    let body = work.body;
    let b = *nth(c, 0)?;
    if !c.iter().all(|x| x.face == b.face && x.lp == b.lp) {
        return Ok(None);
    }
    let rec = body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?
        .record();
    let uses = &rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?.uses;
    let n = uses.len();
    let taken: BTreeSet<usize> = c.iter().map(|x| x.pos).collect();
    let starts: Vec<usize> = taken
        .iter()
        .copied()
        .filter(|p| !taken.contains(&((p + n - 1) % n)))
        .collect();
    // One run, in the loop's order from `start` to `last`.
    let [start] = starts[..] else {
        return Ok(None);
    };
    let last = (start + taken.len() - 1) % n;
    let (Some(before), Some(after)) = (uses.get((start + n - 1) % n), uses.get((last + 1) % n))
    else {
        return Ok(None);
    };
    if before.edge != after.edge || before.sense == after.sense {
        return Ok(None);
    }
    // The run read the way out, which is against the loop on a face with its material in front.
    let head = if out_reversed(body, b.face)? {
        last
    } else {
        start
    };
    let mut run = c.to_vec();
    run.rotate_left(c.iter().position(|x| x.pos == head).unwrap_or(0));
    let at = nth(&run, 0)?.from;
    if run.last().ok_or(LocalDefect::Boundary)?.to != at {
        return Ok(None);
    }
    let seam = body
        .edge(before.edge)
        .ok_or_else(|| absent(before.edge.into()))?;
    let end = match seam.ends() {
        [a, b] if a == at && b != at => b,
        [a, b] if b == at && a != at => a,
        _ => return Ok(None),
    };
    // Along a ruling: `u`, an arc's length round the cylinder, keeps still.
    for u in [before, after] {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(None);
        };
        let over = curve.enclose_over(interval.min(), interval.max());
        if span(over.x)?.length() > work.tol {
            return Ok(None);
        }
    }
    Ok(Some(Mouth {
        face: b.face,
        lp: b.lp,
        run,
        at,
        seam: before.edge,
        end,
    }))
}

/// Which way `run` goes round the axis of its face's cylinder `wall`, read the way out:
/// `Some(1.0)` once with `u`, `Some(-1.0)` once against it, `None` where it does not go once
/// round. A use's pcurve is continuous on the turn unrolled, over the whole edge, so its ends'
/// `u` say how far the edge goes whatever its speed; the run is closed, so the sum is a whole
/// number of turns but for rounding.
fn round(body: &Brep, run: &[Bound], wall: &Cylinder) -> Result<Option<f64>, LocalError> {
    let ParamDomain::Periodic { period, .. } = wall.domain().u else {
        return Ok(None);
    };
    let mut along = 0.0;
    for b in run {
        let EdgeUse { geom, sense, .. } = bound_use(body, b)?;
        if let UseGeom::Pcurve { curve, interval } = geom {
            let d = curve.point(interval.max()).x - curve.point(interval.min()).x;
            along += if sense == Sense::Forward { d } else { -d };
        }
    }
    let turns = along / period;
    Ok(((turns.abs() - 1.0).abs() < 0.25).then(|| turns.signum()))
}

/// An upper bound of the longest run of a ruling of `wall` between its mouths on the deleted
/// `faces`. Where they are one cylinder it is that cylinder's chord along the wall's axis,
/// longest on the ruling nearest its own axis (the wall's rulings stand off that axis by every
/// distance within the wall's radius of the two axes'). It is never more than the faces' box
/// along the axis, which alone bounds it over any other faces.
fn longest_gap(work: &Work<'_, '_>, faces: &[FaceId], wall: &Cylinder) -> Result<f64, LocalError> {
    let body = work.body;
    let (o, k) = (wall.frame().origin(), wall.frame().z().as_vec());
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &g in faces {
        for q in work.held.corners(&gap_box(body, work.held, g)?) {
            let h = (q - o).dot(k);
            (lo, hi) = (lo.min(h), hi.max(h));
        }
    }
    let boxed = hi - lo;
    let first = *nth(faces, 0)?;
    for &g in faces {
        if g != first && !one_surface(work, first, g)? {
            return Ok(boxed);
        }
    }
    let Some(Surface::Cylinder(bore)) = body.face(first).map(scx_brep::Face::surface) else {
        return Ok(boxed);
    };
    let n = k.cross(bore.frame().z().as_vec());
    let sin = n.length();
    let off = ((o - bore.frame().origin()).dot(n) / sin).abs();
    let (r, near) = (bore.radius().mm(), (off - wall.radius().mm()).max(0.0));
    let chord = 2.0 * (r * r - near * near).sqrt() / sin;
    Ok(if chord.is_finite() {
        chord.min(boxed)
    } else {
        boxed
    })
}

/// The closure of the [module](self), where the gap's `cycles` are its kinds; `None` where they
/// are not.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let mut whole: Vec<Bound> = Vec::new();
    let mut mouths: Vec<&[Bound]> = Vec::new();
    for c in cycles {
        if whole_loop(body, c) {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            // Only a loop its face covers when run on over it (an inner loop).
            if alone.is_bounded_region() != Some(false) {
                return Ok(None);
            }
            whole.push(b);
        } else {
            mouths.push(c);
        }
    }
    let [c0, c1] = mouths[..] else {
        return Ok(None);
    };
    let (Some(m0), Some(m1)) = (mouth(work, c0)?, mouth(work, c1)?) else {
        return Ok(None);
    };
    if m0.face == m1.face || !one_surface(work, m0.face, m1.face)? {
        return Ok(None);
    }
    let surface = |f: FaceId| body.face(f).map(|f| f.surface().clone());
    let (Some(Surface::Cylinder(wall)), Some(Surface::Cylinder(other))) =
        (surface(m0.face), surface(m1.face))
    else {
        return Ok(None);
    };
    // Each mouth once round, and the two opposite ways about one axis: the ends of one tube.
    let (Some(w0), Some(w1)) = (round(body, &m0.run, &wall)?, round(body, &m1.run, &other)?) else {
        return Ok(None);
    };
    let flipped = on_axis(wall.frame(), other.frame()) == Some(true);
    if (w0 == w1) != flipped {
        return Ok(None);
    }
    // The two seams on one ruling, the gap between them: both ends of each.
    let point = |v: VertexId| {
        body.vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| absent(v.into()))
    };
    let axis = wall.frame().z().as_vec();
    let on = [m0.end, m0.at, m1.at, m1.end];
    let mut heights = Vec::with_capacity(on.len());
    let foot = point(m0.end)?;
    for v in on {
        let d = point(v)? - foot;
        if d.cross(axis).length() > work.tol {
            return Ok(None);
        }
        heights.push(d.dot(axis));
    }
    if !(heights.is_sorted_by(|a, b| a < b) || heights.is_sorted_by(|a, b| a > b)) {
        return Ok(None);
    }
    let seam = m0.seam;
    let ends = body.edge(seam).ok_or_else(|| absent(seam.into()))?.ends();
    let [a, b] = ends.map(|v| point(if v == m0.at { m1.at } else { v }));
    let Ok(line) = Line::through(a?, b?) else {
        return Ok(None);
    };
    let interval = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?;
    // The two faces' reaches, against the longest gap between their mouths. That holds for the
    // whole of the wall added, not only its edges: each point of it lies on a ruling between the
    // mouths, no longer than that gap, so within one face's reach of its mouth or within the
    // other's of the other.
    if reach.contains_key(&m0.face) || reach.contains_key(&m1.face) {
        let (o, surface) = (wall.frame().origin(), Surface::Cylinder(wall));
        let far = o + axis * longest_gap(work, faces, &wall)?;
        let ends = [(m0.face, &surface, o), (m1.face, &surface, far)];
        if !crate::reach::ring(ends, true, faces, reach, work.tol)? {
            return Ok(None);
        }
    }
    // The patch: the deleted faces, and each whole loop's cover.
    let mut patch: Option<Extent3d> = None;
    for &g in faces {
        let b = gap_box(body, work.held, g)?;
        patch = Some(patch.map_or(b, |p| p.union(b)));
    }
    for b in &whole {
        let rec = body
            .face(b.face)
            .ok_or_else(|| absent(b.face.into()))?
            .record();
        let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
        let cover = loop_cover(body, work.held, &rec.surface, lp)?;
        patch = Some(patch.map_or(cover, |p| p.union(cover)));
    }
    let Some(patch) = patch else {
        return Ok(None);
    };
    // The near face's seam runs on to the far mouth's seam vertex.
    for b in &whole {
        plan.drops.entry(b.face).or_default().insert(b.lp);
        plan.filled.insert((b.face, b.lp));
    }
    plan.spokes.insert(seam, (Curve::Line(line), interval));
    plan.merges.insert(m0.at, m1.at);
    // The far mouth in the near one's place: each edge against the far face's use of it.
    let mut list: Vec<(Ins, Sense)> = Vec::with_capacity(m1.run.len());
    for b in m1.run.iter().rev() {
        let edge = bound_use(body, b)?.edge;
        list.push((Ins::Old(edge), b.sense.reversed()));
        plan.kept.insert(edge);
    }
    plan.touched.insert(m0.face);
    let ed = plan.edits.entry((m0.face, m0.lp)).or_default();
    ed.out.extend(m0.run.iter().map(|b| b.pos));
    ed.new.entry(nth(&m0.run, 0)?.pos).or_default().extend(list);
    plan.fuse.push((m0.face, m1.face));
    Ok(Some(Reach::whole(patch)))
}
