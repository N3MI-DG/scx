// Written for solidcorex. Apache-2.0.
//! The seam step of the face replacement (research 80 `SE1d`, the seam proposal researched
//! by N3MI): [`replace_faces`](crate::replace_faces), and through it
//! [`move_faces`](crate::move_faces) and the offset of faces.
//!
//! Before the faces are replaced, each face that keeps its surface, meets a replaced face
//! along an edge and wraps about its axis has its seam turned clear of its own loops
//! ([`Region::Loops`]): a loop the replacement moves across that seam then stays inside one
//! period of the face. After the replacement the faces it kept turn back ([`turn_back`]).
//!
//! Only those neighbours are asked: a face no replaced face meets keeps its loops, so its
//! seam needs no room. A neighbour whose seam already sits clear pays the hull test alone.
//! A face the step cannot place or turn (no gap, a pole or apex the bound does not clear, a
//! rim of several edges) is left on its input seam, and the replacement runs on it as it did
//! before the step: any refusal is the replacement's own.
//!
//! A replaced face is not turned: its new surface, the caller's, carries its own seam.

use core::f64::consts::{PI, TAU};
use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::seam::{
    Hull, Region, SeamRoom, Turned, cut_frame, or_left, seam_frame, seam_room, seam_room_beside,
    seam_room_clear_of, turn_back, turn_seam, turn_seam_fitting,
};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, CurveSurfaceHit, Surface, intersect_curve};

pub(crate) mod poles;

/// A body with its asked faces' seams turned clear of their loops.
pub(crate) struct Cleared {
    /// The turned body.
    pub(crate) body: Brep,
    changes: Changes,
    turned: Vec<Turned>,
}

/// Whether `face` lies on a surface a rotation turns and wraps about its axis: one of its
/// edges bounds it twice (its seam).
fn wraps(face: Face<'_>) -> bool {
    if !matches!(
        face.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return false;
    }
    let mut seen = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
        if seen.contains(&u.edge) {
            return true;
        }
        seen.push(u.edge);
    }
    false
}

/// The faces outside `replaced` that share an edge with one in it and wrap.
fn neighbours(body: &Brep, replaced: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for &f in replaced {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !replaced.contains(&fin.face) && !out.contains(&fin.face) {
                    out.insert(fin.face);
                }
            }
        }
    }
    out.retain(|&g| body.face(g).is_some_and(wraps));
    out
}

/// `body` with the seam of every wrapping neighbour of `replaced` turned clear of the face's
/// loops, and of the lens its new loop will cut off ([`lens`]) or of what its moved rim loses
/// ([`rim_passed`]), where one is to turn; `None`
/// where none is (the replacement runs on `body`). `with` are the replaced faces' new
/// surfaces.
pub(crate) fn clear(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<Cleared> {
    let mut draft = None;
    let mut turned = Vec::new();
    for g in neighbours(body, replaced) {
        let room = match lens(body, g, with, replaced, cx) {
            Some(band) => or_left(seam_room_clear_of(body, g, &band), cx.trace),
            None => match rim_passed(body, g, with, replaced, cx) {
                Some(band) => or_left(seam_room_beside(body, g, &band), cx.trace),
                None => or_left(seam_room(body, g, &Region::Loops), cx.trace),
            },
        };
        let Ok(room @ SeamRoom::Turn { .. }) = room else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        if let Ok(t) = or_left(
            turn_seam(draft.get_or_insert_with(|| body.edit()), g, &room, cx.doc),
            cx.trace,
        ) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return None;
    }
    let (body, changes) = draft?.finish(cx.doc).ok()?;
    Some(Cleared {
        body,
        changes,
        turned,
    })
}

/// [`clear`] for the replacement's second try (the pin's `local_operation_for_thread`,
/// `Attempt::SeamsTurnedClear`, row PF4886): the wrapping neighbours as [`clear`] turns them,
/// and each replaced face on a cylinder or cone that wraps and whose new surface is a
/// cylinder or cone on the same axis turned clear of its loops and its rims' features too
/// ([`Region::Features`], the pin's `shell_seams::placement` as `clear_cone_seams` asks it
/// for a moving face with a seam edge), its new surface turned with it so that its seam lies
/// where the face's does (the pin's `align_replacement`). `with` again with those new
/// surfaces; `None` where no replaced face turns (the pin's attempt then returns without
/// running: nothing would differ from the first).
pub(crate) fn clear_moving(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<(Cleared, Vec<(FaceId, Surface)>)> {
    let mut draft = body.edit();
    let mut turned = Vec::new();
    let mut aligned = with.to_vec();
    let mut moved_any = false;
    let mut budget = cx.budget();
    for (f, new) in &mut aligned {
        if !replaced.contains(f) {
            continue;
        }
        let Some(face) = body.face(*f) else { continue };
        if !wraps(face) || !coaxial(face.surface(), new, body.resolution().zone().mm()) {
            continue;
        }
        let Ok(room @ SeamRoom::Turn { .. }) =
            or_left(seam_room(body, *f, &Region::Features), cx.trace)
        else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        let Ok(t) = or_left(
            turn_seam_fitting(&mut draft, *f, &room, cx.doc, &mut budget, cx.stop),
            cx.trace,
        ) else {
            continue;
        };
        let Some(seam) = draft
            .face(*f)
            .and_then(|g| seam_frame(g.surface(), *f).ok())
            .map(|fr| fr.x())
        else {
            continue;
        };
        let Some(turned_new) = with_seam(new, seam.as_vec()) else {
            continue;
        };
        *new = turned_new;
        turned.push(t);
        moved_any = true;
    }
    if !moved_any {
        return None;
    }
    for g in neighbours(body, replaced) {
        let room = match lens(body, g, with, replaced, cx) {
            Some(band) => or_left(seam_room_clear_of(body, g, &band), cx.trace),
            None => match rim_passed(body, g, with, replaced, cx) {
                Some(band) => or_left(seam_room_beside(body, g, &band), cx.trace),
                None => or_left(seam_room(body, g, &Region::Loops), cx.trace),
            },
        };
        let Ok(room @ SeamRoom::Turn { .. }) = room else {
            continue;
        };
        if let Ok(t) = or_left(turn_seam(&mut draft, g, &room, cx.doc), cx.trace) {
            turned.push(t);
        }
    }
    let (body, changes) = draft.finish(cx.doc).ok()?;
    Some((
        Cleared {
            body,
            changes,
            turned,
        },
        aligned,
    ))
}

/// Whether `old` and `new` are cylinders or cones on one axis line: parallel axes (the pin's
/// `1e-9` on the cross of the unit axes) and `new`'s origin within `tol` of `old`'s axis.
fn coaxial(old: &Surface, new: &Surface, tol: f64) -> bool {
    let frame = |s: &Surface| match s {
        Surface::Cylinder(c) => Some(*c.frame()),
        Surface::Cone(c) => Some(*c.frame()),
        _ => None,
    };
    let (Some(a), Some(b)) = (frame(old), frame(new)) else {
        return false;
    };
    let z = a.z().as_vec();
    z.cross(b.z().as_vec()).length() <= 1e-9 && (b.origin() - a.origin()).cross(z).length() <= tol
}

/// Cylinder or cone `s` with its seam turned about its axis to run along `x` (the pin's
/// `align_replacement`): the same point set. `None` for another surface, or an `x` along the
/// axis.
fn with_seam(s: &Surface, x: scx_num::vector3d::Vec3) -> Option<Surface> {
    match s {
        Surface::Cylinder(c) => {
            let frame =
                scx_num::frame::Frame::from_axes(c.frame().origin(), x, c.frame().z().as_vec())
                    .ok()?;
            Some(Surface::Cylinder(
                scx_surface::Cylinder::new(frame, c.radius(), c.sense()).ok()?,
            ))
        }
        Surface::Cone(c) => {
            let frame =
                scx_num::frame::Frame::from_axes(c.frame().origin(), x, c.frame().z().as_vec())
                    .ok()?;
            Some(Surface::Cone(
                scx_surface::Cone::new(frame, c.radius(), c.half_angle(), c.sense()).ok()?,
            ))
        }
        _ => None,
    }
}

/// The stretches of wrapping face `g`'s own edges that a replaced face's new surface will
/// cut away (PF2012), as a hull on `g`'s seam frame; `None` where there are none, or where they
/// are not read (the face keeps [`Region::Loops`] alone).
///
/// A wall standing on a replaced face `f` has its foot carried along it onto `f`'s new surface.
/// Where the new surface passes the wall's other rim, that rim lies behind it (on `f`'s
/// material side) and the wall's loop crosses itself there: the replacement cuts the lens
/// between the crossings away (`crate::crossing::itself`). A seam inside it would have its
/// foot carried past its other end (`GapDoesNotClose`), so the seam is turned clear of those
/// stretches, as of the loops: the result does not hang on where the seam lay. Each edge of
/// `g` not on a replaced face and not its seam is cut where its curve meets the new surface
/// ([`intersect_curve`]); a piece whose middle stands behind the new surface by more than the
/// zone, and did not stand so behind the old one (a pocket's floor), goes in the hull. Decided
/// up front, from the input and the asked surfaces.
fn lens(
    body: &Brep,
    g: FaceId,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<Hull> {
    let face = body.face(g)?;
    let (frame, spread) = or_left(cut_frame(body, g), cx.trace).ok()?;
    let res = body.resolution();
    let zone = res.zone().mm();
    let corners = body.bounding_box()?.corners();
    let m = corners[0].distance(corners[7]);
    let mut budget = cx.budget();
    let mut uses: Vec<EdgeId> = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
        uses.push(u.edge);
    }
    let mut hull = Hull::new();
    for (f, s) in with {
        let on_g = |e: EdgeId| body.edge(e).is_some_and(|e| e.fins().any(|n| n.face == *f));
        if !replaced.contains(f) || !uses.iter().any(|&e| on_g(e)) {
            continue;
        }
        let Ok(Some(out)) = crate::draft::out_side(body, *f) else {
            continue;
        };
        // `out` is the old face's: the new surface's normal is read against the old one's as
        // the replacement turns it (PF2064: a valley cylinder over a boss faces down where the
        // top it replaces faces up, and its material side is then the other one).
        let Some(old) = body.face(*f) else { continue };
        let points = crate::replace::side_points(old);
        let Ok(Some(alike)) =
            crate::replace::faces_alike(old.surface(), s, points, &mut budget, cx.stop)
        else {
            continue;
        };
        let before = (old.surface(), out);
        let after = (s, if alike { out } else { -out });
        // The new surface's extent over the body's box (its feet, and the box's size past).
        let se = over_box(s, &corners, m, &mut budget, cx)?;
        let behind = |(s, out): (&Surface, f64), p: Point3, budget: &mut _| -> Option<bool> {
            let uv = s.invert(p, None, None, budget, cx.stop).ok()?.foot().at;
            let n = s.normal(uv, [Approach::Above; 2])?.as_vec() * out;
            Some((p - s.point(uv)).dot(n) < -zone)
        };
        // Cut away: behind the new surface, and not behind the old one already, as the floor of
        // a pocket sunk from `f` is wherever `f` goes (row PF5711).
        let cut = |p: Point3, budget: &mut _| -> Option<bool> {
            Some(behind(after, p, budget)? && !behind(before, p, budget)?)
        };
        for (i, &e) in uses.iter().enumerate() {
            // Not the seam (used twice), nor an edge the replaced face moves.
            if uses.iter().skip(i + 1).any(|&o| o == e)
                || uses.iter().take(i).any(|&o| o == e)
                || on_g(e)
            {
                continue;
            }
            let edge = body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                // A collapsed edge (a pole or apex) is its vertex: on the axis, the hull holds
                // it as the axis where it stands behind.
                let p = edge.start().point();
                if cut(p, &mut budget)? {
                    hull.add_points(&frame, &[p], zone + spread.mm());
                }
                continue;
            };
            let hits = intersect_curve(curve, interval, s, &se, res, &mut budget, cx.stop).ok()?;
            let mut cuts: Vec<f64> = hits
                .iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point { t, .. } => Some(*t),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .filter(|t| *t > interval.min() && *t < interval.max())
                .collect();
            cuts.sort_by(f64::total_cmp);
            let mut from = interval.min();
            for to in cuts.into_iter().chain([interval.max()]) {
                if to > from && cut(curve.point(0.5 * (from + to)), &mut budget)? {
                    hull.add_curve(&frame, curve, Extent1d::new(from, to)?, zone + spread.mm());
                }
                from = to;
            }
        }
    }
    (hull.is_whole() || !hull.arcs().is_empty()).then_some(hull)
}

/// The extent of `s` over the feet of `corners` on it, grown by `m`.
fn over_box(
    s: &Surface,
    corners: &[Point3],
    m: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Option<Extent2d> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &c in corners {
        let uv = s.invert(c, None, None, budget, cx.stop).ok()?.foot().at;
        lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
        hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
    }
    let d = s.domain();
    Some(Extent2d::from_intervals(
        crate::replace::range(d.u, lo.x, hi.x, m)?,
        crate::replace::range(d.v, lo.y, hi.y, m)?,
    ))
}

/// What the rim a seam of wrapping face `g` ends on will lose on a replaced face, where the
/// loss takes in the seam's end (row PF5711), as a hull on `g`'s seam frame; `None` where the
/// seam's end stays on its rim, or the rim is not read (the face keeps [`Region::Loops`]).
///
/// A notch's wall opens in a replaced face `f` along one arc of a circle about the wall's axis,
/// between two edges where the notch leaves the body through its side, and the wall's seam ends
/// on that arc, which its end parts in two. Moved, `f` cuts the wall in another circle, and the
/// arc runs between the points where that circle meets the two sides: where the side leans, the
/// arc narrows from both its ends (a notch in a cone's rim, the cone's top raised), past the
/// seam's end wherever that lies but at the last place left. The seam is a parameterisation, so
/// it goes to the arc's new run: the hull is the rest of the new circle. Read up front from the
/// input and the asked surfaces, each new end the meeting of the new circle with the side's
/// surface nearest, round the axis, to the old end. An arc that is consumed whole has no new
/// run, and the replacement says so ([`crate::ReplaceRefusal::EndsPassed`]).
///
/// perf: for a wrapping neighbour whose seam ends between two arcs on a replaced face only, one
/// closed-form section and two curve-surface intersections.
fn rim_passed(
    body: &Brep,
    g: FaceId,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<Hull> {
    let face = body.face(g)?;
    let uses: Vec<EdgeId> = face.uses().map(|u| u.record().edge).collect();
    let is_seam = |e: EdgeId| uses.iter().filter(|&&o| o == e).count() > 1;
    let mut found = None;
    for (f, s) in with.iter().filter(|(f, _)| replaced.contains(f)) {
        // The wall's edges on `f`, and the two of them that meet at an end of its seam.
        let arcs: Vec<EdgeId> = uses
            .iter()
            .copied()
            .filter(|&e| body.edge(e).is_some_and(|e| e.fins().any(|n| n.face == *f)))
            .collect();
        let split = uses
            .iter()
            .filter(|&&e| is_seam(e))
            .filter_map(|&e| body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .find_map(|v| {
                let mut at = arcs
                    .iter()
                    .copied()
                    .filter(|&e| body.edge(e).is_some_and(|e| e.ends().contains(&v)));
                match (at.next(), at.next(), at.next()) {
                    (Some(a), Some(b), None) if a != b => Some((v, [a, b])),
                    _ => None,
                }
            });
        if let Some((v, pair)) = split {
            found = Some((*f, s, v, pair));
            break;
        }
    }
    let (f, s, v, pair) = found?;
    let (frame, spread) = or_left(cut_frame(body, g), cx.trace).ok()?;
    let res = body.resolution();
    let zone = res.zone().mm();
    let corners = body.bounding_box()?.corners();
    let m = corners[0].distance(corners[7]);
    let mut budget = cx.budget();
    let round = |p: Point3| {
        let d = p - frame.origin();
        fmath::atan2(d.dot(frame.y().as_vec()), d.dot(frame.x().as_vec()))
    };
    // The new rim, a circle about the wall's axis.
    let on_wall = over_box(face.surface(), &corners, m, &mut budget, cx)?;
    let on_new = over_box(s, &corners, m, &mut budget, cx)?;
    let Closed::Solved(Intersection::Pieces { curves, .. }) = analytic::intersect(
        s,
        &on_new,
        face.surface(),
        &on_wall,
        [Accuracy::ZERO; 2],
        res,
    ) else {
        return None;
    };
    let old = body.vertex(v)?.point();
    let height = |p: Point3| (p - frame.origin()).dot(frame.z().as_vec());
    let circle = curves
        .iter()
        .filter_map(|c| match &c.curve {
            Curve::Circle(c)
                if c.frame()
                    .z()
                    .as_vec()
                    .cross(frame.z().as_vec())
                    .length()
                    <= PARALLEL_ANGLE_RAD =>
            {
                Some(*c)
            }
            _ => None,
        })
        // Of two circles (a ball's), the one nearer the old rim.
        .min_by(|a, b| {
            let off = |c: &Circle| (height(c.frame().origin()) - height(old)).abs();
            off(a).total_cmp(&off(b))
        })?;
    let curve = Curve::Circle(circle);
    let turn = Extent1d::new(0.0, TAU)?;
    // Each arc's far end: how far it stands round the axis from the seam's end, and its new
    // place. The one that lies before the seam's end is read as a negative angle.
    let seam = round(old);
    let mut ends = [None; 2];
    for e in pair {
        let edge = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Circle(arc),
            interval,
        } = edge.shape()
        else {
            return None;
        };
        let [a, b] = edge.ends();
        let far = if a == v { b } else { a };
        if far == v {
            return None;
        }
        let along = arc.frame().z().as_vec().dot(frame.z().as_vec()) > 0.0;
        let run = if (a == v) == along {
            interval.length()
        } else {
            -interval.length()
        };
        // The side the arc ends at: the one other face of the wall's next edge there.
        let mut sides = uses
            .iter()
            .filter(|&&o| o != e && !is_seam(o))
            .filter_map(|&o| body.edge(o))
            .filter(|o| o.ends().contains(&far))
            .flat_map(|o| o.fins().map(|n| n.face).collect::<Vec<_>>())
            .filter(|&h| h != g && h != f);
        let h = sides.next()?;
        if sides.any(|o| o != h) {
            return None;
        }
        let side = match with.iter().find(|(o, _)| *o == h) {
            Some((_, new)) => new,
            None => body.face(h)?.surface(),
        };
        let extent = over_box(side, &corners, m, &mut budget, cx)?;
        let at = seam + run;
        let moved = intersect_curve(&curve, &turn, side, &extent, res, &mut budget, cx.stop)
            .ok()?
            .iter()
            .filter_map(|hit| match hit {
                CurveSurfaceHit::Point { point, .. } => {
                    let d = (round(*point) - at).rem_euclid(TAU);
                    Some((if d > PI { d - TAU } else { d }, *point))
                }
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .min_by(|p, q| p.0.abs().total_cmp(&q.0.abs()))?;
        let slot = ends.get_mut(usize::from(run > 0.0))?;
        if slot.replace((run + moved.0, moved.1)).is_some() {
            return None;
        }
    }
    let [Some((lo, _)), Some((hi, from))] = ends else {
        return None;
    };
    // Consumed whole, or no loss: the new run is `lo..hi` about the seam's end.
    let left = hi - lo;
    if left <= 0.0 || left >= TAU {
        return None;
    }
    let start = circle.invert(from, None).foot().at;
    let rest = if circle.frame().z().as_vec().dot(frame.z().as_vec()) > 0.0 {
        Extent1d::new(start, start + (TAU - left))
    } else {
        Extent1d::new(start - (TAU - left), start)
    }?;
    let mut hull = Hull::new();
    hull.add_curve(&frame, &curve, rest, zone + spread.mm());
    hull.holds(0.0).then_some(hull)
}

/// `done`, the replacement on `cleared`'s body, with the faces it kept turned back to their
/// input seams, and its changes composed with the turn's and the turn back's.
pub(crate) fn back<C>(cleared: Cleared, done: Done<C>, cx: &mut Cx<'_>) -> Done<C> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let changes = cleared.changes.then(changes, &body, |o| o);
    let mut draft = body.edit();
    // A face the writer refuses on its input surface keeps the turned seam, as does one
    // whose moved loop now crosses its input seam. Owed::ScxRetry (PF1227, G10) where a
    // refusal is read so: scx's own fallback (the pin turns seams back only in shell_seams):
    // the turn back was refused and the body keeps the turned seams, which move no point.
    match turn_back(&mut draft, &cleared.turned, cx.doc) {
        Ok(b) if !b.back.is_empty() => {}
        Ok(_) => return Done::new(body, changes, report),
        Err(_) => {
            cx.scratch.owe(Owed::ScxRetry, None);
            return Done::new(body, changes, report);
        }
    }
    if let Ok((made, more)) = draft.finish(cx.doc) {
        let changes = changes.then(more, &made, |o| o);
        Done::new(made, changes, report)
    } else {
        cx.scratch.owe(Owed::ScxRetry, None);
        Done::new(body, changes, report)
    }
}
