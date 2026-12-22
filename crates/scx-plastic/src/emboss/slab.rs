// Written for solidcorex. Apache-2.0.
//! The slab an emboss cuts its pieces from: the solid between the wall and its offset by the depth.
//!
//! The wall is taken from the body as a sheet and thickened, so the slab's sides stand square to the
//! wall whatever the faces beside it do. Moving the wall within the body instead would carry those faces
//! on past the wall, and beside a chamfer they lean in over the profile and cut it off (PF6779).
//!
//! The slab starts at the wall. The pin starts it a little behind, so that its pieces overlap the body;
//! that overlap leaves the body where a side leans under the wall, and enters a face that hangs over it.
//!
//! A hole drilled through the wall goes on through the slab in its own direction ([`Hole`]): square to
//! a round wall its side would flare, and a hole in a bore would narrow under raised text.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{EmbossCause, EmbossError, fail, wrap};
use crate::error::Stage;

/// A hole drilled through the wall: a cylinder whose material is outside it, met by the wall in one
/// closed curve round it.
struct Hole {
    /// The wall's edges on it.
    rim: BTreeSet<EdgeId>,
    /// The part of the cylinder that passes the slab: where it starts, which way and how far.
    from: Point3,
    along: Vec3,
    length: f64,
    radius: f64,
}

/// The solid between the wall and its offset by `depth`, out of the material for a positive one.
pub(super) fn slab(
    body: &Brep,
    wall: &[FaceId],
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, EmbossError> {
    let wall: BTreeSet<FaceId> = wall.iter().copied().collect();
    let rims: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| e.fins().filter(|f| wall.contains(&f.face)).count() == 1)
        .collect();
    let mut holes = holes(body, &wall, &rims, depth.abs());
    let whole = if let Some(ring) = ring(body, &wall, &rims, &holes, depth, cx)? {
        ring
    } else {
        // A hole's rim in one face of the wall is a loop of its own there, and is left out of the sheet.
        // One across several faces stays, its side square to the wall.
        holes.retain(|h| {
            wall.iter().any(|&f| {
                body.face(f).is_some_and(|f| {
                    f.loops()
                        .any(|l| l.uses().all(|u| h.rim.contains(&u.edge().id())))
                })
            })
        });
        thickened(body, &wall, &holes, depth, cx)?
    };
    if holes.is_empty() {
        return Ok(whole);
    }
    let mut drills = Vec::new();
    for h in &holes {
        let x = [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .min_by(|a, b| a.dot(h.along).abs().total_cmp(&b.dot(h.along).abs()))
            .unwrap_or(Vec3::X);
        let frame = Frame::new(h.from, h.along, x)
            .ok_or_else(|| fail(Stage::Params, EmbossCause::Frame))?;
        let (r, l) = (Length::from_mm(h.radius), Length::from_mm(h.length));
        drills.push(
            scx_make::cylinder(&frame, r, l, cx)
                .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?
                .body,
        );
    }
    let drills: Vec<&Brep> = drills.iter().collect();
    joined(&whole, &drills, BooleanOp::Subtract, cx)
}

fn joined(
    first: &Brep,
    rest: &[&Brep],
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Brep, EmbossError> {
    boolean_all(first, rest, op, cx)
        .map(|done| done.body)
        .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))
}

/// The holes drilled through a flat or a cylindrical wall, `depth` the slab's.
fn holes(body: &Brep, wall: &BTreeSet<FaceId>, rims: &[Edge<'_>], depth: f64) -> Vec<Hole> {
    // the wall's edges on a bore, in runs joined at their ends
    let mut runs: Vec<(BTreeSet<EdgeId>, Vec<VertexId>, FaceId)> = Vec::new();
    for e in rims {
        let Some(by) = e.fins().map(|f| f.face).find(|f| !wall.contains(f)) else {
            continue;
        };
        let Some((_, _, _, false)) = wrap::cylinder_of(body, by) else {
            continue;
        };
        let mut run = (
            BTreeSet::from([e.id()]),
            vec![e.start().id(), e.end().id()],
            by,
        );
        let (joins, apart): (Vec<_>, Vec<_>) = runs.into_iter().partition(|(_, at, on)| {
            at.iter().any(|v| run.1.contains(v)) && same_cylinder(body, *on, by)
        });
        for (edges, at, _) in joins {
            run.0.extend(edges);
            run.1.extend(at);
        }
        runs = apart;
        runs.push(run);
    }
    runs.into_iter()
        .filter_map(|(rim, at, by)| {
            // closed: each vertex joins two ends
            if at
                .iter()
                .any(|v| at.iter().filter(|w| *w == v).count() != 2)
            {
                return None;
            }
            let (o, a, radius, _) = wrap::cylinder_of(body, by)?;
            let on = body.edge(*rim.first()?)?.start().point();
            match body.face(*wall.first()?)?.surface() {
                Surface::Plane(pl) => {
                    // A closed curve of a plane that crosses the axis goes round the cylinder.
                    let slope = a.dot(Vec3::from(pl.frame().z())).abs();
                    let half = (depth + radius + 1.0) / slope;
                    let from = o + a * ((on - o).dot(a) - half);
                    half.is_finite().then_some(Hole {
                        rim,
                        from,
                        along: a,
                        length: 2.0 * half,
                        radius,
                    })
                }
                Surface::Cylinder(c) => {
                    let (wo, wa, r) = (
                        c.frame().origin(),
                        Vec3::from(c.frame().z()),
                        c.radius().mm(),
                    );
                    // The point of the hole's axis nearest the wall's.
                    let across = a.cross(wa);
                    let n = Vec3::from(across.normalized()?);
                    let off = (o - wo).dot(n).abs();
                    let foot = o + a * ((wo - o).cross(wa).dot(across) / across.dot(across));
                    // Every line of the hole passes inside the slab's inner circle, so it crosses the
                    // wall once each way from there, and the hole's rim goes round it.
                    if off + radius >= r - depth {
                        return None;
                    }
                    let along = if (on - foot).dot(a) >= 0.0 { a } else { -a };
                    Some(Hole {
                        rim,
                        from: foot,
                        along,
                        length: (r + depth + radius + 1.0) / across.length(),
                        radius,
                    })
                }
                _ => None,
            }
        })
        .collect()
}

fn same_cylinder(body: &Brep, a: FaceId, b: FaceId) -> bool {
    a == b
        || body
            .face(a)
            .zip(body.face(b))
            .is_some_and(|(a, b)| a.surface() == b.surface())
}

/// The slab of a cylindrical wall that goes round whole between two circles about its axis, but for
/// `holes`: the ring between two cylinders. `None` for any other wall.
fn ring(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    rims: &[Edge<'_>],
    holes: &[Hole],
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, EmbossError> {
    let Some((o, a, r, outside)) = wall.first().and_then(|&f| wrap::cylinder_of(body, f)) else {
        return Ok(None);
    };
    let zone = cx.doc.resolution().zone().mm();
    let mut ends: Vec<f64> = Vec::new();
    for e in rims {
        if holes.iter().any(|h| h.rim.contains(&e.id())) {
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = e.shape()
        else {
            return Ok(None);
        };
        let at = c.frame().origin() - o;
        let height = at.dot(a);
        if (at - a * height).length() > zone
            || (c.radius().mm() - r).abs() > zone
            || Vec3::from(c.frame().z()).cross(a).length() * r > zone
        {
            return Ok(None);
        }
        if !ends.iter().any(|h| (h - height).abs() <= zone) {
            ends.push(height);
        }
    }
    let [lo, hi] = ends[..] else {
        return Ok(None);
    };
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    let to = if outside { r + depth } else { r - depth };
    // One segment round each, so that the cap is one face.
    let circle = |r: f64, sense: Sense| vec![Segment::circle(Point2::new(0.0, 0.0), r, sense)];
    let made = Region::new(
        circle(r.max(to), Sense::Forward),
        vec![circle(r.min(to), Sense::Reversed)],
        cx.doc.resolution(),
    )
    .ok()
    .zip(
        body.face(*wall.first().unwrap_or(&FaceId::from_raw(0)))
            .and_then(|f| match f.surface() {
                Surface::Cylinder(c) => Frame::new(o, a, Vec3::from(c.frame().x())),
                _ => None,
            }),
    );
    let Some((region, frame)) = made else {
        return Ok(None);
    };
    let span = scx_make::Span::new(Length::from_mm(lo), Length::from_mm(hi));
    scx_make::extrude(&region, &frame, span, cx)
        .map(|made| Some(made.body))
        .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))
}

/// The wall's faces in connected pieces, every face of a piece with its natural normal on the same
/// side of the material: the normal points away from it (`true`) or into it.
fn pieces(body: &Brep, wall: &BTreeSet<FaceId>) -> Option<Vec<(Vec<FaceId>, bool)>> {
    let mut left: BTreeMap<FaceId, bool> = BTreeMap::new();
    for &f in wall {
        let face = body.face(f)?;
        let [front, back] =
            [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region().is_solid());
        if front == back {
            return None;
        }
        left.insert(f, back);
    }
    let mut out = Vec::new();
    while let Some((first, away)) = left.pop_first() {
        let mut piece = vec![first];
        let mut at = 0;
        while let Some(&f) = piece.get(at) {
            at += 1;
            for u in body.face(f)?.uses() {
                for fin in u.edge().fins() {
                    if left.get(&fin.face) == Some(&away) {
                        left.remove(&fin.face);
                        piece.push(fin.face);
                    }
                }
            }
        }
        out.push((piece, away));
    }
    Some(out)
}

/// The wall as a sheet, `holes` closed, thickened by `depth`.
fn thickened(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    holes: &[Hole],
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, EmbossError> {
    let d = Length::from_mm(depth.abs());
    let open = |e: scx_brep::FinishCause| fail(Stage::Make, EmbossCause::Sheet(e));
    let mut parts = Vec::new();
    let pieces = pieces(body, wall).ok_or_else(|| fail(Stage::Params, EmbossCause::NoWall))?;
    for (piece, away) in pieces {
        let gone: Vec<FaceId> = body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| !piece.contains(f))
            .collect();
        let mut sheet = body
            .without_faces(&gone, cx.doc)
            .map_err(|e| open(e.cause))?;
        if !holes.is_empty() {
            sheet = closed(&sheet, holes, cx).map_err(open)?;
        }
        let how = if away == (depth > 0.0) {
            Thicken::Out(d)
        } else {
            Thicken::In(d)
        };
        parts.push(
            thicken(&sheet, how, Join::Extend, cx)
                .map_err(|e| fail(Stage::Make, EmbossCause::Offset(e)))?
                .body,
        );
    }
    let Some((first, rest)) = parts.split_first() else {
        return Err(fail(Stage::Params, EmbossCause::NoFace));
    };
    if rest.is_empty() {
        return Ok(first.clone());
    }
    joined(
        first,
        &rest.iter().collect::<Vec<_>>(),
        BooleanOp::Union,
        cx,
    )
}

/// The sheet with the rims of `holes` gone from its faces.
fn closed(sheet: &Brep, holes: &[Hole], cx: &Cx<'_>) -> Result<Brep, scx_brep::FinishCause> {
    let rim = |e: EdgeId| holes.iter().any(|h| h.rim.contains(&e));
    let mut draft = sheet.edit();
    for f in sheet.faces() {
        if f.uses().any(|u| rim(u.edge().id()))
            && let Some(record) = draft.face_mut(f.id())
        {
            record.loops.retain(|l| !l.uses.iter().all(|u| rim(u.edge)));
        }
    }
    let gone: Vec<Edge<'_>> = sheet.edges().filter(|e| rim(e.id())).collect();
    for e in &gone {
        draft.remove_edge(e.id());
    }
    for v in sheet.vertices() {
        if v.edges().all(|e| rim(e.id())) {
            draft.remove_vertex(v.id());
        }
    }
    draft.finish(cx.doc).map(|(b, _)| b).map_err(|e| e.cause)
}
