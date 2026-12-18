// Written for solidcorex. Apache-2.0.
//! Row PF5338 (s4d): the ball's lune between a round's two pieces at a valley's change-over
//! ([`FaceEnd::Valley`], [`ValleyLune`]).
//!
//! The near piece ends on its section from the ball's foot `w` on the support that does not
//! fold to its foot `pa` on the folded one, and the far piece starts on its section from `w`
//! to `pb`. Between them the round is the ball's own sphere: the spherical triangle `w`,
//! `pa`, `pb`, its side from `pa` to `pb` the great arc in the plane through the centre and
//! the two feet. The insert makes:
//!
//! - the three vertices `w`, `pa` and `pb`, once per valley; the rails end there (the rail on
//!   the support that does not fold at `w`, the other at its piece's foot), so that support's
//!   loop turns at `w` from the near rail to the far one;
//! - each piece's section as its own edge, the end of its face;
//! - the arc from `pa` to `pb`, and the lune's face on the sphere, bounded by the two
//!   sections and the arc, its sides those of the near piece's face where their normals
//!   agree along its section;
//! - on the folded support, between the two pieces' rails: where the fold's line stands off
//!   the ball by more than the resolution (ruling a2, [`ValleyLune::off`]), the two lines
//!   from `pa` to the fold `k` and on to `pb` (the support's cut by the arc's plane, `k` on
//!   its knot line), and the sliver face on that plane between them and the arc; else the
//!   arc itself, shared by the lune and the support.

use std::sync::Arc;

use scx_brep::{EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin};
use scx_brep::{UseGeom, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::ValleyLune;
use scx_surface::{Plane, Sphere, Surface, pcurve_of};

use super::{ABOVE, Insert, InsertError, fit_loop, on_net, turn_outer};
use crate::{BlendFace, FaceEnd, Rib};

/// A valley's lune as made ([`Insert::valley_vertex`]): the edge and station it is at, the
/// lune, its vertices (`w`, `pa`, `pb`), each piece's section (the near piece's, then the
/// far's), whether the near piece's face's normal agrees with the sphere's along its
/// section, and the arc from `pa` to `pb` with the fold's lines and vertex where there is a
/// sliver.
pub(super) struct ValleyMade {
    edge: EdgeId,
    t: f64,
    lune: ValleyLune,
    verts: [VertexId; 3],
    ribs: [Option<EdgeId>; 2],
    agrees: Option<bool>,
    arc: Option<EdgeId>,
    sliver: Option<Sliver>,
}

/// The sliver between the arc and the folded support (ruling a2): the fold's vertex `k`,
/// the lines from `pa` to `k` and from `k` to `pb`, and the support they lie on.
struct Sliver {
    lines: [EdgeId; 2],
    support: FaceId,
}

/// A piece of a rail's support's new uses held until both pieces of a valley's round are
/// in ([`Insert::put_valley_uses`]): the support, the old edge's use it replaces, whether
/// the rails run against it, the uses (forward, along the run) and their end vertices.
pub(super) struct HeldUses {
    pub(super) support: FaceId,
    pub(super) old: EdgeId,
    pub(super) against: bool,
    pub(super) news: Vec<EdgeUse>,
    pub(super) ends: [VertexId; 2],
}

/// The station and lune of face `f`'s end `k` where it is a valley's.
pub(super) fn valley_end(f: &BlendFace, k: usize) -> Option<(f64, ValleyLune)> {
    match f.ends().get(k)? {
        FaceEnd::Valley { t, lune, .. } => Some((*t, *lune)),
        _ => None,
    }
}

/// The parameter of `uv` along `axis`.
const fn along(uv: Point2, axis: ParamAxis) -> f64 {
    match axis {
        ParamAxis::U => uv.x,
        ParamAxis::V => uv.y,
    }
}

impl Insert<'_> {
    /// The index of the lune made at edge `edge`'s station `t`, its vertices made the first
    /// time.
    fn valley_made(
        &mut self,
        edge: EdgeId,
        t: f64,
        lune: ValleyLune,
    ) -> Result<usize, InsertError> {
        if let Some(k) = self
            .valleys
            .iter()
            .position(|v| v.edge == edge && v.t.to_bits() == t.to_bits())
        {
            return Ok(k);
        }
        let mut verts = Vec::with_capacity(3);
        for p in [lune.other, lune.feet[0], lune.feet[1]] {
            let id = self.draft.add_vertex(VertexRecord::new(p))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            verts.push(id);
        }
        let [w, pa, pb] = verts[..] else {
            return Err(InsertError::Full);
        };
        self.valleys.push(ValleyMade {
            edge,
            t,
            lune,
            verts: [w, pa, pb],
            ribs: [None, None],
            agrees: None,
            arc: None,
            sliver: None,
        });
        Ok(self.valleys.len() - 1)
    }

    /// The vertex chain `chain`'s face `f`'s rail ends at, at its end `k` (at point `p`), where that end is a
    /// valley's: the lune's `w`, or the piece's own foot. The rail end's distance from it is
    /// recorded on it as the face's sampled basis owes it ([`Insert::rail_end_vertex`]).
    /// `None` at any other end.
    pub(super) fn valley_vertex(
        &mut self,
        chain: usize,
        f: &BlendFace,
        k: usize,
        p: Point3,
    ) -> Result<Option<VertexId>, InsertError> {
        let Some((t, lune)) = valley_end(f, k) else {
            return Ok(None);
        };
        let i = self.valley_made(f.edge(), t, lune)?;
        // the near piece ends on the valley (its end 1), the far one starts there
        let foot = usize::from(k == 0);
        let (id, at) = {
            let v = self.valleys.get(i).ok_or(InsertError::Full)?;
            let [w, pa, pb] = v.verts;
            let feet = [(pa, lune.feet[0]), (pb, lune.feet[1])];
            let own = feet.get(foot).copied().ok_or(InsertError::Full)?;
            if (p - lune.other).length() <= (p - own.1).length() {
                (w, lune.other)
            } else {
                own
            }
        };
        let gap = (p - at).length();
        if !(gap <= self.reach) {
            return Err(InsertError::Geom {
                chain,
                cause: crate::geom::valley_refused(f.edge(), t, t),
            });
        }
        if let Some(owed) = f.sampled().and_then(|b| b.owed()) {
            self.owe(id, gap, owed);
        }
        // its edges' ends covered once they are in ([`Insert::cover_ends`])
        if !self.joined_ends.contains(&id) {
            self.joined_ends.push(id);
        }
        Ok(Some(id))
    }

    /// The edge of face `f`'s section `rib` at its valley end `k`, between the lune's `w`
    /// and the piece's foot.
    pub(super) fn valley_rib(
        &mut self,
        chain: usize,
        f: &BlendFace,
        k: usize,
        rib: &Rib,
    ) -> Result<EdgeId, InsertError> {
        let (t, lune) = valley_end(f, k).ok_or(InsertError::Full)?;
        let i = self.valley_made(f.edge(), t, lune)?;
        let over = rib.over();
        let [a, b] = [over.min(), over.max()].map(|s| rib.curve().point(s));
        let ends = [
            self.valley_vertex(chain, f, k, a)?,
            self.valley_vertex(chain, f, k, b)?,
        ];
        let [Some(va), Some(vb)] = ends else {
            return Err(InsertError::Full);
        };
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: rib.curve().clone(),
                interval: over,
            },
            [va, vb],
        ))?;
        self.draft.derive(id, Origin::Edge(f.edge()))?;
        self.sampled(id, rib);
        // whether the piece's normal agrees with the sphere's (outward) along the section
        let mid = over.mid();
        let here = f.surface().normal(rib.on_blend().point(mid), ABOVE);
        let out = (rib.curve().point(mid) - lune.centre).normalized();
        let agrees = match (here, out) {
            (Some(n), Some(o)) => Vec3::from(n).dot(o.as_vec()) >= 0.0,
            _ => return Err(InsertError::Side { edge: f.edge() }),
        };
        let v = self.valleys.get_mut(i).ok_or(InsertError::Full)?;
        let piece = usize::from(k == 0);
        if let Some(slot) = v.ribs.get_mut(piece) {
            *slot = Some(id);
        }
        if piece == 0 || v.agrees.is_none() {
            v.agrees = Some(agrees);
        }
        Ok(id)
    }

    /// Puts each support's held uses ([`HeldUses`]) in place of its one use of the old
    /// edge, in turn along the run, with the uses between two pieces' feet on the folded
    /// support ([`Insert::valley_gap`]) between them.
    pub(super) fn put_valley_uses(
        &mut self,
        held: Vec<HeldUses>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let mut groups: Vec<Vec<HeldUses>> = Vec::new();
        for h in held {
            match groups.iter_mut().find(|g| {
                g.first()
                    .is_some_and(|x| (x.support, x.old) == (h.support, h.old))
            }) {
                Some(g) => g.push(h),
                None => groups.push(vec![h]),
            }
        }
        for group in groups {
            let Some(first) = group.first() else { continue };
            let (support, old, against) = (first.support, first.old, first.against);
            let mut news: Vec<EdgeUse> = Vec::new();
            let mut at: Option<(VertexId, Option<Point2>)> = None;
            for h in group {
                budget.charge(1)?;
                if let Some((to, uv_to)) = at
                    && to != h.ends[0]
                {
                    let uv_from = h.news.first().and_then(|u| use_end(u, false));
                    let (Some(a), Some(b)) = (uv_to, uv_from) else {
                        return Err(InsertError::Loop { face: support });
                    };
                    news.extend(self.valley_gap(support, [to, h.ends[0]], [a, b], budget)?);
                }
                at = Some((h.ends[1], h.news.last().and_then(|u| use_end(u, true))));
                news.extend(h.news);
            }
            self.replace_use(support, old, &news, against)?;
        }
        Ok(())
    }

    /// The uses on folded support `support` from the near piece's foot to the far piece's
    /// (`feet`, at `uv` on it): the lines to the fold and on from it where the lune has a
    /// sliver, else the arc.
    fn valley_gap(
        &mut self,
        support: FaceId,
        feet: [VertexId; 2],
        uv: [Point2; 2],
        budget: &mut Budget,
    ) -> Result<Vec<EdgeUse>, InsertError> {
        let bad = InsertError::Loop { face: support };
        let i = self
            .valleys
            .iter()
            .position(|v| v.verts[1] == feet[0] && v.verts[2] == feet[1])
            .ok_or_else(|| bad.clone())?;
        let (lune, edge) = {
            let v = self.valleys.get(i).ok_or_else(|| bad.clone())?;
            (v.lune, v.edge)
        };
        let surface = self
            .draft
            .face(support)
            .ok_or_else(|| bad.clone())?
            .record()
            .surface
            .clone();
        let res_mm = self.res.zone().mm();
        // the arc first, with the rails' ends, so its ends are covered with theirs
        let (arc, over) = self.valley_arc(i)?;
        // the fold: where the straight run in the support's uv from foot to foot crosses
        // the knot line
        let [a, b] = [along(uv[0], lune.line.axis), along(uv[1], lune.line.axis)];
        let s = (lune.line.knot - a) / (b - a);
        if !(s > 0.0 && s < 1.0) {
            return Err(bad);
        }
        let k_uv = Point2::new(
            uv[0].x + (uv[1].x - uv[0].x) * s,
            uv[0].y + (uv[1].y - uv[0].y) * s,
        );
        let k = surface.point(k_uv);
        let mut out = Vec::with_capacity(2);
        if lune.off(k) > res_mm {
            let n = lune.side_normal().ok_or_else(|| bad.clone())?;
            // the fold lies on the arc's plane: the support's cut by it
            if !((k - lune.centre).dot(n).abs() <= res_mm) {
                return Err(bad);
            }
            let kv = self.draft.add_vertex(VertexRecord::new(k))?;
            self.draft.derive(kv, Origin::Edge(edge))?;
            let mut lines = Vec::with_capacity(2);
            for (p, q, ends) in [
                (lune.feet[0], k, [feet[0], kv]),
                (k, lune.feet[1], [kv, feet[1]]),
            ] {
                let line = Curve::Line(Line::through(p, q).map_err(|_| bad.clone())?);
                let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| bad.clone())?;
                let id = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: line.clone(),
                        interval: unit,
                    },
                    ends,
                ))?;
                self.draft.derive(id, Origin::Edge(edge))?;
                let (geom, bound) =
                    on_net(&surface, &line, unit, self.res, self.tol, budget, self.stop)
                        .ok_or_else(|| bad.clone())??;
                let mut u = EdgeUse::new(id, Sense::Forward, geom);
                u.bound = bound;
                out.push(u);
                lines.push(id);
            }
            let [l0, l1] = lines[..] else {
                return Err(bad);
            };
            if let Some(v) = self.valleys.get_mut(i) {
                v.sliver = Some(Sliver {
                    lines: [l0, l1],
                    support,
                });
            }
        } else {
            let (geom, bound) = on_net(&surface, &arc, over, self.res, self.tol, budget, self.stop)
                .ok_or_else(|| bad.clone())??;
            let id = self
                .valleys
                .get(i)
                .and_then(|v| v.arc)
                .ok_or_else(|| bad.clone())?;
            let mut u = EdgeUse::new(id, Sense::Forward, geom);
            u.bound = bound;
            out.push(u);
        }
        Ok(out)
    }

    /// The arc of lune `i` from `pa` to `pb` (in the plane through the centre and the feet)
    /// and its range, its edge made the first time.
    fn valley_arc(&mut self, i: usize) -> Result<(Curve, Extent1d), InsertError> {
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        let (lune, [_, pa, pb], edge) = (v.lune, v.verts, v.edge);
        let bad = InsertError::Rib { vertex: pa };
        let n = lune.side_normal().ok_or_else(|| bad.clone())?;
        let frame =
            Frame::new(lune.centre, n, lune.feet[0] - lune.centre).ok_or_else(|| bad.clone())?;
        let circle = Circle::new(frame, Length::from_mm(lune.radius), Sense::Forward)
            .map_err(|_| bad.clone())?;
        let x = (lune.feet[1] - lune.centre).dot(frame.x().as_vec());
        let y = (lune.feet[1] - lune.centre).dot(frame.y().as_vec());
        let over = Extent1d::new(0.0, scx_num::fmath::atan2(y, x)).ok_or_else(|| bad.clone())?;
        let arc = Curve::Circle(circle);
        if v.arc.is_none() {
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: arc.clone(),
                    interval: over,
                },
                [pa, pb],
            ))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            if let Some(v) = self.valleys.get_mut(i) {
                v.arc = Some(id);
            }
        }
        Ok((arc, over))
    }

    /// Each lune's face on its ball's sphere, bounded by the two sections and the arc, and
    /// its sliver's face on the arc's plane where it has one. Returns the faces made, the
    /// lune's with its edge.
    pub(super) fn add_lunes(
        &mut self,
        budget: &mut Budget,
    ) -> Result<Vec<(FaceId, EdgeId)>, InsertError> {
        let mut made = Vec::with_capacity(self.valleys.len());
        for i in 0..self.valleys.len() {
            budget.charge(1)?;
            let (arc, arc_over) = self.valley_arc(i)?;
            let v = self.valleys.get(i).ok_or(InsertError::Full)?;
            let (lune, [w, pa, pb], edge) = (v.lune, v.verts, v.edge);
            let bad = InsertError::Rib { vertex: w };
            let ([Some(near), Some(far)], Some(agrees), Some(arc_id)) = (v.ribs, v.agrees, v.arc)
            else {
                return Err(bad);
            };
            let sliver = v.sliver.as_ref().map(|s| (s.lines, s.support));
            // the sphere, its poles off the lune: its axis along the arc's chord, its seam
            // across from the lune
            let mid = (lune.other - lune.centre) + (lune.feet[0] - lune.centre);
            let chord = lune.feet[1] - lune.feet[0];
            let frame = Frame::new(lune.centre, chord, -mid).ok_or_else(|| bad.clone())?;
            let sphere = Surface::Sphere(
                Sphere::new(frame, Length::from_mm(lune.radius), Sense::Forward)
                    .map_err(|_| bad.clone())?,
            );
            let mut pieces = Vec::with_capacity(3);
            for id in [near, arc_id, far] {
                let (curve, over, ends) = self.edge_parts(id).ok_or_else(|| bad.clone())?;
                let (geom, bound) =
                    on_net(&sphere, &curve, over, self.res, self.tol, budget, self.stop)
                        .ok_or_else(|| bad.clone())??;
                pieces.push((id, ends, geom, bound));
            }
            let mut uses = walk(pieces, w).ok_or_else(|| bad.clone())?;
            let near_face = self
                .draft
                .edge(near)
                .and_then(|e| e.fins().next().map(|f| f.face))
                .ok_or_else(|| bad.clone())?;
            if !fit_loop(&mut uses, 0, &sphere.domain()) {
                return Err(InsertError::Loop { face: near_face });
            }
            turn_outer(&mut uses, &sphere, near_face)?;
            let [front, back] = self
                .draft
                .face(near_face)
                .ok_or_else(|| bad.clone())?
                .record()
                .sides;
            let sides = if agrees { [front, back] } else { [back, front] };
            let id =
                self.draft
                    .add_face(FaceRecord::new(sphere, sides, vec![LoopRecord::new(uses)]))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            made.push((id, edge));
            // the sliver: on the arc's plane, its normal toward `w` (the side the sphere's
            // outward normal takes there, so the lune's sides)
            if let Some((lines, support)) = sliver {
                let mut n = lune.side_normal().ok_or_else(|| bad.clone())?;
                if (lune.other - lune.centre).dot(n) < 0.0 {
                    n = -n;
                }
                let frame = Frame::new(lune.centre, n, lune.feet[0] - lune.centre)
                    .ok_or_else(|| bad.clone())?;
                let plane = Surface::Plane(Plane::new(frame));
                let mut pieces = Vec::with_capacity(3);
                let mut put = |id: EdgeId, curve: &Curve, over: Extent1d, ends: [VertexId; 2]| {
                    let pc = pcurve_of(curve, &plane, over, self.res)
                        .map_err(|_| InsertError::Loop { face: support })?;
                    pieces.push((
                        id,
                        ends,
                        UseGeom::Pcurve {
                            curve: pc,
                            interval: over,
                        },
                        None,
                    ));
                    Ok::<(), InsertError>(())
                };
                put(arc_id, &arc, arc_over, [pa, pb])?;
                for l in lines {
                    let (curve, over, ends) = self.edge_parts(l).ok_or_else(|| bad.clone())?;
                    put(l, &curve, over, ends)?;
                }
                let mut uses = walk(pieces, pa).ok_or_else(|| bad.clone())?;
                turn_outer(&mut uses, &plane, support)?;
                let id = self.draft.add_face(FaceRecord::new(
                    plane,
                    sides,
                    vec![LoopRecord::new(uses)],
                ))?;
                self.draft.derive(id, Origin::Edge(edge))?;
            }
        }
        Ok(made)
    }

    /// Edge `id`'s curve, interval and ends.
    fn edge_parts(&self, id: EdgeId) -> Option<(Curve, Extent1d, [VertexId; 2])> {
        let e = self.draft.edge(id)?;
        match &e.geometry().shape {
            EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval, e.ends())),
            EdgeShape::Collapsed => None,
        }
    }
}

/// The uv a use starts (or, with `end`, ends) at along its own curve's direction.
fn use_end(u: &EdgeUse, end: bool) -> Option<Point2> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    Some(curve.point(if end { interval.max() } else { interval.min() }))
}

/// An edge, its ends, its use's geometry and bound.
type Piece = (
    EdgeId,
    [VertexId; 2],
    UseGeom,
    Option<Arc<scx_num::cert::Recorded>>,
);

/// One loop from `pieces` (each an edge, its ends, its use's geometry and bound), walked
/// from vertex `from` edge to joined edge back to `from`. `None` where they do not close.
fn walk(mut pieces: Vec<Piece>, from: VertexId) -> Option<Vec<EdgeUse>> {
    let mut uses = Vec::with_capacity(pieces.len());
    let mut here = from;
    while !pieces.is_empty() {
        let k = pieces.iter().position(|p| p.1.contains(&here))?;
        let (id, [a, b], geom, bound) = pieces.swap_remove(k);
        let sense = if a == here {
            here = b;
            Sense::Forward
        } else {
            here = a;
            Sense::Reversed
        };
        let mut u = EdgeUse::new(id, sense, geom);
        u.bound = bound;
        uses.push(u);
    }
    (here == from).then_some(uses)
}
