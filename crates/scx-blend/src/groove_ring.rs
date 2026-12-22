// Written for solidcorex. Apache-2.0.
//! The round where a ball sits in a ring groove, rolled past the groove's sharp rim
//! ([`crate::groove_rim`], row PF6362), written straight into the body's faces (no Boolean:
//! its region's rim would run along the body's own rim).
//!
//! The round is a torus band about the groove's axis: the ball of radius `r` inside the tube
//! and outside the sphere, its centre's circle in closed form. Its two contact circles take
//! the place of the edge on the wall and on the sphere ([`clip`]): each face keeps what lies
//! past its circle, seams split where they cross it. Where the wall's circle runs off the
//! wall over the rim, the rim's piece between the crossings goes and the outer face is cut by
//! the round's section with it, certified ([`scx_ssi::general::intersect`]); the wall is left
//! in one face per rim corner. The round is one face, its own seam at a rim corner's azimuth,
//! where the wall always stays ([`crate::groove_rim::Groove::limit`]).
//!
//! The crossings of the rim with the circle are the rim's with the circle's plane, every one
//! certified ([`crossings`]); an undecided one is refused ([`RollWhy::NotExact`]).

use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Contact as Meets, CurveSurfaceHit, PcurveAim, PcurveFit, PcurveFitError, Plane, Surface,
    SurfaceError, Torus, fit_pcurve, intersect_curve,
};

use crate::crease_trim::Creased;
use crate::groove_rim::Groove;
use crate::{BlendAsk, InsertError, Plan, RollWhy};

/// The surfaces' normals read from above in both directions.
const ABOVE: [scx_nurbs::Approach; 2] = [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above];

/// An edge written on a contact circle or across an outer face: its ends (in its own sense)
/// and its span.
#[derive(Clone)]
struct Arc1 {
    id: EdgeId,
    ends: [VertexId; 2],
    over: Extent1d,
}

/// A contact circle about the groove's axis: its frame's x at the round's seam, and the
/// distance from the axis past which the face is kept (`out`) or short of which it is.
struct Contact {
    curve: Curve,
    frame: Frame,
    radius: f64,
    height: f64,
    /// The radius at which the face's meridian passes the circle's plane again.
    other: f64,
    /// Past every point of the face from the axis at this height.
    reach: f64,
    /// The meridian's point the kept side runs from, and its direction there, in
    /// `(rho, height)`.
    keep: [f64; 2],
}

impl Contact {
    fn meridian(&self, p: Point3) -> ([f64; 2], f64) {
        let w = p - self.frame.origin();
        let (x, y) = (
            w.dot(Vec3::from(self.frame.x())),
            w.dot(Vec3::from(self.frame.y())),
        );
        (
            [(x * x + y * y).sqrt(), w.dot(Vec3::from(self.frame.z()))],
            wrap(fmath::atan2(y, x)),
        )
    }

    /// Above zero on the kept side of the circle, along the face's meridian.
    fn side(&self, p: Point3) -> f64 {
        let ([rho, h], _) = self.meridian(p);
        (rho - self.radius) * self.keep[0] + (h - self.height) * self.keep[1]
    }

    fn azimuth(&self, p: Point3) -> f64 {
        self.meridian(p).1
    }
}

/// `a` in `[0, 2 pi)`.
fn wrap(a: f64) -> f64 {
    let b = a.rem_euclid(TAU);
    if b >= TAU { 0.0 } else { b }
}

/// `a` in `[-pi, pi)`.
fn near(a: f64) -> f64 {
    wrap(a + PI) - PI
}

/// What [`clip`] leaves on a face's contact circle: its arcs on the face, counterclockwise
/// from the seam's azimuth, the vertex at that azimuth, and the edges of the face that went.
struct Clipped {
    arcs: Vec<Arc1>,
    start: VertexId,
    dropped: Vec<EdgeId>,
}

/// The parts every step reads.
struct Work<'a, 'c, 'd> {
    draft: &'a mut Draft,
    tol: f64,
    budget: &'a mut Budget,
    cx: &'a mut Cx<'c>,
    bad: &'d InsertError,
}

/// The rounds of every chain of `plan`, each a groove's ([`crate::groove_rim::takes`], which
/// the caller has asked), rolled past the rim.
///
/// # Errors
///
/// [`InsertError::TooLarge`] naming the size whose contact reaches a corner of the rim;
/// [`InsertError::Unrolled`] ([`RollWhy::NotExact`]) where a face's loops do not close or a
/// crease is not traced as one certified arc; [`InsertError::Exhausted`],
/// [`InsertError::Stopped`].
pub(crate) fn roll_past(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let doc = *cx.doc;
    let tol = doc.resolution().approx().mm();
    let bad = match plan.overflows().first() {
        Some(o) => InsertError::Unrolled {
            overflow: Box::new(*o),
            why: RollWhy::NotExact,
        },
        None => InsertError::Crease {
            chain: 0,
            cause: crate::crease::CreaseError::NoRound,
        },
    };
    let mut draft = body.edit();
    let mut made = Vec::new();
    for (chain, c) in plan.chains().iter().enumerate() {
        let edges: Vec<EdgeId> = c
            .chain()
            .links()
            .iter()
            .map(crate::chain::Link::edge)
            .collect();
        let first = *edges.first().ok_or_else(|| bad.clone())?;
        let ask = asks.get(c.ask()).ok_or_else(|| bad.clone())?;
        let crate::size::Size::Radius(r) = ask.size else {
            return Err(bad);
        };
        let r = r.mm();
        let groove = crate::groove_rim::on_edge(body, first, tol).ok_or_else(|| bad.clone())?;
        let (limit, corner) = groove.limit(body, tol).ok_or_else(|| bad.clone())?;
        let named = limit - crate::plan::FIT_MARGIN * tol;
        if r > named {
            let site = crate::insert::FitSite {
                face: groove.face,
                at: Some(corner),
            };
            return Err(InsertError::too_large_at(first, named, Some(site)));
        }
        let blend = c
            .trace()
            .and_then(|t| t.runs().first())
            .map(|run| run.blend().clone())
            .ok_or_else(|| bad.clone())?;
        let mut w = Work {
            draft: &mut draft,
            tol,
            budget,
            cx,
            bad: &bad,
        };
        let face = w.round(body, &groove, &edges, r, corner)?;
        made.push(crate::MadeFace {
            face,
            edge: first,
            chain,
            ask: c.ask(),
            blend: crate::MadeBlend::Rolled(blend),
        });
    }
    let vertices: BTreeSet<VertexId> = made
        .iter()
        .filter_map(|m| draft.face(m.face))
        .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
        .filter_map(|u| draft.edge(u.edge))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    for v in vertices {
        crate::insert::cover_ends(&mut draft, doc.resolution().zone().mm(), v);
    }
    let (done, changes) = draft.finish(&doc).map_err(|_| bad.clone())?;
    if crate::crease::solids(&done) != crate::crease::solids(body) {
        return Err(bad);
    }
    Ok((done, changes, made, Vec::new()))
}

impl Work<'_, '_, '_> {
    /// Writes one groove's round; its face.
    fn round(
        &mut self,
        body: &Brep,
        g: &Groove,
        edges: &[EdgeId],
        r: f64,
        corner: Point3,
    ) -> Result<FaceId, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let mid = |e: EdgeId| match body.edge(e)?.shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        };
        let from = mid(first).ok_or_else(bad)?;
        let w = corner - g.centre;
        let x = crate::crease::unit(w - g.axis * w.dot(g.axis)).ok_or_else(bad)?;
        let base = Frame::new(g.centre, g.axis, x).ok_or_else(bad)?;
        // in (rho, height) about the tube's centre: the ball's centre inside the tube by r and
        // outside the sphere by r, on the edge's side
        let (s, big) = g.ball;
        let sh = (s - g.centre).dot(g.axis);
        let (dt, ds) = (g.minor - r, big + r);
        let gap = (g.major * g.major + sh * sh).sqrt();
        let along = (ds * ds - dt * dt + gap * gap) / (2.0 * gap);
        let off = ds * ds - along * along;
        if !(dt > 0.0 && off > 0.0) {
            return Err(bad());
        }
        let off = off.sqrt();
        // from the sphere's centre towards the tube's, and square to it
        let (ux, uy) = (g.major / gap, -sh / gap);
        let h0 = (from - g.centre).dot(g.axis);
        let at = |sign: f64| {
            [
                along * ux - sign * off * uy,
                sh + along * uy + sign * off * ux,
            ]
        };
        let c = if h0 >= sh + along * uy {
            at(1.0)
        } else {
            at(-1.0)
        };
        let on_wall = {
            let k = g.minor / dt;
            [g.major + (c[0] - g.major) * k, c[1] * k]
        };
        let on_ball = {
            let k = big / ds;
            [c[0] * k, sh + (c[1] - sh) * k]
        };
        let edge_rho = {
            let w = from - g.centre;
            (w - g.axis * w.dot(g.axis)).length()
        };
        let contact = |p: [f64; 2], other: f64| -> Option<Contact> {
            let frame = Frame::new(g.centre + g.axis * p[1], g.axis, x)?;
            Some(Contact {
                curve: Curve::Circle(
                    Circle::new(frame, Length::from_mm(p[0]), Sense::Forward).ok()?,
                ),
                frame: base,
                radius: p[0],
                height: p[1],
                other,
                reach: 2.0 * (g.major + g.minor + big + sh.abs()),
                keep: [p[0] - edge_rho, p[1] - h0],
            })
        };
        let wall_at = contact(on_wall, 2.0 * g.major - on_wall[0]).ok_or_else(bad)?;
        let ball_at = contact(on_ball, -on_ball[0]).ok_or_else(bad)?;
        let ball_face = body
            .edge(first)
            .and_then(|e| e.fins().map(|f| f.face).find(|f| *f != g.face))
            .ok_or_else(bad)?;
        // the round's torus about the axis
        let round_at = Frame::new(g.centre + g.axis * c[1], g.axis, x).ok_or_else(bad)?;
        let round = Torus::new(
            round_at,
            Length::from_mm(c[0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .map_err(|_| bad())?;
        let torus = Surface::Torus(round);
        let tube = |p: [f64; 2]| wrap(fmath::atan2(p[1] - c[1], p[0] - c[0]));
        // the section's angles, radians: the seam's circle runs in them, the torus's own
        // parameters are turns
        let (v_wall, v_ball) = (tube(on_wall), tube(on_ball));

        let sides_from = self.draft.face(g.face).ok_or_else(bad)?.record().clone();
        let wall = self.clip(g.face, edges, &wall_at, first)?;
        let ball = self.clip(ball_face, edges, &ball_at, first)?;
        let vs = Extent1d::new(v_wall.min(v_ball), v_wall.max(v_ball)).ok_or_else(bad)?;
        let creases = self.creases(
            body,
            &wall,
            &torus,
            band(&round, vs).ok_or_else(bad)?,
            first,
        )?;

        // the round's loop: the wall's circle and the creases counterclockwise, the seam, the
        // sphere's circle back, the seam back
        let mut uses = Vec::new();
        let mut at = wall.start;
        let mut arcs = wall.arcs.iter().peekable();
        let mut left: Vec<&(Arc1, EdgeUse)> = creases.iter().collect();
        loop {
            if let Some(a) = arcs.next_if(|a| a.ends[0] == at) {
                uses.push(self.on(&torus, &wall_at.curve, a, Sense::Forward)?);
                at = a.ends[1];
            } else if let Some(k) = left.iter().position(|(a, _)| a.ends.contains(&at)) {
                let (a, u) = left.swap_remove(k);
                let forward = a.ends[0] == at;
                let mut u = u.clone();
                u.sense = if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                uses.push(u);
                at = if forward { a.ends[1] } else { a.ends[0] };
            } else {
                return Err(bad());
            }
            if at == wall.start {
                break;
            }
        }
        if arcs.next().is_some() || !left.is_empty() {
            return Err(bad());
        }
        // the seam: the section at the frame's x
        let y = Vec3::from(base.y());
        let section = Curve::Circle(
            Circle::new(
                Frame::new(g.centre + g.axis * c[1] + x * c[0], y * -1.0, x).ok_or_else(bad)?,
                Length::from_mm(r),
                Sense::Forward,
            )
            .map_err(|_| bad())?,
        );
        let from_wall = v_wall < v_ball;
        let ends = if from_wall {
            [wall.start, ball.start]
        } else {
            [ball.start, wall.start]
        };
        let seam = self.edge(&section, vs, ends, Origin::Edge(first))?;
        let (down, up) = if from_wall {
            (Sense::Forward, Sense::Reversed)
        } else {
            (Sense::Reversed, Sense::Forward)
        };
        uses.push(self.on(&torus, &section, &seam, down)?);
        for a in ball.arcs.iter().rev() {
            uses.push(self.on(&torus, &ball_at.curve, a, Sense::Reversed)?);
        }
        uses.push(self.on(&torus, &section, &seam, up)?);
        if !crate::insert::fit_loop(&mut uses, 0, &torus.domain()) {
            return Err(bad());
        }
        crate::insert::turn_outer(&mut uses, &torus, g.face)?;
        // the side: the wall's, where the two touch
        let a = wall.arcs.first().ok_or_else(bad)?;
        let normal = |s: &Surface, u: &EdgeUse| match &u.geom {
            UseGeom::Pcurve { curve, .. } => s.normal(curve.point(a.over.mid()), ABOVE),
            UseGeom::Point(_) => None,
        };
        let here = self.on(&torus, &wall_at.curve, a, Sense::Forward)?;
        let there = self.on(&sides_from.surface, &wall_at.curve, a, Sense::Forward)?;
        let (Some(here), Some(there)) =
            (normal(&torus, &here), normal(&sides_from.surface, &there))
        else {
            return Err(InsertError::Side { edge: first });
        };
        let [front, back] = sides_from.sides;
        let sides = if Vec3::from(here).dot(Vec3::from(there)) >= 0.0 {
            [front, back]
        } else {
            [back, front]
        };
        let id = self
            .draft
            .add_face(FaceRecord::new(torus, sides, vec![LoopRecord::new(uses)]))?;
        self.draft.derive(id, Origin::Edge(first))?;
        // what no face uses any more
        let gone: Vec<EdgeId> = edges
            .iter()
            .chain(&wall.dropped)
            .chain(&ball.dropped)
            .copied()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mut ends = BTreeSet::new();
        for e in gone {
            ends.extend(self.draft.edge(e).ok_or_else(bad)?.ends());
            self.draft.remove_edge(e).ok_or_else(bad)?;
        }
        for v in ends {
            if self
                .draft
                .vertex(v)
                .is_some_and(|v| v.edges().next().is_none())
            {
                self.draft.remove_vertex(v).ok_or_else(bad)?;
            }
        }
        Ok(id)
    }

    fn edge(
        &mut self,
        curve: &Curve,
        over: Extent1d,
        ends: [VertexId; 2],
        from: Origin,
    ) -> Result<Arc1, InsertError> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            ends,
        ))?;
        self.draft.derive(id, from)?;
        Ok(Arc1 { id, ends, over })
    }

    /// The use of `a`, an arc of `curve`, on `surface`.
    fn on(
        &mut self,
        surface: &Surface,
        curve: &Curve,
        a: &Arc1,
        sense: Sense,
    ) -> Result<EdgeUse, InsertError> {
        let fit = fit_pcurve(
            curve,
            surface,
            a.over,
            PcurveAim::within(self.tol),
            self.cx.doc.resolution(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            PcurveFitError::Exhausted(x) => InsertError::Exhausted(x),
            PcurveFitError::Stopped => InsertError::Stopped,
            _ => self.bad.clone(),
        })?;
        let mut u = EdgeUse::new(
            a.id,
            sense,
            UseGeom::Pcurve {
                curve: fit.curve(),
                interval: a.over,
            },
        );
        if let PcurveFit::Fitted(f) = &fit {
            u.bound = crate::insert::use_bound(Some(f.bound)).map_err(|_| self.bad.clone())?;
        }
        Ok(u)
    }

    /// Cuts `face` along the contact circle `at`, whose kept side takes the loops: the face's
    /// edges are split where they cross the circle, the pieces short of it go, and the
    /// circle's arcs on the face close the loops left. A face left in several loops over a
    /// broken rim is one face each.
    fn clip(
        &mut self,
        face: FaceId,
        junction: &[EdgeId],
        at: &Contact,
        first: EdgeId,
    ) -> Result<Clipped, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mine: BTreeSet<EdgeId> = {
            let f = self.draft.face(face).ok_or_else(bad)?;
            f.record()
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge))
                .filter(|e| !junction.contains(e))
                .collect()
        };
        let mut marks: Vec<(f64, VertexId)> = Vec::new();
        let mut dropped: Vec<EdgeId> = Vec::new();
        // the azimuths over which the circle runs off the face, over the rim: middle and ends
        let mut off: Vec<[f64; 3]> = Vec::new();
        for e in mine {
            let Some(EdgeShape::Curve { curve, interval }) =
                self.draft.edge(e).map(|x| x.geometry().shape.clone())
            else {
                continue;
            };
            let res = self.cx.doc.resolution();
            let roots =
                crossings(&curve, interval, at, res, self.budget, self.cx.stop)?.ok_or_else(bad)?;
            let mut knots = vec![interval.min()];
            knots.extend(&roots);
            knots.push(interval.max());
            let rim = self
                .draft
                .edge(e)
                .is_some_and(|x| x.fins().any(|f| f.face != face));
            // cut from the far end, so the edge itself stays the first piece
            let mut ids = Vec::with_capacity(knots.len());
            for t in roots.iter().rev() {
                let (v, tail) = self.draft.split_edge(e, *t).map_err(|_| self.bad.clone())?;
                marks.push((at.azimuth(curve.point(*t)), v));
                ids.push(tail);
            }
            ids.push(e);
            ids.reverse();
            for (id, k) in ids.into_iter().zip(knots.windows(2)) {
                let &[a, b] = k else { continue };
                if at.side(curve.point(0.5 * (a + b))) >= 0.0 {
                    continue;
                }
                dropped.push(id);
                if rim {
                    off.push([0.5 * (a + b), a, b].map(|t| at.azimuth(curve.point(t))));
                }
            }
        }
        marks.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the round's seam, at azimuth 0: a vertex there already, or a new one
        let close = |a: f64| near(a).abs() * at.radius <= self.tol;
        let start = if let Some(k) = marks.iter().position(|m| close(m.0)) {
            marks.remove(k).1
        } else {
            self.draft
                .add_vertex(VertexRecord::new(at.curve.point(0.0)))?
        };
        let mut knots = vec![(0.0, start)];
        knots.extend(marks);
        knots.push((TAU, start));
        let mut arcs = Vec::new();
        for k in knots.windows(2) {
            let &[(a, va), (b, vb)] = k else { continue };
            let m = 0.5 * (a + b);
            let past = off.iter().any(|&[c, p, q]| {
                let (d, p, q) = (near(m - c), near(p - c), near(q - c));
                // the wall's seam cuts the rim where the arc's middle may lie: a tie is within
                p.min(q) - 1e-9 <= d && d <= p.max(q) + 1e-9
            });
            if past {
                continue;
            }
            let over = Extent1d::new(a, b).ok_or_else(|| self.bad.clone())?;
            arcs.push(self.edge(&at.curve, over, [va, vb], Origin::Edge(first))?);
        }
        self.reloop(face, junction, at, &arcs, &dropped, !off.is_empty())?;
        Ok(Clipped {
            arcs,
            start,
            dropped,
        })
    }

    /// Closes `face`'s kept uses with the circle's `arcs`, run in the sense of the edge they
    /// replace.
    fn reloop(
        &mut self,
        face: FaceId,
        junction: &[EdgeId],
        at: &Contact,
        arcs: &[Arc1],
        dropped: &[EdgeId],
        broken: bool,
    ) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let rec = self.draft.face(face).ok_or_else(bad)?.record().clone();
        // the way round the axis the edge's uses run here
        let turn = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .find(|u| junction.contains(&u.edge))
            .and_then(|u| {
                let e = self.draft.edge(u.edge)?;
                let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                    return None;
                };
                let m = interval.mid();
                let d = (interval.max() - m) * 0.125;
                let up = near(at.azimuth(curve.point(m + d)) - at.azimuth(curve.point(m))) > 0.0;
                Some(up == (u.sense == Sense::Forward))
            })
            .ok_or_else(bad)?;
        let sense = if turn {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        // each item: its use, its ends in that use's sense, and the item after it in its loop
        // where that is kept
        let mut items: Vec<(EdgeUse, [VertexId; 2], Option<usize>)> = Vec::new();
        for l in &rec.loops {
            let n = l.uses.len();
            let base = items.len();
            let kept: Vec<bool> = l
                .uses
                .iter()
                .map(|u| !junction.contains(&u.edge) && !dropped.contains(&u.edge))
                .collect();
            let mut place = Vec::with_capacity(n);
            let mut next = base;
            for k in &kept {
                place.push(k.then_some(next));
                next += usize::from(*k);
            }
            for (k, u) in l.uses.iter().enumerate() {
                if !kept.get(k).copied().unwrap_or(false) {
                    continue;
                }
                let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                let ends = if u.sense == Sense::Forward {
                    [a, b]
                } else {
                    [b, a]
                };
                items.push((u.clone(), ends, place.get((k + 1) % n).copied().flatten()));
            }
        }
        let old = items.len();
        for a in arcs {
            let u = self.on(&rec.surface, &at.curve, a, sense)?;
            let ends = if turn { a.ends } else { [a.ends[1], a.ends[0]] };
            items.push((u, ends, None));
        }
        let mut free: BTreeSet<usize> = (0..items.len()).collect();
        let mut loops: Vec<LoopRecord> = Vec::new();
        while let Some(head) = free.pop_first() {
            let mut lp = Vec::new();
            let mut k = head;
            loop {
                let (u, ends, after) = items.get(k).ok_or_else(bad)?;
                lp.push(u.clone());
                let starts = |j: &usize| items.get(*j).is_some_and(|x| x.1[0] == ends[1]);
                // a kept use runs on in its loop, or onto the circle; an arc onto a kept use
                // that leaves the circle, or the next arc
                let next = after.or_else(|| {
                    let on_arc = (old..items.len()).find(starts);
                    let on_kept = (0..old)
                        .find(|j| starts(j) && !items.iter().take(old).any(|x| x.2 == Some(*j)));
                    if k < old { on_arc } else { on_kept.or(on_arc) }
                });
                let next = next.ok_or_else(bad)?;
                if next == head {
                    break;
                }
                if !free.remove(&next) {
                    return Err(bad());
                }
                k = next;
            }
            if !crate::insert::fit_loop(&mut lp, 0, &rec.surface.domain()) {
                return Err(bad());
            }
            loops.push(LoopRecord::new(lp));
        }
        if !broken {
            return self
                .draft
                .edit_face(face, |r| r.loops = loops)
                .ok_or_else(|| self.bad.clone());
        }
        let mut loops = loops.into_iter();
        let kept = loops.next().ok_or_else(bad)?;
        self.draft
            .edit_face(face, |r| r.loops = vec![kept])
            .ok_or_else(|| self.bad.clone())?;
        for l in loops {
            let mut r = rec.clone();
            r.loops = vec![l];
            let id = self.draft.add_face(r)?;
            self.draft.derive(id, Origin::Face(face))?;
        }
        Ok(())
    }

    /// The outer faces' new edges: each run of the rim's dropped pieces in an outer face's
    /// loop replaced by the round's section with that face. Each with its use on the round.
    fn creases(
        &mut self,
        body: &Brep,
        wall: &Clipped,
        torus: &Surface,
        band: Extent2d,
        first: EdgeId,
    ) -> Result<Vec<(Arc1, EdgeUse)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let outer: BTreeSet<FaceId> = wall
            .dropped
            .iter()
            .filter_map(|e| self.draft.edge(*e))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        let mut out = Vec::new();
        for f in outer {
            let rec = self.draft.face(f).ok_or_else(bad)?.record().clone();
            let mut loops = rec.loops.clone();
            for l in &mut loops {
                let gone = |u: &EdgeUse| wall.dropped.contains(&u.edge);
                if !l.uses.iter().any(gone) {
                    continue;
                }
                let k = l.uses.iter().position(|u| !gone(u)).ok_or_else(bad)?;
                l.uses.rotate_left(k);
                let mut put: Vec<EdgeUse> = Vec::with_capacity(l.uses.len());
                let mut run: Option<[VertexId; 2]> = None;
                // one more turn than uses, to close a run at the loop's end
                for u in l.uses.iter().map(Some).chain([None]) {
                    if let Some(u) = u.filter(|u| gone(u)) {
                        let [a, b] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                        let [a, b] = if u.sense == Sense::Forward {
                            [a, b]
                        } else {
                            [b, a]
                        };
                        run = Some([run.map_or(a, |r| r[0]), b]);
                        continue;
                    }
                    if let Some(ends) = run.take() {
                        let (arc, on_round, on_face) =
                            self.crease(body, [torus, &rec.surface], band, f, ends, first)?;
                        out.push((arc, on_round));
                        put.push(on_face);
                    }
                    put.extend(u.cloned());
                }
                if !crate::insert::fit_loop(&mut put, 0, &rec.surface.domain()) {
                    return Err(bad());
                }
                l.uses = put;
            }
            self.draft
                .edit_face(f, |r| r.loops = loops)
                .ok_or_else(|| self.bad.clone())?;
        }
        Ok(out)
    }

    /// The round's section with the outer face `f` between `ends` (in its loop's sense): the
    /// edge, its use on the round and its use on the face.
    fn crease(
        &mut self,
        body: &Brep,
        [torus, surface]: [&Surface; 2],
        band: Extent2d,
        f: FaceId,
        ends: [VertexId; 2],
        first: EdgeId,
    ) -> Result<(Arc1, EdgeUse, EdgeUse), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let res = self.cx.doc.resolution();
        let floor = Accuracy::new(res.zone()).ok_or_else(bad)?;
        let (fbox, acc) = {
            let face = self.draft.face(f).ok_or_else(bad)?;
            (
                face.uv_box().ok_or_else(bad)?,
                body.face(f)
                    .and_then(scx_brep::Face::accuracy)
                    .unwrap_or(floor),
            )
        };
        // the section dips past the rim's piece, by less than the round's own size: a plane is
        // cut on past its face
        let fbox = match (surface, torus) {
            (Surface::Plane(_), Surface::Torus(t)) => {
                let d = 2.0 * t.minor().mm();
                Extent2d::from_bounds(
                    fbox.x_min() - d,
                    fbox.y_min() - d,
                    fbox.x_max() + d,
                    fbox.y_max() + d,
                )
                .ok_or_else(bad)?
            }
            _ => fbox,
        };
        let traced = scx_ssi::general::intersect(
            torus,
            &band,
            surface,
            &fbox,
            [floor, acc],
            res,
            res.approx(),
            self.budget,
            self.cx.stop,
        )
        .map_err(|e| match e {
            scx_ssi::SsiError::Budget(x) => InsertError::Exhausted(x),
            scx_ssi::SsiError::Stopped => InsertError::Stopped,
            _ => bad(),
        })?;
        let place = |v: VertexId| self.draft.vertex(v).map(scx_brep::Vertex::point);
        let (Some(p), Some(q)) = (place(ends[0]), place(ends[1])) else {
            return Err(bad());
        };
        for b in &traced.branches {
            let d = b.curve.domain();
            let over = Extent1d::new(d.min(), d.max()).ok_or_else(bad)?;
            let curve = Curve::Nurbs(Arc::clone(&b.curve));
            let (s, e) = (curve.point(d.min()), curve.point(d.max()));
            let stated = b.certificate.curve.cert(Reads::NONE);
            // only which branch it is and which way it runs; the vertices cover the gaps. The rim's
            // curve crosses the contact circle at a shallow angle, so its own error is
            // several times larger along the circle
            let reach = 8.0 * res.zone().mm() + stated.bound.mm();
            let fits =
                |x: Point3, y: Point3| (x - s).length() <= reach && (y - e).length() <= reach;
            let forward = if fits(p, q) {
                true
            } else if fits(q, p) {
                false
            } else {
                continue;
            };
            let own = if forward { ends } else { [ends[1], ends[0]] };
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: over,
                },
                own,
            );
            g.accuracy = Accuracy::new(stated.bound).map(|acc| {
                Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(stated),
                })
            });
            let id = self.draft.add_edge(g)?;
            self.draft.derive(id, Origin::Edge(first))?;
            let [on_round, on_face] = &b.pcurves;
            let on = |k: usize,
                      pcurve: &scx_curve::Curve2,
                      sense: Sense|
             -> Result<EdgeUse, InsertError> {
                let mut u = EdgeUse::new(
                    id,
                    sense,
                    UseGeom::Pcurve {
                        curve: pcurve.clone(),
                        interval: over,
                    },
                );
                if let Some(scx_ssi::general::OnSurface::Within(w)) =
                    b.certificate.on_surface.get(k)
                    && w.mm() > self.tol
                {
                    u.bound = crate::insert::use_bound(Some(w.mm() * (1.0 + f64::EPSILON)))
                        .map_err(|_| self.bad.clone())?;
                }
                Ok(u)
            };
            let along = if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let arc = Arc1 {
                id,
                ends: own,
                over,
            };
            return Ok((
                arc,
                on(0, on_round, Sense::Forward)?,
                on(1, on_face, along)?,
            ));
        }
        Err(bad())
    }
}

/// The torus's whole turn about its axis between the section's angles `vs` (radians), in the
/// torus's own parameters, which are turns.
fn band(t: &Torus, vs: Extent1d) -> Option<Extent2d> {
    let [lo, hi] = [vs.min(), vs.max()].map(|v| t.from_step(Point2::new(0.0, v)).y);
    Extent2d::from_bounds(0.0, lo, 1.0, hi)
}

/// Where the edge `curve` over `interval`, on the circle's face, crosses the contact circle,
/// ascending: its crossings of the circle's plane, every one certified
/// ([`scx_surface::intersect_curve`]), on the circle's side of the face's meridian. `None`
/// where the edge touches that plane or lies in it, or a root is not decided.
fn crossings(
    curve: &Curve,
    interval: Extent1d,
    at: &Contact,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<f64>>, InsertError> {
    let Curve::Circle(c) = &at.curve else {
        return Ok(None);
    };
    let level = Surface::Plane(Plane::new(*c.frame()));
    let Some(over) = Extent2d::from_bounds(-at.reach, -at.reach, at.reach, at.reach) else {
        return Ok(None);
    };
    let hits = match intersect_curve(curve, &interval, &level, &over, res, budget, stop) {
        Ok(h) => h,
        Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let tol = res.approx().mm();
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    let mut out = Vec::with_capacity(hits.len());
    for h in hits {
        let CurveSurfaceHit::Point {
            t, point, contact, ..
        } = h
        else {
            return Ok(None);
        };
        // the plane meets the face's meridian twice: the other point is not the circle's
        let ([rho, _], _) = at.meridian(point);
        if (rho - at.radius).abs() >= (rho - at.other).abs() {
            continue;
        }
        // a crossing at the edge's own end splits nothing
        if ends.iter().any(|e| (point - *e).length() <= tol) {
            continue;
        }
        if contact != Meets::Crossing {
            return Ok(None);
        }
        out.push(t);
    }
    Ok(Some(out))
}
