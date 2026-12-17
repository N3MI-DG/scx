// Written for solidcorex. Apache-2.0.
//! A trimmed edge of a one-face sheet on a curved analytic surface whose curves at a distance
//! have no closed form (an ellipse or a NURBS curve on a cylinder, cone, sphere or torus),
//! grown by growing the trim within the surface: the pin's
//! `topology::brep::trim_extend::curved::extend_trim_on_surface`, its `trimmed`, `corner`,
//! `offset_by_pieces`, `geodesic`, `piece` and `crosses_itself`, on a surface that needs no
//! continuation (an analytic surface is itself past any box, so the pin's `sides_crossed` is
//! empty and the face keeps its surface).
//!
//! - The picked edge moves `by` outward across the surface to its geodesic offset
//!   ([`scx_surface::geodesic_offset`]), measured at the stations' span middles and quarter
//!   points ([`scx_surface::geodesic_offset_between`]) within a tenth of the tolerance.
//! - Each neighbour is carried on along the geodesic leaving its end along its end tangent
//!   ([`scx_surface::geodesic_from`], [`REACH`] times the distance long, within the work box's
//!   part of the surface) to where it meets the moved edge: the moved edge's end where the
//!   geodesic passes through it, else where it crosses the moved edge, else where it crosses
//!   the moved edge carried on past its end along its own geodesic, which is then added as an
//!   edge from the moved end to the corner (on a cylinder a helix). The crossings are
//!   [`Curve::meetings_under`] (scx's `global_curve_intersect`, the pin's `intersect_curves`).
//! - A straight neighbour whose carried piece is straight too (a ruling) is lengthened to the
//!   corner. A curved neighbour (kept, its carried piece added as an edge of its own in the
//!   pin) is [`ExtendUnsupported::Neighbour`] here.
//! - A grown trim crossing its own outline is [`ExtendRefusal::Crosses`]; an offset that folds
//!   over itself (the distance past the edge's radius of curvature on the surface) is
//!   [`ExtendRefusal::Folds`].
//!
//! Sampled: the offset and the geodesics are measured, not proved (owing
//! [`Owed::GeodesicOffset`], pending), and so are crossings of the meetings' sampled arm under
//! [`Proofs::Sample`].
//!
//! Differences from the pin, in scx idiom: the outward side is read from the face's use of the
//! edge (the face lies to the left of its uses, as [`Grow::outward`] reads it) where the pin
//! reads the loop's winding (`winds_left`); the geodesics run within the work box's part of
//! the surface ([`Work::extent`](crate::replace::Work)) where the pin grows the surface's box
//! by `GROWTH` times the distance; the crossings use the body's intersection tolerance where
//! the pin's `intersect_curves` uses its fixed `0.001`. The pin's proved bound on the moved
//! edge's distance from the surface (`moved_edge_gap`) is the Prove arm still owed; an edge
//! with joints where it is at most once differentiable (pieces the pin offsets apart and
//! joins) is [`ExtendUnsupported::Offset`] until the join is ported.

use super::{
    Added, BTreeMap, BTreeSet, Basis, Curve, EdgeId, EdgeShape, Entity, ExtendRefusal,
    ExtendUnsupported, Extent1d, FaceId, Grow, Length, Line, LocalDefect, LocalError, Owing, Plan,
    Point3, Sense, Surface, Vec3, VertexId, absent, slot,
};
use scx_num::cert::{Owed, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::invert::Inversion;
use scx_nurbs::Approach;
use scx_surface::{
    GeodesicOffsetError, Side, geodesic_end, geodesic_from, geodesic_offset,
    geodesic_offset_between,
};

/// How long, as a multiple of the distance, the geodesics are that a neighbour and the moved
/// edge's ends are carried along to find a corner (the pin's `trim_extend::curved::REACH`): a
/// neighbour meeting the moved edge at an angle `a` meets it `distance / sin a` from where it
/// leaves the face, so 2 finds every corner whose neighbour meets it at 30 degrees or more.
pub(super) const REACH: f64 = 2.0;

/// Whether `sheet`'s picked edge takes this route (module docs), chosen up front from the
/// geometry: one face, on a cylinder, cone, sphere or torus, one edge picked, its curve neither
/// a line nor a circle (those [`Grow::wall`] moves in closed form, or refuses).
pub(super) fn takes_curved_trim(sheet: &scx_brep::Brep, picked: &BTreeSet<EdgeId>) -> bool {
    let mut faces = sheet.faces();
    let (Some(f), None) = (faces.next(), faces.next()) else {
        return false;
    };
    let mut it = picked.iter();
    let (Some(&e), None) = (it.next(), it.next()) else {
        return false;
    };
    let curved = matches!(
        f.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    );
    let free_kind = sheet.edge(e).is_some_and(|x| {
        matches!(
            &x.geometry().shape,
            EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_) | Curve::Circle(_))
        )
    });
    curved && free_kind
}

/// One end of the grown trim (the pin's `Corner`): where the carried neighbour meets the moved
/// edge, its parameter on the moved edge there (`None` where it meets the moved edge's own
/// carried end), the neighbour's carried piece (run from the neighbour's end) and the piece the
/// moved edge is carried on by (run from its end), if any.
struct Corner {
    point: Point3,
    t: Option<f64>,
    carried: (Curve, Extent1d),
    added: Option<(Curve, Extent1d)>,
}

/// A use of the face's outer loop: its edge, its curve over its interval and its sense.
#[derive(Clone)]
struct Run {
    edge: EdgeId,
    curve: Curve,
    over: Extent1d,
    sense: Sense,
    from: VertexId,
    to: VertexId,
}

impl Run {
    /// The unit direction the loop runs along the edge at its start (`at_end` false) or end.
    fn direction(&self, at_end: bool) -> Option<Vec3> {
        let at_max = (self.sense == Sense::Forward) == at_end;
        let (t, side) = if at_max {
            (self.over.max(), Approach::Below)
        } else {
            (self.over.min(), Approach::Above)
        };
        let d = self.curve.jet::<1>(t, side).d[0] * self.sense.sign();
        d.normalized().map(scx_num::math::UnitVec3::as_vec)
    }
}

/// The bounded interval of a fitted curve (a geodesic's B-spline).
fn span(c: &Curve) -> Option<Extent1d> {
    match c.domain() {
        ParamDomain::Bounded(e) => Some(e),
        _ => None,
    }
}

/// Whether `c` over `over` is straight within `tol` (the pin's `trim_extend::is_straight`).
fn straight(c: &Curve, over: Extent1d, tol: f64) -> bool {
    matches!(c, Curve::Line(_)) || c.line_within(over, tol).is_some()
}

impl Grow<'_, '_> {
    /// The plan of the curved trim's growth (module docs; the pin's `extend_trim_on_surface`
    /// and `trimmed` where no side of the box is crossed).
    pub(super) fn curved_trim(
        &mut self,
        picked: &BTreeSet<EdgeId>,
        proofs: Proofs,
    ) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let e = super::one_pick(picked)?;
        let face = body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .fins()
            .next()
            .ok_or(ExtendRefusal::NotBoundary(e))?
            .face;
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        let s = f.surface().clone();
        let outer = f.loops().next().ok_or(ExtendUnsupported::Surface(face))?;
        let mut runs: Vec<Run> = Vec::new();
        for u in outer.uses() {
            let edge = u.record().edge;
            let x = body.edge(edge).ok_or_else(|| absent(edge.into()))?;
            let EdgeShape::Curve { curve, interval } = &x.geometry().shape else {
                return Err(ExtendUnsupported::Curve(edge).into());
            };
            runs.push(Run {
                edge,
                curve: curve.clone(),
                over: *interval,
                sense: u.sense(),
                from: u.start().id(),
                to: u.end().id(),
            });
        }
        // The edge on the outer loop once (a seam's two uses put the face on both its
        // sides), in a loop of three edges or more.
        let at = runs
            .iter()
            .position(|r| r.edge == e)
            .ok_or(ExtendUnsupported::Surface(face))?;
        let n = runs.len();
        let (Some(picked_run), Some(before), Some(after)) = (
            runs.get(at).cloned(),
            runs.get((at + n - 1) % n).cloned(),
            runs.get((at + 1) % n).cloned(),
        ) else {
            return Err(ExtendUnsupported::Surface(face).into());
        };
        if n < 3 || runs.iter().filter(|r| r.edge == e).count() > 1 {
            return Err(ExtendUnsupported::Vertex(picked_run.from).into());
        }
        let tol = self.work.tol;
        let d = self.d;
        let dom = self.work.extent(&s, &self.corners)?;

        // Outward: away from the face across the edge, as the use runs it; the offset's side
        // about the surface's normal and the curve's own direction.
        let out = self.outward(e, face)?;
        let mid = picked_run.over.mid();
        let tc = picked_run.curve.jet::<1>(mid, Approach::Above).d[0];
        let side = if out.n.as_vec().cross(tc).dot(out.o) > 0.0 {
            Side::Left
        } else {
            Side::Right
        };
        let moved = self.offset_once(&s, &dom, &picked_run, d, side, tol)?;
        let ivl = picked_run.over;
        let forward = picked_run.sense == Sense::Forward;
        // The moved edge's parameters at the loop's start and end of it, and the loop's sense.
        let (t_start, t_end, sign) = if forward {
            (ivl.min(), ivl.max(), 1.0)
        } else {
            (ivl.max(), ivl.min(), -1.0)
        };
        let (m0, d0) = self.geodesic_end_at(&s, &dom, &picked_run, t_start, d, side, tol)?;
        let (m1, d1) = self.geodesic_end_at(&s, &dom, &picked_run, t_end, d, side, tol)?;
        let point = |v: VertexId| -> Result<Point3, LocalError> {
            Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
        };
        let (v0, v1) = (picked_run.from, picked_run.to);
        let dir_before = before
            .direction(true)
            .ok_or(ExtendUnsupported::Vertex(v0))?;
        let dir_after = after
            .direction(false)
            .ok_or(ExtendUnsupported::Vertex(v1))?
            * -1.0;
        let c0 = self.corner(
            &s,
            &dom,
            (point(v0)?, dir_before),
            (&moved, ivl),
            (m0, t_start),
            d0 * -sign,
            proofs,
            (e, before.edge),
        )?;
        let c1 = self.corner(
            &s,
            &dom,
            (point(v1)?, dir_after),
            (&moved, ivl),
            (m1, t_end),
            d1 * sign,
            proofs,
            (e, after.edge),
        )?;
        let (a, z) = (c0.t.unwrap_or(t_start), c1.t.unwrap_or(t_end));
        // the corners in the loop's order along the moved edge
        if (z - a) * sign <= 0.0 {
            return Err(ExtendRefusal::Flips(e).into());
        }
        let piece = Extent1d::new(a.min(z), a.max(z)).ok_or(ExtendRefusal::Flips(e))?;

        let mut plan = Plan {
            vertices: BTreeMap::new(),
            added: Vec::new(),
            edges: BTreeMap::new(),
            faces: BTreeSet::from([face]),
            surfaces: BTreeMap::new(),
            fitted: BTreeSet::from([face]),
        };
        // The neighbours lengthened to the corners: straight, their carried pieces straight.
        for (run, c, v, far) in [(&before, &c0, v0, before.from), (&after, &c1, v1, after.to)] {
            if !(straight(&run.curve, run.over, tol) && straight(&c.carried.0, c.carried.1, tol)) {
                return Err(ExtendUnsupported::Neighbour(run.edge).into());
            }
            let other = point(far)?;
            // the edge keeps its curve's direction: from its first vertex to its second
            let (p, q) = if run.from == far {
                (other, c.point)
            } else {
                (c.point, other)
            };
            let (p, q) = if run.sense == Sense::Forward {
                (p, q)
            } else {
                (q, p)
            };
            let line: Curve = Line::through(p, q)?.into();
            let unit = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::NoBox)?;
            plan.edges.insert(run.edge, (line, unit));
            plan.vertices.insert(v, c.point);
        }
        // The moved edge between the corners, and its carried ends added from the corners.
        let mut fresh: Vec<(Curve, Extent1d)> = vec![(moved.clone(), piece)];
        for (c, v, m, n_edge) in [(&c0, v0, m0, before.edge), (&c1, v1, m1, after.edge)] {
            fresh.push(c.carried.clone());
            if let Some((curve, over)) = &c.added {
                fresh.push((curve.clone(), *over));
                plan.added.push(Added {
                    at: v,
                    to: m,
                    edge: e,
                    face,
                    slot: slot(body, face, n_edge, e, v)?,
                    curve: Some((curve.clone(), *over)),
                });
            }
        }
        plan.edges.insert(e, (moved, piece));
        // The grown trim must not cross its own outline (the pin's `crosses_itself`).
        let kept: Vec<(Curve, Extent1d)> = runs
            .iter()
            .filter(|r| r.edge != e && r.edge != before.edge && r.edge != after.edge)
            .map(|r| (r.curve.clone(), r.over))
            .collect();
        self.crosses_itself(&fresh, &kept, face, proofs)?;
        self.owed.push(Owing {
            owed: Owed::GeodesicOffset,
            at: Some(Entity::Face(face)),
            basis: Basis::Sampled {
                owed: Owed::GeodesicOffset,
            },
        });
        Ok(plan)
    }

    /// The pin's `offset_by_pieces` for an edge with no joint where it is at most once
    /// differentiable: its geodesic offset within a tenth of the tolerance, measured at the
    /// stations' span middles and quarter points.
    fn offset_once(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        run: &Run,
        d: f64,
        side: Side,
        tol: f64,
    ) -> Result<Curve, LocalError> {
        let e = run.edge;
        if let Curve::Nurbs(c) = &run.curve {
            // knots inside the interval where the curve is at most once differentiable
            let degree = c.degree();
            let knots = c.knots();
            let joint = knots.iter().enumerate().any(|(i, &k)| {
                let m = knots.iter().filter(|&&x| x == k).count();
                let first = i == 0 || knots.get(i - 1) != Some(&k);
                first && k > run.over.min() && k < run.over.max() && m + 1 >= degree
            });
            if joint {
                return Err(ExtendUnsupported::Offset(e).into());
            }
        }
        let (dd, t10) = (Length::from_mm(d), Length::from_mm(0.1 * tol));
        let off = geodesic_offset(
            s,
            dom,
            &run.curve,
            run.over,
            dd,
            side,
            t10,
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| offset_error(err, e))?;
        let between = geodesic_offset_between(
            s,
            dom,
            &run.curve,
            run.over,
            &off,
            dd,
            side,
            t10,
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| offset_error(err, e))?;
        #[allow(clippy::neg_cmp_op_on_partial_ord)] // refuses NaN too
        if !(off.worst.mm().max(between.mm()) <= 0.1 * tol) {
            return Err(ExtendUnsupported::Offset(e).into());
        }
        Ok(off.curve)
    }

    /// The moved edge's end at `t` and its direction there (the pin's `geodesic_end`).
    #[allow(clippy::too_many_arguments)] // the pin's inputs
    fn geodesic_end_at(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        run: &Run,
        t: f64,
        d: f64,
        side: Side,
        tol: f64,
    ) -> Result<(Point3, Vec3), LocalError> {
        geodesic_end(
            s,
            dom,
            &run.curve,
            t,
            Length::from_mm(d),
            side,
            Length::from_mm(0.1 * tol),
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| offset_error(err, run.edge))
    }

    /// The geodesic from `from` along `dir`, [`REACH`] times the distance long, within a tenth
    /// of the tolerance (the pin's `geodesic`), over its own arc length.
    fn geodesic(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        from: Point3,
        dir: Vec3,
        e: EdgeId,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let tol = self.work.tol;
        let g = geodesic_from(
            s,
            dom,
            from,
            dir,
            Length::from_mm(REACH * self.d),
            Length::from_mm(0.1 * tol),
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| offset_error(err, e))?;
        #[allow(clippy::neg_cmp_op_on_partial_ord)] // refuses NaN too
        if !(g.worst.mm() <= 0.1 * tol) {
            return Err(ExtendUnsupported::Offset(e).into());
        }
        let over = span(&g.curve).ok_or(ExtendUnsupported::Offset(e))?;
        Ok((g.curve, over))
    }

    /// The first point past `from` where `line` (run from `from`) meets `target` over
    /// `target_over` (the pin's `first_crossing`): the point, its parameter on `target` and on
    /// `line`. An overlap counts by its start, as the pin's intersector reports it.
    fn first_crossing(
        &mut self,
        line: (&Curve, Extent1d),
        target: (&Curve, Extent1d),
        from: Point3,
        proofs: Proofs,
    ) -> Result<Option<(Point3, f64, f64)>, LocalError> {
        let tol = self.work.tol;
        let found = line.0.meetings_under(
            proofs,
            line.1,
            target.0,
            target.1,
            tol,
            self.work.budget,
            self.work.stop,
        )?;
        if let Some(owed) = found.owed {
            self.owed.push(Owing {
                owed,
                at: None,
                basis: Basis::Sampled { owed },
            });
        }
        let mut best: Option<(Point3, f64, f64)> = None;
        for m in found.meets {
            let (t1, t2) = match m {
                scx_curve::Meeting::Point { t, .. } => (t[0], t[1]),
                scx_curve::Meeting::Overlap { over, reversed, .. } => (
                    over[0].min(),
                    if reversed {
                        over[1].max()
                    } else {
                        over[1].min()
                    },
                ),
            };
            let p = line.0.point(t1);
            if p.distance(from) > tol && best.is_none_or(|(_, _, b)| t1 < b) {
                best = Some((p, t2, t1));
            }
        }
        Ok(best)
    }

    /// The corner where the neighbour ending at `from`, carried along its geodesic in `dir`,
    /// first meets the moved edge carried on past its end `end` (at `end_t`) along its geodesic
    /// in `away` (the pin's `corner`, module docs). `edges`: the picked edge and the neighbour.
    #[allow(clippy::too_many_arguments)] // the pin's inputs, plus the mode and the edges named
    fn corner(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        (from, dir): (Point3, Vec3),
        moved: (&Curve, Extent1d),
        (end, end_t): (Point3, f64),
        away: Vec3,
        proofs: Proofs,
        (e, nb): (EdgeId, EdgeId),
    ) -> Result<Corner, LocalError> {
        let tol = self.work.tol;
        let (line, over) = self.geodesic(s, dom, from, dir, nb)?;
        let piece = |to: f64| -> Result<(Curve, Extent1d), LocalError> {
            let o = Extent1d::new(over.min(), to).ok_or(ExtendRefusal::NeverMeets(nb))?;
            Ok((line.clone(), o))
        };
        // the moved edge's end on the neighbour's line: the line touches it there
        if let Inversion::Inside(foot) = self.work.foot_within(&line, end, Some(&over))?
            && foot.distance <= tol
            && foot.at - over.min() > tol
        {
            return Ok(Corner {
                point: end,
                t: Some(end_t),
                carried: piece(foot.at)?,
                added: None,
            });
        }
        if let Some((p, t, along)) = self.first_crossing((&line, over), moved, from, proofs)? {
            return Ok(Corner {
                point: p,
                t: Some(t),
                carried: piece(along)?,
                added: None,
            });
        }
        let (on, on_over) = self.geodesic(s, dom, end, away, e)?;
        let Some((p, t_on, along)) =
            self.first_crossing((&line, over), (&on, on_over), from, proofs)?
        else {
            return Err(ExtendRefusal::NeverMeets(nb).into());
        };
        // the neighbour meets the moved edge at its end (within the tolerance)
        if p.distance(end) <= tol || t_on - on_over.min() <= tol {
            return Ok(Corner {
                point: end,
                t: Some(end_t),
                carried: piece(along)?,
                added: None,
            });
        }
        let added = Extent1d::new(on_over.min(), t_on).ok_or(ExtendRefusal::NeverMeets(nb))?;
        Ok(Corner {
            point: p,
            t: None,
            carried: piece(along)?,
            added: Some((on, added)),
        })
    }

    /// Whether a new curve of the grown outer loop crosses another of its curves anywhere but
    /// at an end the two share (the pin's `crosses_itself`): each new curve against every other
    /// new one once and every kept one. Ends within ten tolerances are shared, as the pin's
    /// face constructor merges the loop's vertices.
    fn crosses_itself(
        &mut self,
        fresh: &[(Curve, Extent1d)],
        kept: &[(Curve, Extent1d)],
        face: FaceId,
        proofs: Proofs,
    ) -> Result<(), LocalError> {
        let tol = self.work.tol;
        let ends = |(c, o): &(Curve, Extent1d)| [c.point(o.min()), c.point(o.max())];
        let near = |p: Point3, q: Point3| p.distance(q) <= 10.0 * tol;
        for (i, a) in fresh.iter().enumerate() {
            let ea = ends(a);
            for b in fresh.iter().skip(i + 1).chain(kept) {
                let eb = ends(b);
                let shared: Vec<Point3> = ea
                    .iter()
                    .filter(|p| eb.iter().any(|q| near(**p, *q)))
                    .copied()
                    .collect();
                let found = a.0.meetings_under(
                    proofs,
                    a.1,
                    &b.0,
                    b.1,
                    tol,
                    self.work.budget,
                    self.work.stop,
                )?;
                let off = |p: Point3| !shared.iter().any(|q| near(p, *q));
                let crosses = found.meets.iter().any(|m| match *m {
                    scx_curve::Meeting::Point { t, .. } => off(a.0.point(t[0])),
                    scx_curve::Meeting::Overlap { over, .. } => {
                        off(a.0.point(over[0].min())) || off(a.0.point(over[0].max()))
                    }
                });
                if crosses {
                    return Err(ExtendRefusal::Crosses(face).into());
                }
            }
        }
        Ok(())
    }
}

/// A geodesic offset's or geodesic's refusal as the extension's: an offset folding over itself
/// is [`ExtendRefusal::Folds`], a stop is [`LocalError::Stopped`], any other no offset built.
#[allow(clippy::needless_pass_by_value)] // taken from `map_err`
fn offset_error(err: GeodesicOffsetError, e: EdgeId) -> LocalError {
    match err {
        GeodesicOffsetError::Folds => ExtendRefusal::Folds(e).into(),
        GeodesicOffsetError::Surface(s) => LocalError::from(s),
        _ => ExtendUnsupported::Offset(e).into(),
    }
}
