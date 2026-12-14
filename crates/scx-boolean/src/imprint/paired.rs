// Written for solidcorex. Apache-2.0.
//! Two sections of one face lying within coincidence of each other (`PF3976`): where a face
//! of one operand cuts two faces of the other that lie within coincidence of each other
//! along a stretch, its two sections there are one edge (Brett's sub-resolution ruling,
//! 12-10, clause (a): entities within `max(res, acc1, acc2)` coincide; coordinator 12-14:
//! an exact touch, no warning).
//!
//! The case: a rod lying on a cone's ruling, united with it (their touch is the four-fin
//! edge along the ruling), then cut by a box whose face stands `d` off the ruling, keeping
//! the side away from it. The box's face meets the cone's wall in a hyperbola and the rod's
//! wall in a line beside it; the walls part as `1.9 x^2 / 2` off the ruling, so the two
//! sections stand under `1e-6` apart at `d = 1e-3`, `3.8e-6` at `2e-3`. Kept apart, the
//! sliver of the box's face between them is dropped (it lies outside both), and the cone's
//! part and the rod's part are two shells within the tolerance of each other with no
//! shared topology (`ShellsTouch`). Folded, the one edge bounds the cone's wall, the rod's
//! wall and the box face's two caps, an edge of four fins as the parts' sole link, as the
//! union's ruling edge was.
//!
//! The shorter section is kept whole; the longer is cut where the kept one's ends stand
//! beside it (at its foot of each, the kept end's vertex), and its piece between is folded
//! into the kept one ([`Build::fold`]) where every point of it is proved within the two
//! edges' coincidence of the kept one ([`super::doubled::near`]). The kept edge records the
//! measured bound (clause (d)), at least what it recorded before. The fold is made only
//! where the radial readers will put the two walls about the one edge in the order the
//! sections stood in on the face, on every side of it the selection keeps
//! ([`Build::walls_in_order`]): otherwise the sectors about the edge disagree with the cells
//! either side, and the two sections are left as they were. That order is read at three
//! points of the kept section, a sampled decision (the site `WallsOrder`, Owed 212): the
//! folds are made under `Proofs::Sample` only and marked decided; under Prove and Defer the
//! sections stay apart ([`Build::paired`]).

use std::collections::BTreeMap;

use scx_brep::radial_tie::{CURVATURE_SLACK, Leave, lens_tied};
use scx_brep::{EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, Origin, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Licence};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::invert::Inversion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::Contact;
use scx_surface::Surface;

use super::doubled::near;
use super::{Build, draft_defect, record_gap};
use crate::classify::material_back;
use crate::contact::Refusal;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use crate::faceface::FaceFace;
use crate::geom::{Side, recorded, surface_foot};
use crate::mouth::Pinch;

/// Two faces leaving an edge closer than this, in radians, leave it in one direction: the
/// radial readers' own (`scx_brep`'s radial order).
const TIED: f64 = 1e-9;

/// A section's edge, with the face of the other operand it cuts besides the one it is
/// listed under, and its two faces as stage 4 gives them (`a`'s, then `b`'s).
#[derive(Clone, Copy, Debug)]
struct Listed {
    edge: EdgeId,
    on: (Side, FaceId),
    other: (Side, FaceId),
    faces: [FaceId; 2],
}

/// How the two walls leave the folded edge at a point of it ([`Build::walls_in_order`]):
/// the signed angle from the kept section's wall to the other's, and whether the selection
/// keeps the walls on the side where they close toward each other.
#[derive(Clone, Copy, Debug)]
struct Leaving {
    angle: f64,
    kept: bool,
}

/// Where the longer section is cut for one of the kept one's ends: at its own end (the
/// two share that vertex), or at a parameter inside it.
#[derive(Clone, Copy, Debug)]
enum Cut {
    End,
    At(f64),
}

impl Build<'_> {
    /// Folds each section into another of the same face that it lies within coincidence
    /// of (module docs), where the walls' order is read (the decision site `WallsOrder`,
    /// Owed 212): under `Proofs::Sample` at three points of the kept section
    /// ([`sampled::paired`]), the folded edges recorded `Basis::Decided` (and warned); under
    /// Prove and Defer no fold is made, the sections left as the stages before left them,
    /// since the order is not proved over the whole edge.
    ///
    /// # Errors
    ///
    /// The budget's, the stop's, or a defect of the draft or a curve's search.
    pub(super) fn paired(
        &mut self,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let proofs = self.proofs;
        let mut decided = None;
        let folded = proofs
            .fork_decision(
                DecisionSite::WallsOrder,
                &mut (&mut *budget, stop),
                (&mut *self, ff, pinch),
                |_, _| Ok(Vec::new()),
                |run, li, (b, ff, pinch)| sampled::paired(li, b, ff, pinch, run),
            )
            .map_err(Refusal::into_inner)?
            .settle_with(|m| decided = Some(m.site().basis()));
        if let Some(basis) = decided
            && !folded.is_empty()
        {
            self.decided.push((basis, folded));
        }
        Ok(())
    }

    /// [`Build::paired`]'s sampled arm: each fold made, its kept edge in the list returned.
    // perf: added work (PF3976): per face cut by two or more transversal sections of the
    // other operand's different faces, for each pair, the feet of the shorter's two ends on
    // the longer (a closed form for a line or conic, a budgeted search on a NURBS curve);
    // only a pair whose both feet stand within the coincidence runs the nearness proof.
    // Under Sample only (`WallsOrder`): up to +6.6M instructions on a cut beside a rod's
    // touch with a cone, 0.62x the pin's op there (88 "PF3945 + PF3976 as built").
    fn paired_read(
        &mut self,
        licence: &Licence<'_>,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<EdgeId>, BooleanError> {
        let mut on: BTreeMap<(Side, FaceId), Vec<Listed>> = BTreeMap::new();
        for (s, &edge) in ff.sections.iter().zip(&self.sections) {
            if s.contact == Contact::Tangent || self.folded.binary_search(&edge).is_ok() {
                continue;
            }
            let [fa, fb] = s.faces;
            on.entry((Side::A, fa)).or_default().push(Listed {
                edge,
                on: (Side::A, fa),
                other: (Side::B, fb),
                faces: s.faces,
            });
            on.entry((Side::B, fb)).or_default().push(Listed {
                edge,
                on: (Side::B, fb),
                other: (Side::A, fa),
                faces: s.faces,
            });
        }
        let mut done: Vec<EdgeId> = Vec::new();
        let mut folded = Vec::new();
        for list in on.values().filter(|l| l.len() > 1) {
            for (i, x) in list.iter().enumerate() {
                for y in list.iter().skip(i + 1) {
                    if x.other == y.other || done.contains(&x.edge) || done.contains(&y.edge) {
                        continue;
                    }
                    for (keep, long) in [(x, y), (y, x)] {
                        stop.check()?;
                        if self.pair(licence, keep, long, pinch, budget, stop)? {
                            done.extend([keep.edge, long.edge]);
                            folded.push(keep.edge);
                            break;
                        }
                    }
                }
            }
        }
        Ok(folded)
    }

    /// Folds the piece of `long` beside `keep` into `keep` where `keep`'s two ends stand
    /// within coincidence of `long` (at a shared vertex or a foot inside it) and the piece
    /// between is proved within coincidence of `keep`; whether it did.
    fn pair(
        &mut self,
        licence: &Licence<'_>,
        keep: &Listed,
        long: &Listed,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (Some(kg), Some(lg)) = (self.geometry(keep.edge), self.geometry(long.edge)) else {
            return Ok(false);
        };
        let (
            EdgeShape::Curve {
                curve: kc,
                interval: kt,
            },
            EdgeShape::Curve {
                curve: lc,
                interval: lt,
            },
        ) = (&kg.shape, &lg.shape)
        else {
            return Ok(false);
        };
        let (kends, lends) = (kg.ends, lg.ends);
        if kends[0] == kends[1] || lends[0] == lends[1] {
            return Ok(false);
        }
        let (kc, kt, lc, lt) = (kc.clone(), *kt, lc.clone(), *lt);
        let (ka, la) = (
            recorded(kg.accuracy.as_deref()),
            recorded(lg.accuracy.as_deref()),
        );
        let reach = self.ops.coincidence(ka, la);
        // Both of the kept one's ends within the reach of the longer's box, before any search.
        let bx = lc.enclose_tight_over(lt.min(), lt.max());
        let boxed = |p: Point3| {
            [(p.x, bx.x), (p.y, bx.y), (p.z, bx.z)]
                .iter()
                .all(|&(c, i)| c >= i.lo - reach && c <= i.hi + reach)
        };
        if !(boxed(kc.point(kt.min())) && boxed(kc.point(kt.max()))) {
            return Ok(false);
        }
        let mut cuts = [Cut::End; 2];
        for (cut, (v, t)) in cuts
            .iter_mut()
            .zip(kends.into_iter().zip([kt.min(), kt.max()]))
        {
            if lends.contains(&v) {
                continue;
            }
            let p = kc.point(t);
            let foot = match lc
                .invert_within(p, Some(&lt), budget, stop)
                .map_err(|e| curve_error(e, long))?
            {
                Inversion::Inside(f) => f,
                Inversion::Outside(_) => return Ok(false),
            };
            if !(foot.distance <= reach && foot.at > lt.min() && foot.at < lt.max()) {
                return Ok(false);
            }
            *cut = Cut::At(foot.at);
        }
        let place = |c: Cut, v: VertexId| match c {
            Cut::At(t) => Some(t),
            Cut::End if v == lends[0] => Some(lt.min()),
            Cut::End if v == lends[1] => Some(lt.max()),
            Cut::End => None,
        };
        let (Some(t0), Some(t1)) = (place(cuts[0], kends[0]), place(cuts[1], kends[1])) else {
            return Ok(false);
        };
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)) else {
            return Ok(false);
        };
        if over.length() <= 0.0 {
            return Ok(false);
        }
        let d = near(&kc, kt, &lc, over, reach, &[], reach, budget, stop)
            .map_err(|e| curve_error(e, long))?;
        let Some(d) = d else {
            return Ok(false);
        };
        let had = ka.map_or(0.0, |a| a.length().mm());
        let rho = d.max(had).max(self.ops.a.resolution().zone().mm());
        // The walls' order read where the draft's radial order reads it, the edge's middle,
        // and at its two ends: the directions they leave in keep one side of each other
        // there (the finish's check reads them crossing along the edge as `RadialOrder`).
        // Sampled (`WallsOrder`, the licence's): nothing is proved between the three.
        let mut leaving = Vec::with_capacity(3);
        for at in [kt.mid(), kt.min(), kt.max()] {
            let Some(l) = self.walls_in_order(
                licence, keep, long, &kc, at, &lc, over, rho, pinch, budget, stop,
            )?
            else {
                return Ok(false);
            };
            leaving.push(l);
        }
        let turned = leaving
            .iter()
            .any(|l| (l.angle > 0.0) != leaving.first().is_some_and(|f| f.angle > 0.0));
        if turned && leaving.iter().any(|l| l.kept) {
            return Ok(false);
        }
        // The longer section cut where the kept one's ends stand beside it, from its start.
        let (lo, hi) = if t0 <= t1 {
            ((cuts[0], kends[0]), (cuts[1], kends[1]))
        } else {
            ((cuts[1], kends[1]), (cuts[0], kends[0]))
        };
        let mut mid = long.edge;
        if let (Cut::At(t), v) = lo {
            mid = self.cut_section(long, mid, t, v)?;
        }
        if let (Cut::At(t), v) = hi {
            self.cut_section(long, mid, t, v)?;
        }
        self.fold(mid, keep.edge)?;
        record_gap(&mut self.draft, keep.edge, d.max(had))?;
        Ok(true)
    }

    /// The signed angle between the two walls' directions off the folded edge at `s` where
    /// every radial reader ([`scx_brep::Draft::radial_order`], the finish's check) puts the
    /// two walls the sections cut, leaving the folded edge at the kept one's middle
    /// `s` (the longer's wall at its foot there), in the order the sections stand in on the
    /// face, on each side of the face where the selection keeps them.
    ///
    /// Past the face the walls close toward each other on one side (toward the union's
    /// touch) and open on the other. Where they open, their directions order them as the
    /// sections stand. Where they close, their bends do, and their directions give the order
    /// past the walls' crossing: a fold read by it leaves the sectors about the folded edge
    /// against the cells either side of them (`Defect(Build)` at the pinch, a turned rod's
    /// cut at `w 3e-3`, `d 2e-3` on the touch's side: the walls leave `5.7e-3` apart).
    /// There the readers order by bend only where the directions lie within their spread or
    /// part by a lens under `rho` ([`scx_brep::radial_tie::lens_tied`]); the fold is made
    /// where they do, or where the selection keeps no wall on that side (`pinch`; with no
    /// selection, every side counts); `None` where it is not.
    #[allow(clippy::too_many_arguments)]
    fn walls_in_order(
        &self,
        _: &Licence<'_>,
        keep: &Listed,
        long: &Listed,
        kc: &Curve,
        s: f64,
        lc: &Curve,
        over: Extent1d,
        rho: f64,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Leaving>, BooleanError> {
        let Some(t) = kc.tangent_dir(s, Approach::Above) else {
            return Ok(None);
        };
        let t = t.as_vec();
        let p = kc.point(s);
        let q = match lc
            .invert_within(p, Some(&over), budget, stop)
            .map_err(|e| curve_error(e, long))?
        {
            Inversion::Inside(f) | Inversion::Outside(f) => lc.point(f.at),
        };
        // Each wall's direction off the edge and its bend along it, and the face's outward
        // normal at the kept one's middle.
        let mut leaves = Vec::with_capacity(2);
        for (listed, at) in [(keep, p), (long, q)] {
            let Some((n, surface, uv)) = self.normal_at(listed.other, at, budget, stop)? else {
                return Ok(None);
            };
            let Some(u) = n.cross(t).normalized() else {
                return Ok(None);
            };
            let Some(bend) = surface.normal_curvature(uv, [Approach::Above; 2], u.as_vec()) else {
                return Ok(None);
            };
            leaves.push((u.as_vec(), bend.along, bend.largest));
        }
        let [(uk, bk, kk), (ul, bl, kl)] = leaves[..] else {
            return Ok(None);
        };
        let Some((nf, _, _)) = self.normal_at(keep.on, p, budget, stop)? else {
            return Ok(None);
        };
        let (side, f) = keep.on;
        let out = if material_back(self.ops.of(side), f)? {
            nf
        } else {
            -nf
        };
        // The side of the face `uk` leaves to; the longer's wall (and its bend's sign)
        // turned to it.
        let (ul, bl) = if uk.dot(ul) < 0.0 {
            (-ul, -bl)
        } else {
            (ul, bl)
        };
        let angle = atan2(uk.cross(ul).dot(t), uk.dot(ul));
        let gap = angle.abs();
        let spread = TIED + 2.0 * (kk + kl) * rho;
        let k = kk.max(kl).max(bk.abs()).max(bl.abs());
        let slack = 4.0 * (kk * kk + kl * kl) * rho + CURVATURE_SLACK * k;
        if (bk - bl).abs() <= slack {
            return Ok(None);
        }
        // The side where the bends order the walls against their directions: they close.
        let closing_here = angle * (bl - bk) < 0.0;
        let inside = (uk.dot(out) < 0.0) == closing_here;
        let kept = pinch.is_none_or(|c| c.keeps_walls(keep.other.0, inside));
        let x = Leave { bend: bk, kmax: kk };
        let y = Leave { bend: bl, kmax: kl };
        let tied = gap <= spread || lens_tied(gap + spread, [x, y], rho);
        Ok((tied || !kept).then_some(Leaving { angle, kept }))
    }

    /// The unit normal of `face` of `side` at its foot of `at`, its surface and the foot's
    /// uv; `None` where the surface has no normal there.
    fn normal_at(
        &self,
        (side, f): (Side, FaceId),
        at: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Vec3, &Surface, Point2)>, BooleanError> {
        let Some(face) = self.ops.of(side).face(f) else {
            return Ok(None);
        };
        let (uv, _, _) = surface_foot(face, side, at, budget, stop)?;
        let surface = face.surface();
        Ok(surface
            .normal(uv, [Approach::Above; 2])
            .map(|n| (n.as_vec(), surface, uv)))
    }

    /// Cuts the section `edge` (a piece of `long`'s) at its parameter `t` at the vertex `v`:
    /// `edge` runs to `v`, and the new edge returned from `v` to its old end, a cut of the
    /// same two faces with the same record and pcurves.
    fn cut_section(
        &mut self,
        long: &Listed,
        edge: EdgeId,
        t: f64,
        v: VertexId,
    ) -> Result<EdgeId, BooleanError> {
        let g = self
            .draft
            .edge_mut(edge)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let EdgeShape::Curve { curve, interval } = &mut g.shape else {
            return Err(BooleanError::Defect(BooleanDefect::Draft));
        };
        let (Some(first), Some(second)) = (
            Extent1d::new(interval.min(), t),
            Extent1d::new(t, interval.max()),
        ) else {
            return Err(BooleanError::Defect(BooleanDefect::Draft));
        };
        let curve = curve.clone();
        *interval = first;
        let end = g.ends[1];
        g.ends[1] = v;
        let accuracy = g.accuracy.clone();
        let mut piece = EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: second,
            },
            [v, end],
        );
        piece.accuracy = accuracy;
        let e = self.draft.add_edge(piece).map_err(draft_defect)?;
        let [fa, fb] = long.faces;
        self.draft
            .derive(e, Origin::Face(fa))
            .map_err(draft_defect)?;
        if self.ops.b.face(fb).is_some() {
            self.draft
                .derive(e, Origin::Operand(Side::B.operand(), Entity::Face(fb)))
                .map_err(draft_defect)?;
        }
        self.made.push(e);
        self.cuts.push(e);
        for key in [(Side::A, fa), (Side::B, fb)] {
            if let Some(c) = self.cut.get_mut(&key) {
                c.push(e);
            }
            if let Some(gs) = self.given.get_mut(&key) {
                let mut more = Vec::new();
                for g in gs.iter_mut().filter(|g| g.edge == edge) {
                    let mut x = g.clone();
                    g.interval = first;
                    x.edge = e;
                    x.interval = second;
                    more.push(x);
                }
                gs.extend(more);
            }
        }
        Ok(e)
    }
}

/// A search's budget running out is the Boolean's, a stop its cancel; anything else a
/// refusal at the section's curve search.
fn curve_error(e: CurveError, at: &Listed) -> BooleanError {
    match e {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        CurveError::Stopped => BooleanError::Cancelled,
        _ => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: Side::A.operand(),
            at: Entity::Face(at.faces[0]),
            site: NurbsSite::CurveSearch,
        }),
    }
}

/// The sampled arm of the decision site `WallsOrder` (row PF3976).
mod sampled {
    use scx_brep::EdgeId;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};

    use super::super::Build;
    use crate::contact::Refusal;
    use crate::faceface::FaceFace;
    use crate::mouth::Pinch;

    /// The folds [`Build::paired`] makes under `Proofs::Sample`: the walls' order read at
    /// the kept section's middle and two ends (the pin has no fold; Owed `WallsOrder`, proof
    /// owed: the walls' leaving order holds over the whole edge). Each kept edge folded into.
    pub(super) fn paired(
        licence: &Licence<'_>,
        b: &mut Build<'_>,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        run: &mut (&mut Budget, &Stop),
    ) -> Result<Unproved<Vec<EdgeId>>, Refusal> {
        b.paired_read(licence, ff, pinch, run.0, run.1)
            .map(|folded| licence.unproved(folded))
            .map_err(Refusal::of)
    }
}
