// Written for solidcorex. Apache-2.0.
//! A union's closed crevice between two touching cylinders, opened again where a replacement
//! parts them (PF3101).
//!
//! A union closes the crevice beside two cylinders on parallel axes that touch along a line
//! within the zone, side by side or one in the other's bore (PF2995, Brett's Q4-A): the two
//! faces meet along two mouth lines on the smaller, where the other stands the zone off, and
//! the sliver between them is filled. The union does not look ahead: a later move of one of
//! the faces, meant to part the cylinders, finds two lines whose faces no longer meet. Parting
//! the closed crevice is the replacement's job (12-12 ruling).
//!
//! Where a face the replacement moves is one side of such a crevice, and the move changes how
//! the two surfaces stand to each other (a face of the pair moved alone, or both moved apart),
//! the crevice is opened up front into the touch the union closed: the two mouth lines become
//! one edge on the touch line, the line between the two feet the surfaces have nearest each
//! other (each within half the gap, at most half the zone, of it), with four fins in radial
//! order, and each pair of the lines' ends one vertex on it. The arcs that ended there run on
//! to it (a whole circle where both its ends were). That is the body of two cylinders touching
//! along an edge of four fins (`BO31b`), which the parting ([`crate::part`]) then takes apart as
//! it does any touch. Decided from the geometry before the replacement runs, not after a
//! refusal; a face pair moved together, rigidly, keeps its closed crevice, its mouth lines
//! carried and proved afresh against the moved walls (`kept_record` in [`crate::replace`]).
//!
//! Only the closed crevice the union builds is read: two line edges between the same two
//! cylinders (each side one face, or two where a later touch cut it: the middle of three
//! pins), every other edge at their ends an arc of a plane section of its cylinder (a circle
//! square to the axes, or an ellipse where the end is cut across them), through the new
//! vertex, where the touch line meets that plane, within the zone. Any other shape is left as
//! it is (each crevice on its own: those opened before it stay open), and the replacement
//! answers as before. Side by side, the four fins alternate in how they bend off the line;
//! a rod in a bore has both faces bend the same way at each way out, and the one bending more
//! lies farther ([`Crevice::order_fins`]). A rod's end in the bore's mouth, joined to the
//! plate's face across the crevice, is a face of its own again ([`split_lobes`]). A face whose other edge has no
//! exact pcurve (another crevice's mouth line within the zone of its surface) takes fitted
//! pcurves, each proved with no raise.
//!
//! The body's [`Removed`](scx_brep::op::Removed) record of the closed crevice is carried as
//! it was (its bound still holds: the opened body is the exact one).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::record::{EdgeShape, FaceRecord, Fin, LoopRecord};
use scx_brep::{Brep, Changes, Draft, EdgeId, FaceId, Origin, PcurveWriteError, VertexId};
use scx_curve::{Curve, Line};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::tol::within_coincidence_tol;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

/// `body` with every closed crevice beside a replaced face that the replacement parts opened
/// into its touch (module docs), and the changes; `None` where there is none.
pub(crate) fn reopen(
    body: &Brep,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Option<(Brep, Changes)> {
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let res = body.resolution();
    let mut out: Option<(Brep, Changes)> = None;
    // A crevice whose ends are not the shape read here stays closed; those opened before it
    // stay open.
    let mut closed: BTreeSet<EdgeId> = BTreeSet::new();
    loop {
        let now = out.as_ref().map_or(body, |(b, _)| b);
        let Some(c) = replaced
            .iter()
            .find_map(|&f| crevice_on(now, f, &new, res, &closed))
        else {
            return out;
        };
        let mut draft = now.edit();
        let finished = c
            .open(now, &mut draft, cx)
            .and_then(|()| draft.finish(cx.doc).ok());
        let Some((made, changes)) = finished else {
            closed.insert(c.keep);
            continue;
        };
        out = Some(match out {
            None => (made, changes),
            Some((_, before)) => {
                let changes = before.then(changes, &made, |o| o);
                (made, changes)
            }
        });
    }
}

/// A closed crevice to open: its two faces, the mouth line kept (on the touch line after) and
/// the one merged into it, whether that one runs against the kept one, the touch line, and
/// each end of the kept line with the end of the other merged into it.
struct Crevice {
    faces: Vec<FaceId>,
    keep: EdgeId,
    gone: EdgeId,
    flip: bool,
    touch: Line,
    ends: [(VertexId, VertexId); 2],
}

/// The cylinder of a face's surface.
fn cylinder(s: &Surface) -> Option<&Cylinder> {
    match s {
        Surface::Cylinder(k) => Some(k),
        _ => None,
    }
}

/// The line an edge runs on and its interval.
fn line_of(body: &Brep, e: EdgeId) -> Option<(Line, Extent1d)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } => Some((*l, *interval)),
        _ => None,
    }
}

/// How two cylinders on parallel axes touch: the feet of the touch on `a` and on `b`, and the
/// gap between the surfaces there (negative where they overlap). `None` where the axes are not parallel within
/// `zone` over `reach` or the axes coincide.
fn touch_of(a: &Cylinder, b: &Cylinder, zone: f64, reach: f64) -> Option<(Point3, Point3, f64)> {
    let z = a.frame().z().as_vec();
    let zb = b.frame().z().as_vec();
    if z.cross(zb).length() * reach > zone {
        return None;
    }
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let w = ob - oa;
    let w = w - z * w.dot(z);
    let dist = w.length();
    if dist.is_nan() || dist <= 0.0 {
        return None;
    }
    let u = w * (1.0 / dist);
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    // Side by side, `b` in `a`'s bore, `a` in `b`'s: the gap each way; the one within the
    // zone is the touch.
    let ob = ob - z * (ob - oa).dot(z);
    let side = (oa + u * ra, ob - u * rb, dist - (ra + rb));
    let b_in_a = (oa + u * ra, ob + u * rb, (ra - rb) - dist);
    let a_in_b = (oa - u * ra, ob - u * rb, (rb - ra) - dist);
    [side, b_in_a, a_in_b]
        .into_iter()
        .find(|(_, _, gap)| gap.abs() <= zone)
}

/// The closed crevice on face `f` that the replacement by `new` parts, if any (module docs).
fn crevice_on(
    body: &Brep,
    f: FaceId,
    new: &BTreeMap<FaceId, &Surface>,
    res: Resolution,
    closed: &BTreeSet<EdgeId>,
) -> Option<Crevice> {
    let zone = res.zone().mm();
    let face = body.face(f)?;
    let kf = cylinder(face.surface())?;
    // The line edges between `f`'s cylinder and one other, by the other: found on `f` and on
    // the faces across it (either side may be cut at the touch into two faces, the middle of
    // three pins), each edge between a face of each.
    let surface = |g: FaceId| body.face(g).and_then(|x| cylinder(x.surface()).copied());
    let mut lines: Vec<(Cylinder, Vec<(EdgeId, FaceId)>)> = Vec::new();
    let mut across: Vec<FaceId> = vec![f];
    for u in face.uses() {
        let e = u.edge();
        for g in e.fins().map(|x| x.face) {
            if !across.contains(&g) {
                across.push(g);
            }
        }
    }
    for &h in &across {
        for u in body.face(h)?.uses() {
            let e = u.edge();
            let fins: Vec<FaceId> = e.fins().map(|x| x.face).collect();
            let [p, q] = fins[..] else { continue };
            if p == q || line_of(body, e.id()).is_none() {
                continue;
            }
            let (Some(kp), Some(kq)) = (surface(p), surface(q)) else {
                continue;
            };
            let (g, kg) = match (kp == *kf, kq == *kf) {
                (true, false) => (q, kq),
                (false, true) => (p, kp),
                _ => continue,
            };
            match lines.iter_mut().find(|(k, _)| *k == kg) {
                Some((_, list)) => {
                    if !list.iter().any(|(x, _)| *x == e.id()) {
                        list.push((e.id(), g));
                    }
                }
                None => lines.push((kg, vec![(e.id(), g)])),
            }
        }
    }
    for (kg, edges) in lines {
        let [(e1, g1), (e2, _)] = edges[..] else {
            continue;
        };
        let (l1, i1) = line_of(body, e1)?;
        let (l2, i2) = line_of(body, e2)?;
        let reach =
            (l1.direction().length() * i1.length()).max(l2.direction().length() * i2.length());
        let Some((fa, fb, gap)) = touch_of(kf, &kg, zone, reach) else {
            continue;
        };
        let size = mag(kf.frame().origin()).max(mag(kg.frame().origin()))
            + kf.radius().mm()
            + kg.radius().mm();
        // Each side's faces' new surface (none where it stays), as `f`'s: faces of one side
        // moved apart from each other part the touch anyway.
        let side = |g: FaceId| {
            let own = new.get(&g).copied();
            body.edge(e1)
                .into_iter()
                .chain(body.edge(e2))
                .flat_map(|e| e.fins().map(|x| x.face).collect::<Vec<_>>())
                .filter(|&h| surface(h) == surface(g))
                .all(|h| new.get(&h).copied() == own)
                .then_some(own)
        };
        let moved = match (side(f), side(g1)) {
            (Some(a), Some(b)) => parts(kf, &kg, [a, b], gap, res, [reach, size]),
            _ => true,
        };
        if !moved {
            continue;
        }
        let mut faces: Vec<FaceId> = Vec::new();
        for e in [e1, e2] {
            for x in body.edge(e)?.fins() {
                if !faces.contains(&x.face) {
                    faces.push(x.face);
                }
            }
        }
        let (keep, gone) = (e1.min(e2), e1.max(e2));
        if closed.contains(&keep) {
            continue;
        }
        let (lk, _) = line_of(body, keep)?;
        let (lg, _) = line_of(body, gone)?;
        let flip = lk.direction().dot(lg.direction()) < 0.0;
        // The touch line: through the middle of the feet, along the kept line.
        let z = kf.frame().z().as_vec();
        let fb = fb - z * (fb - fa).dot(z);
        let mid = fa + (fb - fa) * 0.5;
        let d = z * lk.direction().dot(z);
        let o = mid + d * ((lk.origin() - mid).dot(d) / d.dot(d));
        let touch = Line::new(o, d).ok()?;
        let ek = body.edge(keep)?.geometry().ends;
        let eg = body.edge(gone)?.geometry().ends;
        let eg = if flip { [eg[1], eg[0]] } else { eg };
        if ek[0] == ek[1] || eg[0] == eg[1] || ek.iter().any(|v| eg.contains(v)) {
            continue;
        }
        return Some(Crevice {
            faces,
            keep,
            gone,
            flip,
            touch,
            ends: [(ek[0], eg[0]), (ek[1], eg[1])],
        });
    }
    None
}

/// Whether the replacement parts the touch of `a` and `b` (gap `gap`): one of them moved
/// alone, or both to cylinders that no longer stand as they did (another gap, or another
/// shape). A pair moved together keeps its touch, and the crevice stays closed.
fn parts(
    a: &Cylinder,
    b: &Cylinder,
    now: [Option<&Surface>; 2],
    gap: f64,
    res: Resolution,
    [reach, size]: [f64; 2],
) -> bool {
    let (na, nb) = match (now[0], now[1]) {
        (None, None) => return false,
        (Some(s), None) => (s, &Surface::Cylinder(*b)),
        (None, Some(s)) => (&Surface::Cylinder(*a), s),
        (Some(x), Some(y)) => (x, y),
    };
    let (Some(ka), Some(kb)) = (cylinder(na), cylinder(nb)) else {
        return true;
    };
    if na == &Surface::Cylinder(*a) && nb == &Surface::Cylinder(*b) {
        return false;
    }
    let same_radii = ka.radius() == a.radius() && kb.radius() == b.radius();
    // Moved together: the same radii, and the gap the same within the coincidence reach (a
    // rigid map's rounding).
    match touch_of(ka, kb, res.zone().mm(), reach) {
        Some((_, _, now)) => {
            !(same_radii
                && within_coincidence_tol(
                    res,
                    (now - gap).abs(),
                    Accuracy::ZERO,
                    Accuracy::ZERO,
                    size,
                ))
        }
        None => true,
    }
}

impl Crevice {
    /// Writes the opened touch into `draft` (module docs). `None` where the crevice's ends are
    /// not the shape read here; the draft is then dropped.
    fn open(&self, body: &Brep, draft: &mut Draft, cx: &Cx<'_>) -> Option<()> {
        let d = self.touch.direction();
        let o = self.touch.origin();
        let dd = d.dot(d);
        let param = |p: Point3| (p - o).dot(d) / dd;
        let zone = body.resolution().zone().mm();
        // Each merged end on the touch line, where it meets the plane of the end's arcs (square
        // to the axes, or slanted: an end cut across the pins).
        let mut at: BTreeMap<VertexId, (VertexId, Point3)> = BTreeMap::new();
        for &(k, g) in &self.ends {
            let q = self.end_on_touch(body, [k, g])?;
            at.insert(k, (k, q));
            at.insert(g, (k, q));
        }
        // Every other edge at those ends: an arc of a plane section of its cylinder (a circle,
        // or an ellipse on a slanted end), through the new end within the zone; its interval
        // runs on to it.
        let mut arcs: BTreeMap<EdgeId, (Curve, Extent1d, [VertexId; 2])> = BTreeMap::new();
        for &v in at.keys() {
            for e in body.vertex(v)?.edges() {
                let id = e.id();
                if id == self.keep || id == self.gone || arcs.contains_key(&id) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let ends = e.geometry().ends;
                let mut t = [interval.min(), interval.max()];
                let mut to = ends;
                for ((t, to), end) in t.iter_mut().zip(to.iter_mut()).zip(ends) {
                    let Some(&(w, q)) = at.get(&end) else {
                        continue;
                    };
                    let (th, off) = angle_on(curve, q)?;
                    if off > zone {
                        return None;
                    }
                    let tau = core::f64::consts::TAU;
                    *t = th + tau * ((*t - th) / tau).round();
                    *to = w;
                }
                // An arc between the two ends of one touch would close to nothing: not the
                // union's shape.
                if to[0] == to[1] && t[1] - t[0] < core::f64::consts::PI {
                    return None;
                }
                arcs.insert(id, (curve.clone(), Extent1d::new(t[0], t[1])?, to));
            }
        }
        // The faces' uses of the merged line move onto the kept one.
        for &f in &self.faces {
            draft.edit_face(f, |rec| {
                for lp in &mut rec.loops {
                    for u in &mut lp.uses {
                        if u.edge == self.gone {
                            u.edge = self.keep;
                            if self.flip {
                                u.sense = u.sense.reversed();
                            }
                        }
                    }
                }
            })?;
        }
        draft.merge_edge(self.gone, self.keep)?;
        for (&e, (c, interval, ends)) in &arcs {
            let g = draft.edge_mut(e)?;
            g.shape = EdgeShape::Curve {
                curve: c.clone(),
                interval: *interval,
            };
            g.ends = *ends;
        }
        let ends = [self.ends[0].0, self.ends[1].0];
        let span = Extent1d::new(param(at.get(&ends[0])?.1), param(at.get(&ends[1])?.1))?;
        {
            let g = draft.edge_mut(self.keep)?;
            g.shape = EdgeShape::Curve {
                curve: Curve::Line(self.touch),
                interval: span,
            };
        }
        for &(k, g) in &self.ends {
            let q = at.get(&k)?.1;
            draft.vertex_mut(k)?.point = q;
            draft.merge_vertex(g, k)?;
        }
        self.order_fins(body, draft, span)?;
        let mut faces: BTreeSet<FaceId> = self.faces.iter().copied().collect();
        for e in arcs.keys() {
            faces.extend(body.edge(*e)?.fins().map(|x| x.face));
        }
        for &f in &faces {
            // A face whose other edge has no exact pcurve (the next crevice's mouth line on
            // the middle of three pins, within the zone of it) takes the fitting writer, every
            // fitted use proved with no raise, as the join's does.
            match draft.write_pcurves(f, cx.doc) {
                Ok(()) => {}
                Err(PcurveWriteError::NeedsFit { .. }) => {
                    let mut budget = cx.budget();
                    let fitted = draft
                        .write_pcurves_fitting(f, cx.doc, Proofs::Prove, &mut budget, cx.stop)
                        .ok()?;
                    if !fitted.iter().all(|u| u.proved && u.raise.is_none()) {
                        return None;
                    }
                }
                Err(_) => return None,
            }
        }
        for f in faces {
            if !self.faces.contains(&f) {
                for &(k, _) in &self.ends {
                    split_lobes(draft, f, k)?;
                }
            }
        }
        Some(())
    }

    /// Where the touch line meets the plane of the arcs at one end of the crevice (`ends`: the
    /// kept line's end and the merged one's), the plane of the first conic edge there other
    /// than the two lines. `None` where an edge there is not a circle or an ellipse, or the
    /// point is not finite (the touch line along the plane).
    fn end_on_touch(&self, body: &Brep, ends: [VertexId; 2]) -> Option<Point3> {
        for v in ends {
            for e in body.vertex(v)?.edges() {
                if e.id() == self.keep || e.id() == self.gone {
                    continue;
                }
                let frame = match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } => *c.frame(),
                    EdgeShape::Curve {
                        curve: Curve::Ellipse(c),
                        ..
                    } => *c.frame(),
                    _ => return None,
                };
                let n = frame.z().as_vec();
                let (o, d) = (self.touch.origin(), self.touch.direction());
                let t = (frame.origin() - o).dot(n) / d.dot(n);
                return t.is_finite().then(|| self.touch.point(t));
            }
        }
        None
    }

    /// Puts the kept line's four fins in radial order about its direction (counter-clockwise,
    /// the right-hand rule). Each face leaves the line along the tangent plane both share
    /// there, one way or the other (`n x t` for a use of direction `t` on a face of natural
    /// normal `n`, the face on the use's left seen from the front), and bends off it towards
    /// its axis: so at each way out, the face bending clockwise comes first. Where both bend
    /// the same way (a rod in a bore), their sections square to the line are circles tangent
    /// to the way out at the line, `s k x^2 / 2` off it at `x` along it to second order (`k`
    /// the curvature `1/r`, `s` the bend's sign), so the angles about the line order as the
    /// signed curvatures `s k`: the face bending more lies farther the way it bends. Equal
    /// signed curvatures (one cylinder twice) have no order: `None`.
    fn order_fins(&self, body: &Brep, draft: &mut Draft, span: Extent1d) -> Option<()> {
        let t = self.touch.direction();
        let at = self.touch.point(span.mid());
        let mut keyed: Vec<((u8, f64), Fin)> = Vec::new();
        let fins: Vec<Fin> = draft.edge(self.keep)?.fins().collect();
        let mut way: Option<Vec3> = None;
        for fin in fins {
            let k = cylinder(body.face(fin.face)?.surface())?;
            let z = k.frame().z().as_vec();
            let r = at - k.frame().origin();
            let r = r - z * r.dot(z);
            let r = r * (1.0 / r.length());
            let n = match k.sense() {
                Sense::Forward => r,
                Sense::Reversed => -r,
            };
            let tu = match fin.sense {
                Sense::Forward => t,
                Sense::Reversed => -t,
            };
            let dir = n.cross(tu);
            let b = *way.get_or_insert(dir);
            let base = u8::from(dir.dot(b) <= 0.0);
            let ccw = (-r).dot(t.cross(dir)) > 0.0;
            let bend = if ccw { 1.0 } else { -1.0 } / k.radius().mm();
            keyed.push((
                (
                    match (base, ccw) {
                        (0, true) => 0,
                        (1, false) => 1,
                        (1, true) => 2,
                        _ => 3,
                    },
                    bend,
                ),
                fin,
            ));
        }
        keyed.sort_by(|(a, _), (b, _)| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        if keyed
            .iter()
            .zip(keyed.iter().skip(1))
            .any(|(a, b)| a.0 == b.0)
        {
            return None;
        }
        let adj = draft.adjacency_mut(self.keep)?;
        adj.fins = keyed.into_iter().map(|(_, f)| f).collect();
        Some(())
    }
}

/// Where `face` (other than the crevice's own) has a loop that passes the opened end `v`
/// twice, in two lobes, each read as bounding a region from outside or as a hole (proved,
/// [`LoopRecord::is_outer`]), the lobes that bound regions of their own become faces, as the
/// two touching faces were before the union joined them across the crevice:
/// - the face's one loop, both lobes outer (two cylinders' caps on one plane): the face is
///   two, one for each lobe;
/// - the face's inner loop beside its one outer loop, one lobe outer and one a hole (a rod's
///   end in the mouth of the bore it stands in): the outer lobe is a face of its own, and the
///   hole stays in the face.
///
/// Any other face stays as it is: a lobe that is a hole beside a hole (a plate's outline round
/// touching pins) stays in the one loop, as it was.
fn split_lobes(draft: &mut Draft, face: FaceId, v: VertexId) -> Option<()> {
    let rec = draft.face(face)?.record().clone();
    for (at, lp) in rec.loops.iter().enumerate() {
        let mut passes = Vec::new();
        for (i, u) in lp.uses.iter().enumerate() {
            if draft.edge(u.edge)?.geometry().start(u.sense) == v {
                passes.push(i);
            }
        }
        let [i0, i1] = passes[..] else {
            continue;
        };
        let one = LoopRecord::new(lp.uses.get(i0..i1)?.to_vec());
        let mut rest = lp.uses.get(i1..)?.to_vec();
        rest.extend(lp.uses.get(..i0)?.iter().cloned());
        let other = LoopRecord::new(rest);
        let outer = |l: &LoopRecord| l.is_outer(&rec.surface);
        let (keep, apart) = match (&rec.loops[..], outer(&one), outer(&other)) {
            ([_], Some(true), Some(true)) => (vec![one], other),
            ([_, _], x, y) if outer(rec.loops.get(1 - at)?) == Some(true) => match (x, y) {
                (Some(true), Some(false)) => (vec![rec.loops.get(1 - at)?.clone(), other], one),
                (Some(false), Some(true)) => (vec![rec.loops.get(1 - at)?.clone(), one], other),
                _ => return Some(()),
            },
            _ => return Some(()),
        };
        draft.edit_face(face, |r| r.loops = keep)?;
        let made = draft
            .add_face(FaceRecord::new(rec.surface.clone(), rec.sides, vec![apart]))
            .ok()?;
        return draft.derive(made, Origin::Face(face)).ok();
    }
    Some(())
}

/// The parameter of `q` on the circle or ellipse `c` (the angle of its projection on `c`'s
/// plane, scaled to the ellipse's semi-axes) and how far `q` stands off `c`'s point there.
/// `None` for any other curve.
fn angle_on(c: &Curve, q: Point3) -> Option<(f64, f64)> {
    let (f, [a, b], sense) = match c {
        Curve::Circle(k) => (k.frame(), [k.radius().mm(); 2], k.sense()),
        Curve::Ellipse(k) => (k.frame(), [k.semi_x().mm(), k.semi_y().mm()], k.sense()),
        _ => return None,
    };
    let w = q - f.origin();
    let sy = match sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    let th = scx_num::fmath::atan2(sy * w.dot(f.y().as_vec()) / b, w.dot(f.x().as_vec()) / a);
    Some((th, (c.point(th) - q).length()))
}

/// The sum of a point's coordinates' magnitudes.
fn mag(p: Point3) -> f64 {
    p.x.abs() + p.y.abs() + p.z.abs()
}
