// Written for solidcorex. Apache-2.0.
//! Which cuts of a trim or a sheet split are touches (PF6582): a tool that rests on the
//! target along a line, or dips past it and back by no more than their coincidence, does not
//! pass through it there, so the line parts nothing. Beyond the pin, whose `trim_sheet` and
//! `split_sheet` cut there (docs/12 `trim-cuts-at-a-touch`). [`split_faces`](crate::split_faces)
//! is an imprint and keeps every line.
//!
//! The target is read as the cuts part it. Between cuts a piece meets the tool nowhere, so
//! all of a piece near a cut stands on one side of the tool, and one point of it farther from
//! the tool than the coincidence says which.
//!
//! 1. **Each cut's two sides.** From the cut's middle, points of the piece on either side are
//!    stepped away across the cut, the step doubled, until one stands farther than the
//!    coincidence from the tool's face its foot is in. Its side is the foot's normal's, the
//!    tool's faces turned to agree over their shared edges, so a tool split in two faces, or
//!    turned about its seam, answers as one face does, and a fold is read on both its faces.
//! 2. **Shallow pieces.** A piece no step got farther from is a dip where every point of it is
//!    proved within the coincidence ([`Bound`]): the cuts around it go. The proof covers the
//!    piece, not samples of it.
//! 3. **Touches.** A cut left whose two sides are one side of the tool is a touch and goes.
//!    That the tool goes no deeper than the coincidence beside it (a dip the intersector read
//!    as one tangent line) is proved over the pieces the same way, or, for a closed form's
//!    tangent line, is that closed form's own depth rule (`scx_ssi::analytic`).
//!
//! A tool's open edge lying in the target has no other side and stays a cut (PF5167). A cut
//! with a side nothing is read on stays too. What is neither proved within the coincidence nor
//! seen past it is [`BooleanUnsupported::TouchDepth`].
//!
//! The coincidence is [`coincident`](scx_num::units::coincident) of the document's resolution
//! and the two faces' accuracies, with the rounding of coordinates (docs/09 §3.1).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::Contact;
use scx_surface::Surface;

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{Side, edge_foot, face_foot, surface_foot};
use crate::split_faces::{Cut, Sectioned};

/// The most uv boxes one piece is halved into before its depth is left unproved.
const BOXES: usize = 4096;

/// The most doublings of a step across a cut: from the coincidence past any body's size.
const STEPS: usize = 40;

/// The even steps across a piece the doubled ones passed over.
const ACROSS: u32 = 24;

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// A tool's face, and whether its normal is turned to agree with the first face's of its sheet.
type Turned = BTreeMap<FaceId, f64>;

/// The sign each face's normal takes so that the normals agree across the sheet's shared
/// edges: two uses of one edge in one sense are of faces turned opposite ways.
fn turned(tool: &Brep) -> Turned {
    let mut sign = Turned::new();
    for f in tool.faces() {
        if sign.contains_key(&f.id()) {
            continue;
        }
        sign.insert(f.id(), 1.0);
        let mut open = vec![f.id()];
        while let Some(g) = open.pop() {
            let Some(face) = tool.face(g) else { continue };
            let own = sign.get(&g).copied().unwrap_or(1.0);
            for u in face.uses() {
                let mut fins = u.edge().fins();
                let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                    continue;
                };
                let next = if a.face == g { b.face } else { a.face };
                if let Entry::Vacant(free) = sign.entry(next) {
                    free.insert(if a.sense == b.sense { -own } else { own });
                    open.push(next);
                }
            }
        }
    }
    sign
}

/// A tool as its distances are read.
struct ToolSide<'a> {
    body: &'a Brep,
    turned: Turned,
}

impl ToolSide<'_> {
    /// The signed distance of `p` from the tool's face nearest it among those its foot lies
    /// inside; `None` where it lies inside none (past the tool's boundary, or over an edge).
    fn height(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, FaceId)>, BooleanError> {
        let mut best: Option<(f64, FaceId)> = None;
        for f in self.body.faces() {
            stop.check()?;
            let foot = face_foot(f, Side::B, p, budget, stop)?;
            if foot.side != Some(UvSide::Inside)
                || best.is_some_and(|(h, _)| h.abs() <= foot.distance)
            {
                continue;
            }
            // No normal at the foot (a pole): it says no side.
            let Some(n) = f.surface().normal(foot.uv, [Approach::Above; 2]) else {
                continue;
            };
            let n = n.as_vec();
            let up = self.turned.get(&f.id()).copied().unwrap_or(1.0) * n.dot(p - foot.point);
            best = Some((foot.distance.copysign(up), f.id()));
        }
        Ok(best)
    }
}

/// How near two faces are one place.
fn reach(a: Face<'_>, b: Face<'_>, res: scx_num::units::Resolution, size: f64) -> f64 {
    let acc = |f: Face<'_>| f.accuracy().unwrap_or(Accuracy::ZERO);
    coincidence_reach_3d(res, acc(a), acc(b), size).mm()
}

/// A dot product of a direction with a point, enclosed.
fn dot(d: Vec3, p: Point3) -> Ivl {
    Ivl::from(d.x) * Ivl::from(p.x)
        + Ivl::from(d.y) * Ivl::from(p.y)
        + Ivl::from(d.z) * Ivl::from(p.z)
}

/// `v` at unit length, `None` without a length.
fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l.is_finite() && l > 0.0).then(|| v * (1.0 / l))
}

/// `(a^2 + b^2 + c^2)^(1/2)` for `a > 0`: at least `a` and at most `a + (b^2 + c^2) / 2a`,
/// so its width is second order in `b` and `c`.
fn norm(a: Ivl, b: Ivl, c: Ivl) -> Option<Ivl> {
    if a.lo <= 0.0 {
        return None;
    }
    let over = (b.square() + c.square()) / (Ivl::from(2.0) * a);
    let more = Ivl::new(0.0, over.hi.max(0.0));
    let out = a + more;
    out.is_finite().then_some(out)
}

/// The signed distance from the analytic surface `t` of every point of `s` over `uv`, enclosed
/// (positive on the side `t`'s axis or centre is not on, for a plane its normal's). Each kind's
/// distance is read along its own direction at the box's middle, so the enclosure's width is
/// second order in the box's size across it, and nothing along a shared ruling. `None` for
/// other kinds, and where the box reaches `t`'s axis or centre.
fn heights(t: &Surface, s: &Surface, uv: Extent2d) -> Option<Ivl> {
    let at = |d: Vec3, o: Point3| s.range_along(d, uv).map(|r| r - dot(d, o));
    let mid = s.point(Point2::new(
        0.5 * (uv.min().x + uv.max().x),
        0.5 * (uv.min().y + uv.max().y),
    ));
    let zero = Ivl::from(0.0);
    // About an axis: the unit radial at the middle, and the one square to it.
    let radial = |f: &scx_num::frame::Frame| {
        let (o, z) = (f.origin(), f.z().as_vec());
        let w = mid - o;
        let e = unit(w - z * w.dot(z))?;
        Some((o, z, e, z.cross(e)))
    };
    match t {
        Surface::Plane(p) => at(p.frame().z().as_vec(), p.frame().origin()),
        Surface::Cylinder(c) => {
            let (o, _, e, side) = radial(c.frame())?;
            Some(norm(at(e, o)?, at(side, o)?, zero)? - Ivl::from(c.radius().mm()))
        }
        Surface::Sphere(b) => {
            let o = b.frame().origin();
            let e = unit(mid - o)?;
            let x = if e.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
            let p = unit(x - e * x.dot(e))?;
            let q = e.cross(p);
            Some(norm(at(e, o)?, at(p, o)?, at(q, o)?)? - Ivl::from(b.radius().mm()))
        }
        Surface::Cone(k) => {
            // `cos a (rho - r - z tan a)`, `rho` the distance from the axis: a cone's
            // distance on either side of its near half.
            let (o, z, e, side) = radial(k.frame())?;
            let slope = k.slope();
            let cos = 1.0 / scx_num::fmath::hypot(slope, 1.0);
            let rho = norm(at(e, o)?, at(side, o)?, zero)?;
            let past = rho - at(e, o)?;
            let along = at(e * cos - z * (cos * slope), o)?;
            let more = Ivl::new(0.0, past.hi.max(0.0)) * Ivl::from(cos);
            Some(along + more - Ivl::from(cos) * Ivl::from(k.radius().mm()))
        }
        Surface::Torus(g) => {
            let (o, z, e, side) = radial(g.frame())?;
            let (big, r) = (g.major().mm(), g.minor().mm());
            let c = o + e * big;
            let d = unit(mid - c)?;
            let (cs, sn) = (d.dot(e), d.dot(z));
            let across = z * cs - e * sn;
            let out = at(e, o)?;
            let past = norm(out, at(side, o)?, zero)? - out;
            let past = Ivl::new(0.0, past.hi.max(0.0));
            let a = at(d, c)? + Ivl::from(cs) * past;
            let b = at(across, c)? - Ivl::from(sn) * past;
            Some(norm(a, b, zero)? - Ivl::from(r))
        }
        _ => None,
    }
}

/// `b` halved across `u`, or across `v`; `None` where floating point cannot.
fn halves(b: Extent2d, along_u: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (b.min(), b.max());
    if along_u {
        let m = 0.5 * (lo.x + hi.x);
        (m > lo.x && m < hi.x).then_some(())?;
        Some([
            Extent2d::from_bounds(lo.x, lo.y, m, hi.y)?,
            Extent2d::from_bounds(m, lo.y, hi.x, hi.y)?,
        ])
    } else {
        let m = 0.5 * (lo.y + hi.y);
        (m > lo.y && m < hi.y).then_some(())?;
        Some([
            Extent2d::from_bounds(lo.x, lo.y, hi.x, m)?,
            Extent2d::from_bounds(lo.x, m, hi.x, hi.y)?,
        ])
    }
}

/// Which heights are within a [`Bound`].
#[derive(Clone, Copy, PartialEq)]
enum Asked {
    /// No farther than the reach on either side.
    Near,
    /// No farther than the reach on the side of this sign.
    NotPast(f64),
}

/// What is proved of a piece's distance from a surface.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    /// Every point of the piece is within what was asked.
    Holds,
    /// The piece has a point past it.
    Past,
    /// Neither.
    Unproved,
}

/// Whether the box `b` of `face`'s surface holds no point of the face: its middle is outside,
/// and the face's boundary stays farther from the middle than the box does.
fn off_face(
    face: Face<'_>,
    b: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mid = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    if face.contains_uv(mid) != Some(UvSide::Outside) {
        return Ok(false);
    }
    let p = face.surface().point(mid);
    let Some(bx) = face.surface().box_over(b) else {
        return Ok(false);
    };
    let far = bx.max_distance_to_point(p);
    for u in face.uses() {
        let e: Edge<'_> = u.edge();
        if [e.start().point(), e.end().point()]
            .into_iter()
            .any(|v| v.distance(p) <= far)
            || edge_foot(e, Side::A, p, far, budget, stop)?.is_some_and(|f| f.distance <= far)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every point of `face` stands from `t` as `asked`, within `reach`: its uv box halved
/// until each part's [`heights`] do, a part past the reach is seen at a point of the face, or
/// the part is off the face. A part is halved the way its heights vary more.
fn bound(
    face: Face<'_>,
    t: &Surface,
    asked: Asked,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    let Some(whole) = face.uv_box() else {
        return Ok(Bound::Unproved);
    };
    let s = face.surface();
    let holds = |h: Ivl| match asked {
        Asked::Near => h.mag() <= reach,
        Asked::NotPast(side) if side > 0.0 => h.hi <= reach,
        Asked::NotPast(_) => h.lo >= -reach,
    };
    let past = |h: Ivl| match asked {
        Asked::Near => h.mig() > reach,
        Asked::NotPast(side) if side > 0.0 => h.lo > reach,
        Asked::NotPast(_) => h.hi < -reach,
    };
    let mut open = vec![whole];
    let mut seen = 0_usize;
    while let Some(b) = open.pop() {
        budget.charge(1)?;
        stop.check()?;
        seen += 1;
        if seen > BOXES {
            return Ok(Bound::Unproved);
        }
        let h = heights(t, s, b);
        if h.is_some_and(holds) {
            continue;
        }
        let (lo, hi) = (b.min(), b.max());
        let (mx, my) = (0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let line =
            |x0, y0, x1, y1| Extent2d::from_bounds(x0, y0, x1, y1).and_then(|e| heights(t, s, e));
        if line(mx, my, mx, my).is_some_and(past)
            && face.contains_uv(Point2::new(mx, my)) == Some(UvSide::Inside)
        {
            return Ok(Bound::Past);
        }
        if off_face(face, b, budget, stop)? {
            continue;
        }
        let width = |h: Option<Ivl>| h.map_or(f64::INFINITY, |h| h.hi - h.lo);
        let (wu, wv) = (
            width(line(lo.x, my, hi.x, my)),
            width(line(mx, lo.y, mx, hi.y)),
        );
        // Neither read: the longer way in uv.
        let along_u = if wu.is_finite() || wv.is_finite() {
            wu >= wv
        } else {
            hi.x - lo.x >= hi.y - lo.y
        };
        let Some(parts) = halves(b, along_u).or_else(|| halves(b, !along_u)) else {
            return Ok(Bound::Unproved);
        };
        open.extend(parts);
    }
    Ok(Bound::Holds)
}

/// A point of a piece past the reach from the tool: its signed distance.
fn step_off(
    piece: Face<'_>,
    cut: &Cut,
    way: f64,
    tool: &ToolSide<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    // Not the middle itself, which two crossing cuts of one tool may share.
    let t = cut.t.min() + 0.45 * (cut.t.max() - cut.t.min());
    let p = cut.curve.point(t);
    let Some(run) = cut.curve.tangent_dir(t, Approach::Above) else {
        return Ok(None);
    };
    let (uv, _, _) = surface_foot(piece, Side::A, p, budget, stop)?;
    let Some(n) = piece.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let across = n.as_vec().cross(run.as_vec()) * way;
    // The side of the tool a point `step` across is on: `None` off the piece, a zero within it
    // where the tool is no farther than the reach (or its foot is off the tool).
    let mut side = |step: f64| -> Result<Option<f64>, BooleanError> {
        let foot = face_foot(piece, Side::A, p + across * step, budget, stop)?;
        if foot.side != Some(UvSide::Inside) {
            return Ok(None);
        }
        let h = tool.height(foot.point, budget, stop)?;
        Ok(Some(h.map_or(
            0.0,
            |(h, _)| {
                if h.abs() > reach { h } else { 0.0 }
            },
        )))
    };
    let mut step = reach;
    let mut entered = false;
    for _ in 0..STEPS {
        step *= 2.0;
        match side(step)? {
            Some(h) if h != 0.0 => return Ok(Some(h)),
            Some(_) => entered = true,
            None if entered => {
                // Past the piece's far side: a dip is deepest about its middle, which the
                // doubled steps can pass over, so it is read evenly up to here.
                for k in 1..ACROSS {
                    if let Some(h) = side(step * f64::from(k) / f64::from(ACROSS))?
                        && h != 0.0
                    {
                        return Ok(Some(h));
                    }
                }
                return Ok(None);
            }
            // Not on this side of the cut, or still within the rounding of it.
            None if step > 1e3 * reach => return Ok(None),
            None => {}
        }
    }
    Ok(None)
}

/// A cut as it parts the target.
struct Line<'a> {
    cut: &'a Cut,
    /// The pieces beside it, each with the side of the tool it was seen on.
    beside: Vec<(FaceId, Option<f64>)>,
    reach: f64,
}

/// For each of `made`'s cuts, whether the tool passes through the target there (module docs);
/// `body` is the target with them imprinted and `edges` their edges in it.
///
/// perf: a few feet a cut on every trim and split; the proof's boxes only beside a touch or a
/// piece no step got out of (PF6582).
///
/// # Errors
///
/// [`BooleanUnsupported::TouchDepth`]; the feet's errors, the budget's and the stop's.
pub(crate) fn crossing(
    body: &Brep,
    edges: &[EdgeId],
    made: &mut Sectioned<'_>,
    cx: &Cx<'_>,
) -> Result<Vec<bool>, BooleanError> {
    let Some(tool) = made.held.first().and_then(Option::as_ref) else {
        return Ok(vec![true; made.cuts.len()]);
    };
    let tool = ToolSide {
        body: tool.get(),
        turned: turned(tool.get()),
    };
    let (budget, stop) = (&mut made.budget, cx.stop);
    let size = [body, tool.body]
        .into_iter()
        .filter_map(Brep::bounding_box)
        .map(|b| b.max_distance_to_point(Point3::ORIGIN))
        .fold(0.0_f64, f64::max);
    // 1. Each cut's two sides.
    let mut lines = Vec::with_capacity(made.cuts.len());
    for (cut, &e) in made.cuts.iter().zip(edges) {
        let edge = body.edge(e).ok_or_else(defect)?;
        let (Some(on), Some(by)) = (
            edge.fins().next().and_then(|f| body.face(f.face)),
            tool.body.face(cut.tool_face),
        ) else {
            return Err(defect());
        };
        let reach = reach(on, by, cx.doc.resolution(), size);
        let mut beside: Vec<(FaceId, Option<f64>)> = Vec::with_capacity(2);
        if !cut.open && matches!(edge.shape(), EdgeShape::Curve { .. }) {
            for (i, way) in [1.0, -1.0].into_iter().enumerate() {
                for fin in edge.fins() {
                    let piece = body.face(fin.face).ok_or_else(defect)?;
                    if beside.len() > i {
                        break;
                    }
                    if let Some(h) = step_off(piece, cut, way, &tool, reach, budget, stop)? {
                        beside.push((fin.face, Some(h.signum())));
                    }
                }
            }
        }
        for fin in edge.fins() {
            if !beside.iter().any(|b| b.0 == fin.face) {
                beside.push((fin.face, None));
            }
        }
        lines.push(Line { cut, beside, reach });
    }
    let mut keep = vec![true; lines.len()];
    // 2. Pieces no step got out of, each a set of faces joined over edges that are no cut.
    let cut_edges: BTreeSet<EdgeId> = edges.iter().copied().collect();
    let region = crate::trim::regions(body, &cut_edges);
    let of = |f: &FaceId| region.get(f).copied();
    let mut around: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (k, l) in lines.iter().enumerate() {
        for r in l.beside.iter().filter_map(|b| of(&b.0)) {
            let ks = around.entry(r).or_default();
            if ks.last() != Some(&k) {
                ks.push(k);
            }
        }
    }
    let mut joined: BTreeSet<usize> = BTreeSet::new();
    let mut sides: BTreeMap<usize, f64> = BTreeMap::new();
    for (&r, ks) in &around {
        let near: Vec<&Line<'_>> = ks.iter().filter_map(|&k| lines.get(k)).collect();
        let seen = near
            .iter()
            .flat_map(|l| &l.beside)
            .find_map(|&(f, h)| h.filter(|_| of(&f) == Some(r)));
        if let Some(h) = seen {
            sides.insert(r, h);
            continue;
        }
        if joined.contains(&r) || near.iter().any(|l| l.cut.open) {
            continue;
        }
        match dip(body, r, &region, &near, &tool, budget, stop)? {
            Bound::Past => {}
            Bound::Unproved => {
                let faces = near.first().map(|l| [l.cut.face, l.cut.tool_face]);
                return Err(BooleanError::Unsupported(BooleanUnsupported::TouchDepth {
                    faces: faces.ok_or_else(defect)?,
                }));
            }
            Bound::Holds => {
                for &k in ks {
                    if let Some(keep) = keep.get_mut(k) {
                        *keep = false;
                    }
                }
                joined.extend(near.iter().flat_map(|l| &l.beside).filter_map(|b| of(&b.0)));
            }
        }
    }
    // The side of each piece once the shallow ones are joined to those beside them.
    let mut root = crate::trim::Joined::new(region.values().copied().max().map_or(0, |m| m + 1));
    for (l, _) in lines.iter().zip(&keep).filter(|(_, k)| !**k) {
        let rs: Vec<usize> = l.beside.iter().filter_map(|b| of(&b.0)).collect();
        if let [a, b] = *rs.as_slice() {
            root.join(a, b);
        }
    }
    let mut merged: BTreeMap<usize, Option<f64>> = BTreeMap::new();
    for (&r, &h) in &sides {
        merged
            .entry(root.of(r))
            .and_modify(|x| *x = x.filter(|&x| x == h))
            .or_insert(Some(h));
    }
    // 3. Touches.
    for (l, keep) in lines.iter().zip(keep.iter_mut()).filter(|(_, k)| **k) {
        if l.cut.open {
            continue;
        }
        let mut side = |&(f, h): &(FaceId, Option<f64>)| {
            h.or_else(|| merged.get(&root.of(of(&f)?)).copied().flatten())
        };
        let [a, b] = l.beside.as_slice() else {
            continue;
        };
        let (Some(a_side), Some(b_side)) = (side(a), side(b)) else {
            continue;
        };
        if a_side != b_side {
            continue;
        }
        let closed_form =
            l.cut.contact == Contact::Tangent && l.cut.stated.is_none() && l.cut.sampled.is_none();
        if !closed_form && !no_deeper(body, l, &tool, a_side, budget, stop)? {
            return Err(BooleanError::Unsupported(BooleanUnsupported::TouchDepth {
                faces: [l.cut.face, l.cut.tool_face],
            }));
        }
        *keep = false;
    }
    Ok(keep)
}

/// Whether every face of region `r` stays within the reach of the tool's faces that cut it.
fn dip(
    body: &Brep,
    r: usize,
    region: &BTreeMap<FaceId, usize>,
    near: &[&Line<'_>],
    tool: &ToolSide<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    let by: BTreeSet<FaceId> = near.iter().map(|l| l.cut.tool_face).collect();
    let reach = near.iter().map(|l| l.reach).fold(f64::INFINITY, f64::min);
    let mut out = Bound::Holds;
    for (&f, _) in region.iter().filter(|x| *x.1 == r) {
        let face = body.face(f).ok_or_else(defect)?;
        let mut best = Bound::Unproved;
        for g in &by {
            let t = tool.body.face(*g).ok_or_else(defect)?.surface();
            match bound(face, t, Asked::Near, reach, budget, stop)? {
                Bound::Holds => {
                    best = Bound::Holds;
                    break;
                }
                Bound::Past => best = Bound::Past,
                Bound::Unproved => {}
            }
        }
        match best {
            Bound::Holds => {}
            Bound::Past => return Ok(Bound::Past),
            Bound::Unproved => out = Bound::Unproved,
        }
    }
    Ok(out)
}

/// Whether the tool is proved to go no deeper than the reach past the target beside the touch
/// `l`, from the side `side`: over the pieces beside it against the tool's surface, or over the
/// tool's face against the target's.
fn no_deeper(
    body: &Brep,
    l: &Line<'_>,
    tool: &ToolSide<'_>,
    side: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let by = tool.body.face(l.cut.tool_face).ok_or_else(defect)?;
    let mut all = true;
    for (f, _) in &l.beside {
        let piece = body.face(*f).ok_or_else(defect)?;
        let mut one = false;
        // The sign of [`heights`] is its own (outward of the kind), so either is asked.
        for way in [side, -side] {
            one = one
                || bound(
                    piece,
                    by.surface(),
                    Asked::NotPast(way),
                    l.reach,
                    budget,
                    stop,
                )? == Bound::Holds;
        }
        all = all && one;
    }
    if all {
        return Ok(true);
    }
    let on = l
        .beside
        .first()
        .and_then(|b| body.face(b.0))
        .ok_or_else(defect)?;
    for way in [1.0, -1.0] {
        if bound(by, on.surface(), Asked::NotPast(way), l.reach, budget, stop)? == Bound::Holds {
            return Ok(true);
        }
    }
    Ok(false)
}
