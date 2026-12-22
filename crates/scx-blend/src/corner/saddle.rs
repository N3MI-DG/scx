// Written for solidcorex. Apache-2.0.
//! The saddle passes (row `PF2160`; the pin's #26824 and its two follow-ups,
//! `blend::blend_corner::mixed_saddle::mixed_saddle_plan`): which corners of three plane
//! rounds are built in two passes, the corner's odd round first and the other two, with the
//! tangent arc the first pass leaves between them, second.
//!
//! **The corners.** A vertex of exactly three edges, all asked, each a circle round of one
//! radius along a line between two planes. Two of them (the pair) share the plane `A` and
//! one radius `r`; the third (`odd`, radius `R`) lies between the pair's other faces and stands
//! square to `A`, or leans on it where `R > r` in one convexity. `2 theta` is the angle between
//! the pair's edges at the vertex.
//!
//! - **Both convexities**: the odd round bends the other way from the pair. Rounding `odd`
//!   first leaves on `A` an arc of radius `R` tangent to both pair edges; rounding the pair
//!   and that arc at `r` rolls the ball around `odd`'s cylinder: the ring saddle torus of major
//!   radius `R + r` and minor `r`. Taken only at or past the fold, `R >= R_fold = r sin(theta)
//!   / (1 - sin(theta))` (less a part in 10^6, the pin's margin): below it the one pass already
//!   builds that torus inside `A` (BL11 and BL32's passes, or the concave N x N corner, row
//!   `PF1712`).
//! - **One convexity, unequal radii** (`R != r`): rounding `odd` first leaves the arc of
//!   radius `R` on `A`; rounding the pair and the arc at `r` builds the torus of major radius
//!   `R - r` and minor `r` where `R > r`, or the tight corner (row `PF102`, [`crate::tight`])
//!   where `R < r`. Where `R > r` the odd edge may lean (row `PF4949`, the pin's #31628: the
//!   upright edge between two drafted walls of a pocket): its cylinder meets `A` in an arc of
//!   an ellipse, still tangent to both pair edges, and the second pass rolls `r` round that
//!   foot as along any other edge, in place of the torus. A leaning odd edge with `R < r`
//!   stays the setback. Three distinct radii stay the setback; three equal ones the ball, except
//!   (row `PF5591`, the pin's #34256 `overflowing_equal_odd_slot`) a convex corner whose one
//!   edge square to the other two is no longer than the radius and ends on a cliff (its far
//!   vertex meets other edges, none concave): that edge goes first and the second pass rolls
//!   the ball of the same radius round its arc, so the sphere is clipped at the cliff (a
//!   plate's corner rounded at or past its thickness).
//!
//! **Room** (the pin's): each pair edge must run on past the odd round's setback `R cot(theta)`
//! by ten of the body's approximation tolerances, summed over every saddle corner on it; each
//! odd edge past the pair radii of its saddle corners, so the second pass does not take the
//! first pass's round whole (a plate rounded all round, `r_top + r_bot >= H`), except an odd
//! edge of one overflowing corner (above), whose round the second pass takes whole. An odd edge's
//! other end must be a saddle corner of the same edge or carry no other asked edge, and no odd
//! edge may be a pair edge elsewhere. A corner that fails any of these is not a saddle corner
//! and keeps its route.
//!
//! Decided from the plan and the body before anything is built. Work: one pass over the plan's
//! corners, three directions and two lengths each.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{away, ball_round, plane_round, size_of};
use crate::plan::{Bend, Plan};
use crate::{BlendAsk, CornerKind, InsertError};
use scx_num::budget::Stopped;
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

/// How near square (a cosine) to both pair edges the odd edge stands square to `A` (the pin's
/// `1e-6`): the first pass's cylinder then meets `A` on an exact circle square to the odd edge.
const SQUARE: f64 = 1e-6;

/// The least sine and cosine of the half wedge taken (the pin's `1e-4`).
const HALF_WEDGE: f64 = 1e-4;

/// Equal radii: to a part in 10^12 of the larger, at least of 1 mm (the pin's `eq_r`).
const SAME_R: f64 = 1e-12;

/// The pin's margin below the fold radius (`1 - 1e-6`).
const FOLD_MARGIN: f64 = 1e-6;

/// The room each pass leaves, in approximation tolerances (the pin's `10 * tol`).
const ROOM: f64 = 10.0;

/// A floor bends both ways where its lesser principal curvature is past this share of its
/// greater ([`rolled`]): a plane's and a cylinder's lesser is nought, their NURBS images' within
/// their nets' error of it.
const CURVED: f64 = 1e-3;

/// One saddle corner (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SaddleCorner {
    /// The corner's vertex.
    pub(crate) vertex: VertexId,
    /// The odd round's edge, built in the first pass.
    pub(crate) odd: EdgeId,
    /// The pair's edges, built with the first pass's arc in the second.
    pub(crate) pair: [EdgeId; 2],
    /// Each pair edge run on through the vertices where only a seam parts its smooth curve
    /// ([`pair_run`], row `PF6274`), itself first: what the first pass leaves of the run is the
    /// pair's piece. A pair edge alone where no seam parts it.
    pub(crate) runs: [Vec<EdgeId>; 2],
    /// The pair's radius `r`.
    pub(crate) radius: f64,
}

/// The saddle passes of a blend (module docs): the odd edges, first, and their corners.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Saddle {
    /// The odd edges, built in the first pass, in the order the corners were found.
    pub(crate) first: Vec<EdgeId>,
    /// Every saddle corner.
    pub(crate) corners: Vec<SaddleCorner>,
}

/// The convex rounds first where a convex round ends on a chain of concave ones (row
/// `PF6218`): a corner of three asked edges, each a ball's circular round, one convex (`odd`)
/// and two concave of one radius (the pair; the convex radius may differ), its other edges at
/// the vertex only seams (both sides one face). Each of the convex edge's faces (the sides)
/// holds one pair edge; the pair's shared face (the floor) bends both ways
/// at the vertex, read from its own geometry, so a face and its NURBS image are one answer.
/// The convex round runs between the sides, so once it is built the floor meets it along an
/// arc tangent to both pair edges' pieces, and the concave ball rolls on along that arc round
/// the convex round: every edge rounded at its asked radius, the closing of the opened body
/// (a box's edges rounded, then its junction with a sphere, at any turn of the sphere's seam).
/// The pin's concave N x N patch there (`SmFilletCorner::Create`'s `ConcaveNByN`) is no round
/// of the asked radius on the sphere and leaves the corner a sharp notch where a seam runs
/// through it (bug:pin-sphere-box-mixed-corner-not-rolled). On a floor flat one way (a plane,
/// a cylinder, either's NURBS image) the pin's one pass stays: on a plane it is the ball's
/// own sweep (row `PF2308`); on a cylinder the two differ and are judged under row `PF6243`.
///
/// Room: the first pass must leave each pair edge a piece past the convex rounds of the corners
/// at its ends, by ten tolerances, so the arc has a piece to run on into. A pair edge is read
/// with the edges it runs on into through vertices where only a seam parts its smooth curve
/// ([`pair_run`]: never across a turn or the plan's chain break; row `PF6274`: the sphere's
/// seam ending on the junction a hair off the seam corner's turn leaves a short link inside the
/// setback, which is no feature of the solid); the second pass rounds what the first left of
/// the whole run. The round leaves the run at the first place from the vertex where the ball resting on its side touches the
/// other side too ([`Beside`]): between flat sides the setback `R cot(phi / 2)` along the side,
/// `phi` their wedge. It is read from the sides as they are, by points and normals: no side or
/// edge is recognized as a plane or a line, so a face and its NURBS image answer alike with
/// geometry promotion on or off (row `PF6099`), and curved sides are read by the same rule. A
/// run with no such piece leaves the plan on the pin's one pass.
///
/// Taken only where every Mixed corner of the plan is one, so each pass's corners are of one
/// convexity; the first pass is every convex asked edge. A corner whose style is the
/// setback's ([`crate::CornerChoice::Setback`]) is none. `None` where no corner is one or
/// another Mixed corner is not. Work: topology, one foot of each corner's vertex on its floor,
/// and one foot on a side for each ball placed ([`room`]: two for a run between two corners, one
/// for a run past one, up to some sixty a round more where the first place does not answer); on
/// NURBS faces each foot is a certified search.
///
/// # Errors
///
/// A spent budget or a stop in a foot; [`InsertError::Full`] where a NURBS floor's search fails
/// inside (scx's own defect); [`InsertError::SideClearance`] where a round's room on a side
/// cannot be read.
#[allow(clippy::too_many_lines)]
pub(crate) fn rolled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    let tol = body.resolution().approx().mm();
    let seam = |e: EdgeId| {
        body.edge(e).is_some_and(|edge| {
            let mut faces = edge.fins().map(|f| f.face);
            matches!((faces.next(), faces.next(), faces.next()), (Some(a), Some(b), None) if a == b)
        })
    };
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    let mut found: Vec<SaddleCorner> = Vec::new();
    // each corner's convex round beside its two pair edges' runs, and the room asked past it
    let mut beside: Vec<(Beside, f64)> = Vec::new();
    for c in plan.corners() {
        if !matches!(
            c.kind(),
            CornerKind::Mixed | CornerKind::Meet { bend: None }
        ) {
            continue;
        }
        let v = c.vertex();
        let blended = c.blended();
        let of = |bend: Bend| -> Vec<EdgeId> {
            blended
                .iter()
                .copied()
                .filter(|&e| super::bend_of(plan, e) == Some(bend))
                .collect()
        };
        let (convex, concave) = (of(Bend::Convex), of(Bend::Concave));
        let (&[odd], &[a, b]) = (convex.as_slice(), concave.as_slice()) else {
            return Ok(None);
        };
        if blended.len() != 3
            || !c.others().iter().all(|&e| seam(e))
            || !blended.iter().all(|&e| ball_round(plan, asks, e))
            || opts.corner_style(v) == crate::CornerChoice::Setback
        {
            return Ok(None);
        }
        let size = |e: EdgeId| size_of(plan, asks, e).map(Length::mm);
        let (Some(big_r), Some(r), Some(r_b)) = (size(odd), size(a), size(b)) else {
            return Ok(None);
        };
        // one radius along the pair, so the second pass rolls one ball along the arc
        if !same(r, r_b) {
            return Ok(None);
        }
        let (fa, fb, fo) = (faces_of(a), faces_of(b), faces_of(odd));
        let floor: Vec<FaceId> = fa
            .iter()
            .copied()
            .filter(|f| fb.contains(f) && !fo.contains(f))
            .collect();
        let &[floor] = floor.as_slice() else {
            return Ok(None);
        };
        let (Some(face), Some(at)) = (
            body.face(floor),
            body.vertex(v).map(scx_brep::Vertex::point),
        ) else {
            return Ok(None);
        };
        // the floor bends both ways at the vertex, whatever it is made of
        let Some(k) = bends(face.surface(), at, budget, stop)? else {
            return Ok(None);
        };
        if !bends_both_ways(k, r, tol) {
            return Ok(None);
        }
        // each pair edge run on through the vertices where only a seam parts it (row PF6274)
        let (Some(run_a), Some(run_b)) = (
            pair_run(body, plan, asks, v, a, r)?,
            pair_run(body, plan, asks, v, b, r)?,
        ) else {
            return Ok(None);
        };
        // the sides: each pair edge's face on the convex edge
        let side_of = |f: &[FaceId]| f.iter().copied().find(|x| fo.contains(x));
        let (Some(sa), Some(sb)) = (side_of(&fa), side_of(&fb)) else {
            return Ok(None);
        };
        if sa == sb {
            return Ok(None);
        }
        let mut make =
            |run: &[EdgeId], on, other| Beside::new(body, v, run, [on, other], big_r, budget, stop);
        let (Some(beside_a), Some(beside_b)) = (make(&run_a, sa, sb)?, make(&run_b, sb, sa)?)
        else {
            return Ok(None);
        };
        // the wedge `phi` the sides make at the vertex: cos phi = -(their normals' product)
        let (_, _, na) = beside_a.rest(body, 0.0)?;
        let (_, _, nb) = beside_b.rest(body, 0.0)?;
        let cos_phi = (-na.dot(nb)).clamp(-1.0, 1.0);
        let (sin_h, cos_h) = (
            ((1.0 - cos_phi) / 2.0).sqrt(),
            ((1.0 + cos_phi) / 2.0).sqrt(),
        );
        if !(sin_h > HALF_WEDGE && cos_h > HALF_WEDGE) {
            return Ok(None);
        }
        // ten tolerances further along a flat side the ball stands this much clearer
        let margin = ROOM * tol * 2.0 * sin_h * cos_h;
        beside.push((beside_a, margin));
        beside.push((beside_b, margin));
        found.push(SaddleCorner {
            vertex: v,
            odd,
            pair: [a, b],
            runs: [run_a, run_b],
            radius: r,
        });
    }
    if found.is_empty() {
        return Ok(None);
    }
    // room along each pair edge's run for the convex rounds of the corners on it
    for (i, (x, margin)) in beside.iter().enumerate() {
        let facing = beside.iter().enumerate().find(|(_, (y, _))| x.faces(y));
        let clear = match facing {
            // judged once for the run, from the first of its two corners
            Some((j, _)) if j < i => continue,
            Some((_, (y, theirs))) => room(body, (x, *margin), Some((y, *theirs)), budget, stop)?,
            None => room(body, (x, *margin), None, budget, stop)?,
        };
        if !clear {
            return Ok(None);
        }
    }
    let first: Vec<EdgeId> = plan
        .chains()
        .iter()
        .filter(|c| c.bend() == Bend::Convex)
        .flat_map(|c| c.chain().links().iter().map(crate::chain::Link::edge))
        .collect();
    Ok(Some(Saddle {
        first,
        corners: found,
    }))
}

/// Pair edge `first` of the corner at `v` run on from its far end through every vertex where
/// only a seam parts its smooth curve (row `PF6274`): the step the blend's own side chains take
/// ([`crate::chain::seam_continuation`]: a seam's vertex, or a bare vertex a turned seam left,
/// the next edge between the same two faces running on without a turn), into an edge the
/// plan holds in the same chain (never across the plan's chain break), asked as a ball's
/// circular round of the pair radius `r`. The run, `first` first; `None` where the run comes back to `v` or onto itself (a closed curve: no far end).
///
/// # Errors
///
/// [`InsertError::Full`] where the run-on test fails inside on edges the plan already chained
/// by that test (scx's own defect).
fn pair_run(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    first: EdgeId,
    r: f64,
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    let chain_of = |e: EdgeId| {
        plan.chains()
            .iter()
            .position(|c| c.chain().links().iter().any(|l| l.edge() == e))
    };
    let mut run = vec![first];
    let (mut from, mut cur) = (v, first);
    loop {
        let Some(edge) = body.edge(cur) else {
            return Ok(None);
        };
        let [s, t] = edge.ends();
        let o = if s == from { t } else { s };
        if o == from || o == v {
            return Ok(None);
        }
        let next = crate::chain::seam_continuation(body, cur, o).map_err(|_| InsertError::Full)?;
        let on = next.filter(|&n| {
            !run.contains(&n)
                && chain_of(n).is_some()
                && chain_of(n) == chain_of(cur)
                && ball_round(plan, asks, n)
                && size_of(plan, asks, n).is_some_and(|x| same(x.mm(), r))
        });
        match on {
            Some(n) => {
                run.push(n);
                (from, cur) = (o, n);
            }
            None => return Ok(Some(run)),
        }
    }
}

/// An edge of a run and its parameters where the run enters and leaves it.
type Piece = (EdgeId, [f64; 2]);

/// A convex round of radius `radius` beside one pair edge's run of its corner ([`rolled`]): the
/// ball rests on the side `on` along the run, from the corner's vertex `from`, and the round
/// leaves the run where that ball reaches the side `other` too. A place on the run is `s`, from
/// nought at the vertex to the number of its pieces: the piece's place in the run and the
/// share of its parameters passed.
#[derive(Debug, Clone)]
struct Beside {
    /// The run's first edge, the corner's pair edge ([`pair_run`]).
    first: Piece,
    /// The edges the run goes on into.
    then: Vec<Piece>,
    from: VertexId,
    on: FaceId,
    other: FaceId,
    radius: f64,
    /// The side `other` as the round meets it where its surface has ends: continued past them
    /// ([`Self::continued`]); `None` where the face's own surface is the whole of it.
    support: Option<Surface>,
    /// How far past the nearest point of the side a foot may be found: the search's own gap.
    gap: f64,
}

impl Beside {
    /// The round of `radius` from the vertex `from` along `run`, resting on the first of the
    /// two sides; `None` where the run holds a closed edge or one with no curve.
    ///
    /// # Errors
    ///
    /// As [`Self::rest`] and [`Self::continued`].
    fn new(
        body: &Brep,
        from: VertexId,
        run: &[EdgeId],
        [on, other]: [FaceId; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let mut at = from;
        let mut pieces = Vec::with_capacity(run.len());
        for &e in run {
            let Some(edge) = body.edge(e) else {
                return Ok(None);
            };
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                return Ok(None);
            };
            let [s, t] = edge.ends();
            let (span, to) = match (s == at, t == at) {
                (true, false) => ([interval.min(), interval.max()], t),
                (false, true) => ([interval.max(), interval.min()], s),
                _ => return Ok(None),
            };
            pieces.push((e, span));
            at = to;
        }
        let mut pieces = pieces.into_iter();
        let Some(first) = pieces.next() else {
            return Ok(None);
        };
        let mut beside = Self {
            first,
            then: pieces.collect(),
            from,
            on,
            other,
            radius,
            support: None,
            gap: 0.0,
        };
        beside.continued(body, budget, stop)?;
        Ok(Some(beside))
    }

    /// Reads the side `other` as the round meets it. A plane or a quadric goes on by itself. A
    /// net or a procedural surface ends where its face was cut from it, and the tangent plane
    /// there says nothing of the continuation the round is traced on ([`scx_surface::extend`]),
    /// so the side is continued past each end by twice the longer of the radius and the
    /// setback `R cot(phi / 2)` of the wedge at the vertex: the round's contact is inside. Where
    /// it has no continuation that long (a rational net's weights run out), by the longest of
    /// the half, the quarter and the eighth of it that it has, else it stays as it is; what a
    /// ball whose nearest point is an end of it says is not read ([`Stand::ended`]). A closed
    /// direction has no end.
    fn continued(
        &mut self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        let (edge, p, n) = self.rest(body, 0.0)?;
        let undecided = |cause| self.undecided(edge, self.other, cause);
        let own = body
            .face(self.other)
            .ok_or_else(|| undecided(None))?
            .surface();
        if !matches!(own, Surface::Nurbs(_) | Surface::Procedural(_)) {
            return Ok(());
        }
        let uv = match own.invert(p, None, None, budget, stop) {
            Ok(uv) => uv.into_foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
            Err(SurfaceError::Stopped) => return Err(Stopped.into()),
            Err(e) => return Err(undecided(Some(e))),
        };
        let m = own
            .normal(uv, [Approach::Above; 2])
            .and_then(|m| crate::chain::outward(body, self.other, Vec3::from(m)))
            .ok_or_else(|| undecided(None))?;
        // cot(phi / 2), phi the wedge: cos phi = -(n . m)
        let cot = (1.0 - n.dot(m)) / n.cross(m).length();
        let long = 2.0 * self.radius * cot.max(1.0);
        let jet = own.jet::<1>(uv, [Approach::Above; 2]);
        let tol = body.resolution().approx().mm();
        let mut wide = own.clone();
        for (axis, along) in [(0, jet.get(1, 0)), (1, jet.get(0, 1))] {
            let d = wide.domain();
            let (ParamDomain::Bounded(x), Some(speed)) =
                (if axis == 0 { d.u } else { d.v }, along.map(Vec3::length))
            else {
                continue;
            };
            let other = if axis == 0 { d.v } else { d.u };
            let across = if axis == 0 { uv.y } else { uv.x };
            let at = |t: f64| {
                wide.point(if axis == 0 {
                    Point2::new(t, across)
                } else {
                    Point2::new(across, t)
                })
            };
            let closed = (at(x.min()) - at(x.max())).length() <= tol;
            let ParamDomain::Bounded(y) = other else {
                continue;
            };
            if closed {
                continue;
            }
            for share in [1.0, 0.5, 0.25, 0.125] {
                let by = share * long / speed;
                let to = if axis == 0 {
                    Extent2d::from_bounds(x.min() - by, y.min(), x.max() + by, y.max())
                } else {
                    Extent2d::from_bounds(y.min(), x.min() - by, y.max(), x.max() + by)
                };
                if let Some(Ok(more)) = to.map(|to| scx_surface::extend(&wide, to)) {
                    wide = more.surface;
                    break;
                }
            }
        }
        let size = whole_box(&wide)
            .and_then(|b| wide.box_over(b))
            .map_or(0.0, |b| b.size().length());
        // the search's gap (`Surface::invert`): 1e-12 of the net's size and the distance, which
        // is no more than some radii here, four times over
        self.gap = 4e-12 * (size + 8.0 * self.radius);
        self.support = Some(wide);
        Ok(())
    }

    /// The side the ball is to clear ([`Self::continued`]).
    fn side<'a>(&'a self, body: &'a Brep) -> Option<&'a Surface> {
        match &self.support {
            Some(s) => Some(s),
            None => Some(body.face(self.other)?.surface()),
        }
    }

    /// The run's pieces in order.
    fn pieces(&self) -> impl DoubleEndedIterator<Item = &Piece> + '_ {
        core::iter::once(&self.first).chain(&self.then)
    }

    /// The run's edges in order.
    fn edges(&self) -> impl DoubleEndedIterator<Item = EdgeId> + '_ {
        self.pieces().map(|p| p.0)
    }

    /// The run's far end: how many edges it has.
    #[allow(clippy::cast_precision_loss)]
    fn end(&self) -> f64 {
        (1 + self.then.len()) as f64
    }

    /// Whether `other` is the round at the far end of the same run, read the other way.
    fn faces(&self, other: &Self) -> bool {
        self.from != other.from && self.edges().eq(other.edges().rev())
    }

    /// The edge at `s` and its parameter there.
    fn place(&self, s: f64) -> (EdgeId, f64) {
        let (mut edge, [mut a, mut b]) = self.first;
        let mut share = s;
        for &(e, [enters, leaves]) in &self.then {
            if share < 1.0 {
                break;
            }
            (edge, a, b, share) = (e, enters, leaves, share - 1.0);
        }
        // the ends as they are stored
        let t = if share >= 1.0 { b } else { a + (b - a) * share };
        (edge, t)
    }

    /// The refusal where the round's clearance of `side` cannot be read.
    fn undecided(&self, edge: EdgeId, side: FaceId, cause: Option<SurfaceError>) -> InsertError {
        InsertError::SideClearance {
            vertex: self.from,
            edge,
            side,
            cause,
        }
    }

    /// The run's point at `s` and its side's unit normal out of the material there, read from
    /// the edge's own trace on the side.
    fn rest(&self, body: &Brep, s: f64) -> Result<(EdgeId, Point3, Vec3), InsertError> {
        let (e, t) = self.place(s);
        let read = || {
            let edge = body.edge(e)?;
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                return None;
            };
            let u = edge.uses().find(|u| u.face().id() == self.on)?;
            let UseGeom::Pcurve { curve: trace, .. } = u.geom() else {
                return None;
            };
            let n = u
                .face()
                .surface()
                .normal(trace.point(t), [Approach::Above; 2])?;
            let n = crate::chain::outward(body, self.on, Vec3::from(n))?;
            Some((e, curve.point(t), n))
        };
        read().ok_or_else(|| self.undecided(e, self.on, None))
    }

    /// Where the ball resting on the side at the run's `s` stands under the other side.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop; [`InsertError::SideClearance`] where either side has no normal
    /// there or the centre's foot on the other side is not found.
    fn stand(
        &self,
        body: &Brep,
        s: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Stand, InsertError> {
        let (edge, p, n) = self.rest(body, s)?;
        let centre = p - n * self.radius;
        let undecided = |cause| self.undecided(edge, self.other, cause);
        let side = self.side(body).ok_or_else(|| undecided(None))?;
        let uv = match side.invert(centre, None, None, budget, stop) {
            Ok(uv) => uv.into_foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
            Err(SurfaceError::Stopped) => return Err(Stopped.into()),
            Err(e) => return Err(undecided(Some(e))),
        };
        let m = side
            .normal(uv, [Approach::Above; 2])
            .and_then(|m| crate::chain::outward(body, self.other, Vec3::from(m)))
            .ok_or_else(|| undecided(None))?;
        let to = side.point(uv) - centre;
        let (depth, away) = (to.dot(m), to.length());
        // an end's foot square to the side is a foot like any other (a closed side's seam); the
        // search's gap lets a square one lean by sqrt(2 gap away)
        let d = side.domain();
        let end = |d: ParamDomain, x: f64| match d {
            ParamDomain::Bounded(b) => !(b.min() < x && x < b.max()),
            _ => false,
        };
        let lean = (to - m * depth).length();
        let ended =
            (end(d.u, uv.x) || end(d.v, uv.y)) && lean * lean > 16.0 * self.gap * (away + self.gap);
        Ok(Stand {
            at: p,
            centre,
            depth,
            away,
            ended,
        })
    }

    /// Whether the ball's centre is outside the other side wherever it goes within `reach` of
    /// where it stands at `ball`, outside: so it is nowhere there clear of it.
    ///
    /// The nearest point alone does not say so: a net may wind back beside itself, and the
    /// nearest point jump from a turn seen from outside to one seen from inside. A plane, a
    /// cylinder, a cone's nappe, a sphere or a ring torus parts space in two, so the centre
    /// changes sides only by meeting it, farther than `reach`. On any other surface every part
    /// near enough to be nearest from somewhere within `reach` is proved to show the centre its
    /// outer side, piece by piece: a box of its points and a cone of its normals. No more than
    /// [`PARTS`] pieces are looked at.
    fn outside(
        &self,
        body: &Brep,
        ball: &Stand,
        reach: f64,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        if !(ball.depth < 0.0 && ball.away - self.gap > reach) {
            return Ok(false);
        }
        let Some(side) = self.side(body) else {
            return Ok(false);
        };
        match side {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => {
                return Ok(true);
            }
            Surface::Torus(t) if t.major().mm().abs() > t.minor().mm().abs() => return Ok(true),
            _ => {}
        }
        let Some(all) = whole_box(side) else {
            return Ok(false);
        };
        let mut open = vec![all];
        let mut parts = 0_usize;
        while let Some(r) = open.pop() {
            budget.charge(1)?;
            parts += 1;
            if parts > PARTS {
                return Ok(false);
            }
            let Some(b) = side.box_over(r) else {
                return Ok(false);
            };
            let c = ball.centre;
            if b.min_distance_to_point(c) > ball.away + 2.0 * reach {
                continue;
            }
            let to = b.mid() - c;
            let shown = side
                .normal_cone_over(r)
                .and_then(|(axis, half)| {
                    let axis = crate::chain::outward(body, self.other, axis)?;
                    let lean = fmath::atan2(axis.cross(to).length(), axis.dot(to));
                    let most = to.length() * fmath::cos((lean - half).max(0.0));
                    Some(most + 0.5 * b.size().length() + reach < 0.0)
                })
                .unwrap_or(false);
            if !shown {
                let (x, y, m) = (r.min(), r.max(), r.mid());
                for (a, b) in [
                    (x, m),
                    (Point2::new(m.x, x.y), Point2::new(y.x, m.y)),
                    (Point2::new(x.x, m.y), Point2::new(m.x, y.y)),
                    (m, y),
                ] {
                    match Extent2d::from_bounds(a.x, a.y, b.x, b.y) {
                        Some(q) => open.push(q),
                        None => return Ok(false),
                    }
                }
            }
        }
        Ok(true)
    }

    /// How far the ball resting on the side at the run's `s` stands clear of the other side: its
    /// centre's depth under that side less its radius. Never positive at the vertex, nought where
    /// the round leaves the run. Between two flat sides it grows by the wedge's sine along the
    /// side and is nought at the setback `R cot(phi / 2)`. Below any number where the side's
    /// nearest point is an end of it ([`Stand::ended`]).
    ///
    /// # Errors
    ///
    /// As [`Self::stand`].
    fn clear_at(
        &self,
        body: &Brep,
        s: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, InsertError> {
        let ball = self.stand(body, s, budget, stop)?;
        Ok(if ball.ended {
            f64::NEG_INFINITY
        } else {
            ball.depth - self.gap - self.radius
        })
    }

    /// The farthest the ball's centre gets, over the places `[lo, hi]` of one piece of the run,
    /// from where it is at one of them whose point is `p`: the run's points lie in a box
    /// ([`scx_curve::Curve::enclose_over`]) and the side's normals along its trace in a cone of
    /// half angle `h` ([`scx_surface::Surface::normal_cone_over`]), so two of them differ by
    /// `2 sin h` at most. `None` where either has no bound (the piece is too long).
    fn reach(&self, body: &Brep, [lo, hi]: [f64; 2], p: Point3) -> Option<f64> {
        let (e, t0) = self.place(lo);
        // the piece's end is the next one's start
        let t1 = match self.place(hi) {
            (f, t) if f == e => t,
            _ => self
                .pieces()
                .find(|x| x.0 == e)
                .map(|&(_, [_, leaves])| leaves)?,
        };
        let (a, b) = (t0.min(t1), t0.max(t1));
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        let u = edge.uses().find(|u| u.face().id() == self.on)?;
        let UseGeom::Pcurve { curve: trace, .. } = u.geom() else {
            return None;
        };
        let q = curve.enclose_over(a, b);
        let far = |x: scx_num::interval::Ivl, c: f64| (x.hi - c).abs().max((x.lo - c).abs());
        let along = Vec3::new(far(q.x, p.x), far(q.y, p.y), far(q.z, p.z)).length();
        let uv = trace.enclose_over(a, b);
        let over = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
        let (_, h) = u.face().surface().normal_cone_over(over)?;
        let reach = along + 2.0 * self.radius * fmath::sin(h);
        reach.is_finite().then_some(reach)
    }

    /// The first place of the run, up to `until`, where the ball stands clear by `margin`, or
    /// with `any` whichever is found first; `None` where it does so nowhere.
    ///
    /// Nothing is assumed of how the clearance runs along the edge: the run is searched from the
    /// vertex, a piece at a time, and a piece is passed over only where the ball is proved not to
    /// stand clear by twice the margin anywhere on it. The centre's distance from the other side
    /// changes by no more than the centre moves ([`Self::reach`]) and is never less than its
    /// depth, so the distance found at the piece's middle, itself no less than the true one, and
    /// the reach bound every depth on it, wherever the nearest point jumps to; and a centre
    /// proved outside the side all over the piece ([`Self::outside`]) is clear nowhere on it. Any
    /// other piece is halved, down to the margin.
    ///
    /// # Errors
    ///
    /// As [`Self::stand`]; [`InsertError::SideClearance`] too where a piece no longer than the
    /// margin is not settled (the ball is farther from the side than its radius, but the nearest
    /// point is an end of the side or the ball's side of it is not proved), or [`PIECES`] pieces
    /// do not settle the run (a ball that all but touches the other side all along it).
    fn leaves(
        &self,
        body: &Brep,
        until: f64,
        margin: f64,
        any: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let mut looked = 0_usize;
        first_clear(1 + self.then.len(), until, any, |[lo, hi]| {
            stop.check()?;
            budget.charge(1)?;
            let mid = lo + (hi - lo) / 2.0;
            looked += 1;
            if looked > PIECES {
                return Err(self.undecided(self.place(mid).0, self.other, None));
            }
            let ball = self.stand(body, mid, budget, stop)?;
            let reach = self.reach(body, [lo, hi], ball.at).unwrap_or(f64::INFINITY);
            if !ball.ended && ball.depth - self.gap - self.radius > margin {
                return Ok(Look::Clear {
                    fine: reach <= margin,
                });
            }
            if ball.away + reach - self.radius <= 2.0 * margin
                || self.outside(body, &ball, reach, budget)?
            {
                return Ok(Look::Never);
            }
            if reach <= margin {
                return Err(self.undecided(self.place(mid).0, self.other, None));
            }
            Ok(Look::Unsure)
        })
    }
}

/// What a look at one piece of a run tells ([`first_clear`]).
enum Look {
    /// The piece's middle is clear; `fine` where the piece is too short to look closer.
    Clear { fine: bool },
    /// No place on the piece is clear, proved.
    Never,
    /// Neither: its halves are looked at.
    Unsure,
}

/// The first clear place of a run of `pieces` pieces up to `until`, or with `any` whichever is
/// found first: `look` at each piece from the start on, halving where it cannot tell. Every
/// place before the one returned, and every place where none is, lies on a piece `look` proved
/// never clear, however many crests the clearance has.
fn first_clear(
    pieces: usize,
    until: f64,
    any: bool,
    mut look: impl FnMut([f64; 2]) -> Result<Look, InsertError>,
) -> Result<Option<f64>, InsertError> {
    // the pieces to look at, the nearest the start last
    let mut open: Vec<[f64; 2]> = Vec::new();
    let mut from = 0.0;
    for _ in 0..pieces {
        if from < until {
            open.push([from, until.min(from + 1.0)]);
        }
        from += 1.0;
    }
    open.reverse();
    let mut found: Option<f64> = None;
    while let Some([lo, hi]) = open.pop() {
        if found.is_some_and(|s| lo >= s) {
            break;
        }
        let mid = lo + (hi - lo) / 2.0;
        match look([lo, hi])? {
            Look::Clear { fine } => {
                found = Some(mid);
                if any || fine {
                    break;
                }
                open.push([lo, mid]);
            }
            Look::Never => {}
            Look::Unsure => open.extend([[mid, hi], [lo, mid]]),
        }
    }
    Ok(found)
}

/// The ball of a [`Beside`] at one place of its run.
struct Stand {
    /// The run's point there.
    at: Point3,
    /// The ball's centre.
    centre: Point3,
    /// The depth of the ball's centre under the other side, along that side's normal at the
    /// centre's nearest point on it: negative outside.
    depth: f64,
    /// The centre's distance from that nearest point, never less than `depth`.
    away: f64,
    /// The nearest point is an end of the side as it was continued, and not square under the
    /// centre: the side past it may come nearer, so nothing says the ball is clear.
    ended: bool,
}

/// The whole parameter box of a surface bounded both ways.
fn whole_box(s: &Surface) -> Option<Extent2d> {
    let d = s.domain();
    match (d.u, d.v) {
        (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) => Some(Extent2d::from_intervals(u, v)),
        _ => None,
    }
}

/// The most pieces of a side [`Beside::outside`] looks at in one look.
const PARTS: usize = 256;

/// The most pieces of a run [`Beside::leaves`] looks at before it says it cannot tell. A flat
/// or evenly curved side takes some two for each halving of the run down to the margin, under
/// sixty.
const PIECES: usize = 4096;

/// Whether the convex rounds at the ends of one run (`near` alone, or with `far`, the facing
/// corner's, read from the run's far end) leave a piece of it, each with the margin asked past
/// it, shared between the two.
///
/// A round leaves the run at the first place its ball no longer touches the other side
/// ([`Beside::leaves`]); a piece is left where the near round has left before the far one, read
/// back from the far end, begins. A place where the ball is clear proves its round left before
/// it: at the vertex the centre is no farther from the other side than the radius, the vertex
/// being on both, and the distance is continuous.
///
/// The two rounds need not stand clear at one place together: past its own round's end a ball
/// may touch the other side's surface again (a bar whose ends are arcs of a small cylinder, a
/// post's four round sides on one cylinder, row `PF6528`), which says nothing of the round. So
/// each is looked for by itself, which also reads a side and its NURBS image alike where the
/// image goes on past its corners less far; the run's middle (its end, for one round alone) is
/// only asked first because it mostly answers for both.
///
/// # Errors
///
/// As [`Beside::leaves`].
fn room(
    body: &Brep,
    (near, margin): (&Beside, f64),
    far: Option<(&Beside, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let end = near.end();
    let Some((far, theirs)) = far else {
        return Ok(near.clear_at(body, end, budget, stop)? > margin
            || near
                .leaves(body, end, margin, true, budget, stop)?
                .is_some());
    };
    let (margin, theirs) = (margin / 2.0, theirs / 2.0);
    let mid = end / 2.0;
    if near.clear_at(body, mid, budget, stop)? > margin
        && far.clear_at(body, mid, budget, stop)? > theirs
    {
        return Ok(true);
    }
    let Some(left) = near.leaves(body, end, margin, false, budget, stop)? else {
        return Ok(false);
    };
    let rest = end - left;
    Ok(far.clear_at(body, rest, budget, stop)? > theirs
        || far
            .leaves(body, rest, theirs, true, budget, stop)?
            .is_some())
}

/// The principal curvatures of `surface` at `p`'s foot on it
/// ([`scx_surface::Surface::principal_curvatures`]); `None` where it has no normal there.
fn bends(
    surface: &scx_surface::Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, InsertError> {
    let uv = match surface.invert(p, None, None, budget, stop) {
        Ok(uv) => uv.into_foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
        Err(SurfaceError::Stopped) => return Err(Stopped.into()),
        Err(_) => return Err(InsertError::Full),
    };
    Ok(surface.principal_curvatures(uv, [Approach::Above; 2]))
}

/// Whether principal curvatures `k` bend a floor both ways for a ball of radius `r` at
/// tolerance `tol`: each resolved, bending the floor by more than twice the tolerance across
/// the ball's width (`|k| r^2 / 2 > 2 tol`, past any rounding of a flat direction: a plane's
/// NURBS image reads 1e-17), and the lesser past [`CURVED`] of the greater.
fn bends_both_ways(k: [f64; 2], r: f64, tol: f64) -> bool {
    let (lo, hi) = (k[0].abs().min(k[1].abs()), k[0].abs().max(k[1].abs()));
    lo * r * r / 2.0 > 2.0 * tol && lo > CURVED * hi
}

/// A corner read as a saddle before the room checks across corners.
struct Candidate {
    corner: SaddleCorner,
    /// How far the odd round reaches along each of the corner's pair edges from the vertex.
    setback: [f64; 2],
    /// An equal-radius convex corner whose ball reaches the odd edge's far cliff end (the
    /// pin's `overflows_odd`): the second pass takes the odd round whole on purpose.
    overflows: bool,
}

/// The saddle passes of `asks` planned as `plan` on `body` (module docs); `None` where no
/// corner is one. A corner whose style is the setback's ([`crate::CornerChoice::Setback`],
/// row `PF5508`) is none: it is set back and filled in the one pass. One whose style is the
/// rolling ball's reaches here only where the ball rolls there, the suitcase
/// (`crate::insert`'s `corner_styles_checked` refuses the others first).
///
/// # Errors
///
/// A spent budget or a stop, or an edge at an overflowing corner's cliff whose convexity
/// cannot be read ([`crate::rollover::cusp::is_concave`]; the pin's `is_concave_edge`).
pub(crate) fn saddle(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    let tol = body.resolution().approx().mm();
    let asked = |e: EdgeId| {
        plan.chains()
            .iter()
            .any(|c| c.chain().links().iter().any(|l| l.edge() == e))
    };
    let mut candidates: Vec<Candidate> = Vec::new();
    for c in plan.corners() {
        if !matches!(c.kind(), CornerKind::Meet { .. } | CornerKind::Mixed)
            || !c.others().is_empty()
            || opts.corner_style(c.vertex()) == crate::CornerChoice::Setback
        {
            continue;
        }
        let overflow =
            overflowing_odd(body, plan, asks, c.vertex(), c.blended(), tol, budget, stop)?;
        if let Some(found) = candidate(body, plan, asks, c.vertex(), c.blended(), tol, overflow) {
            candidates.push(found);
        }
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    // an odd edge's other end is a saddle corner of the same edge or has no other asked edge
    let mut odd: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        if !odd.contains(&c.corner.odd) {
            odd.push(c.corner.odd);
        }
    }
    odd.retain(|&e| {
        body.edge(e).is_some_and(|edge| {
            edge.ends().into_iter().all(|v| {
                candidates
                    .iter()
                    .any(|c| c.corner.odd == e && c.corner.vertex == v)
                    || body
                        .vertex(v)
                        .is_some_and(|x| x.edges().all(|o| o.id() == e || !asked(o.id())))
            })
        })
    });
    // nor a pair edge of another corner, whose pair is not itself first
    candidates
        .retain(|c| odd.contains(&c.corner.odd) && !c.corner.pair.iter().any(|p| odd.contains(p)));
    // room along each edge for every corner on it, summed
    let length = |e: EdgeId| {
        body.edge(e).and_then(|edge| {
            let [a, b] = edge.ends();
            Some((body.vertex(a)?.point() - body.vertex(b)?.point()).length())
        })
    };
    let fits = |e: EdgeId, need: f64| length(e).is_some_and(|len| roomy(need, len, tol));
    let mut dropped: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        let o = c.corner.odd;
        let reach: f64 = candidates
            .iter()
            .filter(|x| x.corner.odd == o)
            .map(|x| x.corner.radius)
            .sum();
        let crowded = c.corner.pair.iter().any(|&p| {
            let back: f64 = candidates
                .iter()
                .flat_map(|x| x.corner.pair.into_iter().zip(x.setback))
                .filter(|&(e, _)| e == p)
                .map(|(_, back)| back)
                .sum();
            !fits(p, back)
        });
        // one overflowing corner on the odd edge: the second pass takes its round whole
        let single_overflow =
            c.overflows && candidates.iter().filter(|x| x.corner.odd == o).count() == 1;
        if (crowded || !(single_overflow || fits(o, reach))) && !dropped.contains(&o) {
            dropped.push(o);
        }
    }
    candidates.retain(|c| !dropped.contains(&c.corner.odd));
    if candidates.is_empty() {
        return Ok(None);
    }
    let mut first: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        if !first.contains(&c.corner.odd) {
            first.push(c.corner.odd);
        }
    }
    // every other asked edge goes second: none left means one pass
    if !plan
        .chains()
        .iter()
        .any(|c| c.chain().links().iter().any(|l| !first.contains(&l.edge())))
    {
        return Ok(None);
    }
    Ok(Some(Saddle {
        first,
        corners: candidates.into_iter().map(|c| c.corner).collect(),
    }))
}

/// Of a convex corner at `v` of three asked plane rounds of one radius `r`, the slot in
/// `blended` of its one edge that is no longer than `r` (ten tolerances over, the pin's), square
/// to the other two (the pin's `1e-6`), and whose far vertex meets other edges, none of them
/// concave (a cliff): the pin's `overflowing_equal_odd_slot` (#34256). `None` where the corner
/// is not such, or two edges are.
///
/// # Errors
///
/// As [`saddle`].
#[allow(clippy::too_many_arguments)]
fn overflowing_odd(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let &[e0, e1, e2] = blended else {
        return Ok(None);
    };
    let edges = [e0, e1, e2];
    let mut radius: Option<f64> = None;
    let mut dirs = [Vec3::new(0.0, 0.0, 0.0); 3];
    for (slot, &e) in edges.iter().enumerate() {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return Ok(None);
        }
        if super::bend_of(plan, e) != Some(Bend::Convex) {
            return Ok(None);
        }
        let Some(r) = size_of(plan, asks, e).map(Length::mm) else {
            return Ok(None);
        };
        let one = radius.is_none_or(|r0| (r - r0).abs() <= SAME_R * r.max(r0).max(1.0));
        if !(r.is_finite() && r > 0.0 && one) {
            return Ok(None);
        }
        radius.get_or_insert(r);
        let Ok((dir, _)) = away(body, e, v) else {
            return Ok(None);
        };
        if let Some(d) = dirs.get_mut(slot) {
            *d = dir;
        }
    }
    let Some(radius) = radius else {
        return Ok(None);
    };
    let mut found = None;
    for (slot, &e) in edges.iter().enumerate() {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let [s, t] = edge.ends();
        let (Some(ps), Some(pt)) = (body.vertex(s), body.vertex(t)) else {
            continue;
        };
        let len = (ps.point() - pt.point()).length();
        if !(s != t && len.is_finite() && len <= radius + ROOM * tol) {
            continue;
        }
        let d = dirs.get(slot).copied().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let square = dirs
            .iter()
            .enumerate()
            .all(|(i, other)| i == slot || d.dot(*other).abs() <= SQUARE);
        if !square {
            continue;
        }
        let far = if s == v { t } else { s };
        let Some(far) = body.vertex(far) else {
            continue;
        };
        let mut other = false;
        let mut concave = false;
        for o in far.edges().map(scx_brep::Edge::id).filter(|&o| o != e) {
            if crate::rollover::cusp::is_concave(body, o, radius, budget, stop)? {
                concave = true;
                break;
            }
            other = true;
        }
        if !other || concave {
            continue;
        }
        if found.is_some() {
            return Ok(None);
        }
        found = Some(slot);
    }
    Ok(found)
}

/// The corner at `v` of the three asked edges `blended` read as a saddle corner, with its odd
/// round's setback along each of the pair (`R cot(theta)`, or [`leaning_setbacks`]); `None` where it is not one (module docs).
/// `overflow` is the corner's [`overflowing_odd`] slot.
fn candidate(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    overflow: Option<usize>,
) -> Option<Candidate> {
    let &[e0, e1, e2] = blended else {
        return None;
    };
    if e0 == e1 || e1 == e2 || e0 == e2 {
        return None;
    }
    let edges = [e0, e1, e2];
    let mut read: Vec<(f64, Vec3, [FaceId; 2], bool)> = Vec::with_capacity(3);
    for &e in &edges {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return None;
        }
        let r = size_of(plan, asks, e).map(Length::mm)?;
        if !(r.is_finite() && r > 0.0) {
            return None;
        }
        let (dir, fs) = away(body, e, v).ok()?;
        if fs[0] == fs[1] {
            return None;
        }
        read.push((r, dir, fs, super::bend_of(plan, e)? == Bend::Concave));
    }
    let [(r0, _, _, c0), (r1, _, _, c1), (r2, _, _, c2)] = *read.as_slice() else {
        return None;
    };
    let radii = [r0, r1, r2];
    let concave = [c0, c1, c2];
    let concaves = concave.iter().filter(|&&c| c).count();
    let mixed = concaves == 1 || concaves == 2;
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    let (odd, overflows) = if mixed {
        let odd_concave = concaves == 1;
        (concave.iter().position(|&c| c == odd_concave)?, false)
    } else {
        // one convexity: a unique radius beside an equal pair, or an equal convex corner whose
        // one short square edge ends on a cliff (row PF5591)
        if same(r0, r1) && !same(r2, r0) {
            (2, false)
        } else if same(r0, r2) && !same(r1, r0) {
            (1, false)
        } else if same(r1, r2) && !same(r0, r1) {
            (0, false)
        } else if concaves == 0 && same(r0, r1) && same(r0, r2) {
            (overflow?, true)
        } else {
            return None;
        }
    };
    let (a, b) = match odd {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let (big_r, r, r_b) = (*radii.get(odd)?, *radii.get(a)?, *radii.get(b)?);
    // one radius along the pair, so the second pass rolls one ball along the arc
    if !same(r, r_b) {
        return None;
    }
    let (fa, fb, fo) = (read.get(a)?.2, read.get(b)?.2, read.get(odd)?.2);
    let (_, wall_a, wall_b) = shared_face(fa, fb)?;
    if !(fo == [wall_a, wall_b] || fo == [wall_b, wall_a]) {
        return None;
    }
    let (d_odd, d_a, d_b) = (read.get(odd)?.1, read.get(a)?.1, read.get(b)?.1);
    let lean = [d_odd.dot(d_a), d_odd.dot(d_b)];
    let square = lean.iter().all(|c| c.abs() <= SQUARE);
    // an equal overflowing corner has R = r, so it stays square
    if !square && (mixed || big_r <= r) {
        return None;
    }
    // the half wedge from the pair's angle: cos 2θ = d_a · d_b
    let cos_2t = d_a.dot(d_b).clamp(-1.0, 1.0);
    let sin_t = ((1.0 - cos_2t) / 2.0).sqrt();
    let cos_t = ((1.0 + cos_2t) / 2.0).sqrt();
    if !(sin_t > HALF_WEDGE && cos_t > HALF_WEDGE) {
        return None;
    }
    // both convexities: only at or past the fold
    if mixed {
        let fold = r * sin_t / (1.0 - sin_t);
        if !(big_r >= fold * (1.0 - FOLD_MARGIN)) {
            return None;
        }
    }
    let setback = if square {
        [big_r * cos_t / sin_t; 2]
    } else {
        leaning_setbacks(big_r, d_odd, [d_a, d_b])?
    };
    let length = |e: EdgeId| {
        body.edge(e).and_then(|edge| {
            let [s, t] = edge.ends();
            (s != t).then_some(())?;
            Some((body.vertex(s)?.point() - body.vertex(t)?.point()).length())
        })
    };
    let (ea, eb) = (*edges.get(a)?, *edges.get(b)?);
    let [back_a, back_b] = setback;
    if !(roomy(back_a, length(ea)?, tol) && roomy(back_b, length(eb)?, tol)) {
        return None;
    }
    Some(Candidate {
        corner: SaddleCorner {
            vertex: v,
            odd: *edges.get(odd)?,
            pair: [ea, eb],
            runs: [vec![ea], vec![eb]],
            radius: r,
        },
        setback,
        overflows,
    })
}

/// Whether an edge of length `len` runs on past `need` by the room a pass leaves ([`ROOM`]).
fn roomy(need: f64, len: f64, tol: f64) -> bool {
    need + ROOM * tol < len
}

/// How far a leaning odd round of radius `big_r` reaches along each pair edge from the vertex:
/// its rail on a wall runs along the odd edge at `R cot(alpha / 2)` from it, `alpha` the walls'
/// angle measured square to the odd edge, and crosses the pair edge on that wall, which stands
/// at the sine of its own angle with the odd edge to it. `d_odd` and `pair` are the edges' unit
/// directions from the vertex. Square, both are `R cot(theta)`. `None` where an angle is too
/// thin to read ([`HALF_WEDGE`]).
///
/// The sines are lengths, never `1 - cos^2`: `|Z x A|` and `|Z x B|` for the pair edges' angles
/// with the odd edge `Z`, and half the length of the difference and of the sum of those two
/// crosses, made unit, for the sine and cosine of `alpha / 2`. Read from cosines, a thin angle
/// keeps only the square root of the rounding: at sine 1.01e-4 and `alpha` 2.4e-4 the reach came
/// out 3.6 per cent short (the pin's reading, bug:pin-saddle-room-from-cosines). Each reach is
/// given at the most its rounding leaves it, so a pair edge whose room that rounding does not
/// settle has none.
fn leaning_setbacks(big_r: f64, d_odd: Vec3, pair: [Vec3; 2]) -> Option<[f64; 2]> {
    let [cross_a, cross_b] = pair.map(|d| d_odd.cross(d));
    let [sin_a, sin_b] = [cross_a.length(), cross_b.length()];
    if !(sin_a > HALF_WEDGE && sin_b > HALF_WEDGE) {
        return None;
    }
    let (square_a, square_b) = (cross_a * (1.0 / sin_a), cross_b * (1.0 / sin_b));
    let sin_half = (square_a - square_b).length() / 2.0;
    let cos_half = (square_a + square_b).length() / 2.0;
    if !(sin_half > HALF_WEDGE && cos_half > HALF_WEDGE) {
        return None;
    }
    // the unit directions (four roundings each, one division more) and their cross (three) put
    // it within a few units of rounding of true, absolutely, so its length and direction within
    // that over the sine; the halves take the mean of the two directions'. Every guard above
    // passed, so `off` is under 1e-6
    let unit = gamma(16);
    let (off_a, off_b) = (unit / sin_a, unit / sin_b);
    let off_half = f64::midpoint(off_a, off_b) + unit;
    let off_rail = off_half / sin_half + off_half / cos_half + unit;
    let rail = big_r * cos_half / sin_half;
    Some([(sin_a, off_a), (sin_b, off_b)].map(|(sin, off)| rail / sin / (1.0 - (off + off_rail))))
}

/// The face two edges' face pairs share, and each one's other face; `None` where they share
/// none or both.
fn shared_face(f1: [FaceId; 2], f2: [FaceId; 2]) -> Option<(FaceId, FaceId, FaceId)> {
    let [a0, a1] = f1;
    let [b0, b1] = f2;
    if a0 == b0 && a1 != b1 {
        Some((a0, a1, b1))
    } else if a0 == b1 && a1 != b0 {
        Some((a0, a1, b0))
    } else if a1 == b0 && a0 != b1 {
        Some((a1, a0, b1))
    } else if a1 == b1 && a0 != b0 {
        Some((a1, a0, b0))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    //! The pin's unit tests of `mixed_saddle_plan` (#26824 and its follow-ups), on a block.
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_brep::{Brep, Document, EdgeShape};
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::Size;

    fn block(x: f64, y: f64, z: f64) -> Brep {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        made::block(&frame, [x, y, z].map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    fn asks(edges: &[EdgeId], radii: &[f64]) -> Vec<BlendAsk> {
        edges
            .iter()
            .zip(radii)
            .map(|(&e, &r)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            })
            .collect()
    }

    fn planned(body: &Brep, asks: &[BlendAsk]) -> Option<Saddle> {
        let plan = crate::plan::plan(
            body,
            asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        saddle(
            body,
            &plan,
            asks,
            &crate::BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The three edges at the block's corner at the origin.
    fn corner(body: &Brep) -> [EdgeId; 3] {
        let v = body
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 0.0)).length() < 1e-9)
            .unwrap();
        let edges: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
        [edges[0], edges[1], edges[2]]
    }

    /// The odd edge along z, the pair edges' sines with it `s`, their walls `alpha` apart square
    /// to it.
    fn leaning(s: [f64; 2], alpha: f64) -> [Vec3; 2] {
        let [sa, sb] = s;
        [
            Vec3::new(sa, 0.0, (1.0 - sa * sa).sqrt()),
            Vec3::new(
                sb * fmath::cos(alpha),
                sb * fmath::sin(alpha),
                (1.0 - sb * sb).sqrt(),
            ),
        ]
    }

    /// The reach along each pair edge is `R cot(alpha / 2) / s`, `s` its sine with the odd edge,
    /// whatever the angles: here a pair edge 1.01e-4 from the odd edge and one square to it,
    /// their walls 2.4e-4 apart. Both sines read from cosines gave 79,539.90 along the first,
    /// 3.6 per cent short of 82,508.25: an edge of 81,000 passed for long enough.
    #[test]
    fn a_thin_leaning_corner_s_reach_leaves_a_short_edge_no_room() {
        let (s, alpha, r) = (0.000_101, 0.000_24_f64, 0.001);
        let truth = r / fmath::tan(alpha / 2.0);
        let [along, square] = leaning_setbacks(r, Vec3::Z, leaning([s, 1.0], alpha)).unwrap();
        assert!((truth / s - 82_508.25).abs() < 0.01, "{}", truth / s);
        // never under the truth, and over it by the rounding alone
        for (got, want) in [(along, truth / s), (square, truth)] {
            assert!(got >= want && got < want * (1.0 + 1e-6), "{got} of {want}");
        }
        let tol = 1e-6;
        assert!(!roomy(along, 81_000.0, tol));
        assert!(roomy(along, 82_600.0, tol));
        // room by less than the reach's own rounding is none
        assert!(!roomy(along, truth / s + 11.0 * tol, tol));
    }

    /// An everyday lean (a pocket's walls drafted a degree, square to each other): the reach is
    /// the closed form's, and an edge with ample room has it.
    #[test]
    fn a_drafted_corner_s_reach_is_its_closed_form() {
        let (s, alpha, r) = (
            fmath::cos(1.0_f64.to_radians()),
            core::f64::consts::FRAC_PI_2,
            2.0,
        );
        let truth = r / fmath::tan(alpha / 2.0) / s;
        for got in leaning_setbacks(r, Vec3::Z, leaning([s, s], alpha)).unwrap() {
            assert!((got - truth).abs() < 1e-13 * truth, "{got} of {truth}");
            assert!(roomy(got, 20.0, 1e-6) && !roomy(got, truth, 1e-6));
        }
    }

    #[test]
    fn three_equal_radii_at_a_block_corner_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 2.0])), None);
    }

    #[test]
    fn three_distinct_radii_are_not_a_saddle() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 3.0, 4.0])), None);
    }

    #[test]
    fn an_equal_pair_with_a_distinct_third_puts_the_third_first() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        for radii in [[2.0, 2.0, 3.0], [2.0, 2.0, 1.0]] {
            let s = planned(&b, &asks(&e, &radii)).unwrap_or_else(|| panic!("{radii:?}"));
            assert_eq!(s.first, vec![e[2]], "{radii:?}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, 2.0);
        }
    }

    #[test]
    fn a_plate_rounded_all_round_that_takes_its_uprights_whole_is_not_a_saddle() {
        let b = block(40.0, 30.0, 6.0);
        let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 12);
        let radii: Vec<f64> = b
            .edges()
            .map(|e| {
                let [s, t] = e.ends();
                let (ps, pt) = (b.vertex(s).unwrap().point(), b.vertex(t).unwrap().point());
                if (ps.z - pt.z).abs() > 1.0 { 2.0 } else { 3.0 }
            })
            .collect();
        assert!(
            b.edges()
                .all(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        );
        assert_eq!(planned(&b, &asks(&edges, &radii)), None);
    }

    /// The pin's `equal_radius_convex_corner_overflowing_short_upright_plans_two_passes`
    /// (#34256, row PF5591): a `10 x 10 x 3` block's corner rounded `r` at all three edges keeps
    /// the ball below the thickness; at and past it the upright goes first. With both ends of
    /// the upright asked the second pass would take it from both corners: no saddle.
    #[test]
    fn an_equal_corner_past_a_short_upright_puts_the_upright_first() {
        let b = block(10.0, 10.0, 3.0);
        let at = |q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
        };
        let top = at(Point3::new(0.0, 0.0, 3.0));
        let e: Vec<EdgeId> = top.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(e.len(), 3);
        let upright = *e
            .iter()
            .find(|&&x| {
                let [s, t] = b.edge(x).unwrap().ends();
                (b.vertex(s).unwrap().point().z - b.vertex(t).unwrap().point().z).abs() > 1.0
            })
            .unwrap();
        assert_eq!(planned(&b, &asks(&e, &[2.9; 3])), None);
        for r in [3.0, 3.5, 5.0] {
            let s = planned(&b, &asks(&e, &[r; 3])).unwrap_or_else(|| panic!("r {r}"));
            assert_eq!(s.first, vec![upright], "r {r}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, r);
        }
        let mut both = e.clone();
        for x in at(Point3::new(0.0, 0.0, 0.0))
            .edges()
            .map(scx_brep::Edge::id)
        {
            if !both.contains(&x) {
                both.push(x);
            }
        }
        assert_eq!(planned(&b, &asks(&both, &vec![3.5; both.len()])), None);
    }

    #[test]
    fn fewer_than_three_asked_edges_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e[..2], &[1.0, 1.0])), None);
    }

    /// A V-notch block of the pin's test: a 45-degree notch of legs 30 cut into a block 10 high.
    fn notch_45() -> Brep {
        use scx_num::vector2d::Point2;
        use scx_testkit::bodies::made::{Region, Segment, Span};
        let doc = Document::default();
        let t = 22.5_f64.to_radians();
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        let (l, w) = (30.0, 12.0);
        let p1 = [-l * ct, l * st];
        let p2 = [-l * ct, -l * st];
        let q1 = [p1[0] + w * st, p1[1] + w * ct];
        let q2 = [p2[0] + w * st, p2[1] - w * ct];
        let pts = [p1, [0.0, 0.0], p2, q2, [25.0, q2[1]], [25.0, q1[1]], q1];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The pin's fold test: at 45 degrees with r = 2 the fold is at R = 1.2398; below it
    /// (R = 1) the mixed corner keeps one pass, past it (R = 1.5) it takes the two.
    #[test]
    fn a_mixed_corner_takes_the_passes_only_past_the_fold() {
        let b = notch_45();
        let t = 22.5_f64.to_radians();
        let near = |q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-6
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let e = [
            near(Point3::new(
                -15.0 * fmath::cos(t),
                15.0 * fmath::sin(t),
                10.0,
            )),
            near(Point3::new(
                -15.0 * fmath::cos(t),
                -15.0 * fmath::sin(t),
                10.0,
            )),
            near(Point3::new(0.0, 0.0, 5.0)),
        ];
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 1.0])), None);
        let s = planned(&b, &asks(&e, &[2.0, 2.0, 1.5])).unwrap();
        assert_eq!(s.first, vec![e[2]]);
    }

    /// A slab whose front is one face bent along a vertical knot line at x = 10: the outline
    /// (0, 0), (10, 0), (20, `d`), (20, 10), (0, 10) extruded 5 up, the two front planes
    /// replaced by the one degree-1 NURBS through both (a C0 knot at the bend) and merged
    /// across the vertical edge between them. The top's front edge is then two edges between
    /// the same two faces (the top and the bent front), parted at a bare vertex (10, 0, 5): a
    /// turn of atan(d / 10), or none at `d` 0. Returns the slab, the two front top edges
    /// (from x = 0, then on from x = 10), the vertex at (0, 0, 5) and the one at the bend.
    fn bent_front(d: f64) -> (Brep, [EdgeId; 2], VertexId, VertexId) {
        use scx_num::vector2d::Point2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Surface;
        use scx_testkit::bodies::made::{Region, Segment, Span};
        use std::sync::Arc;
        let doc = Document::default();
        let pts = [
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, d],
            [20.0, 10.0],
            [0.0, 10.0],
        ];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let near_edge = |b: &Brep, q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let near_vertex = |b: &Brep, q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
                .id()
        };
        let upright = near_edge(&body, Point3::new(10.0, 0.0, 2.5));
        let fronts: Vec<FaceId> = body.edge(upright).unwrap().fins().map(|f| f.face).collect();
        // the one surface through both fronts: u along the outline 0 to 2, v up 0 to 5
        let knots_u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let knots_v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        let mut points = Vec::new();
        for [x, y] in [[0.0, 0.0], [10.0, 0.0], [20.0, d]] {
            for z in [0.0, 5.0] {
                points.push([x, y, z]);
            }
        }
        let net =
            NurbsSurface::new(knots_u, knots_v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let bent = Surface::Nurbs(Arc::new(net));
        let above = [Approach::Above, Approach::Above];
        let out = bent.normal(Point2::new(0.5, 2.5), above).unwrap().as_vec();
        let mut draft = body.edit();
        for f in fronts {
            let rec = draft.face_mut(f).unwrap();
            let was = rec
                .surface
                .normal(Point2::new(0.0, 0.0), above)
                .unwrap()
                .as_vec();
            // the face's sides kept against the net's normal (both fronts face near -y)
            if was.dot(out) < 0.0 {
                rec.sides.swap(0, 1);
            }
            rec.surface = bent.clone();
        }
        draft
            .merge_faces_across(upright, &std::collections::BTreeSet::new(), &doc)
            .unwrap();
        let slab = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let e = [
            near_edge(&slab, Point3::new(5.0, 0.0, 5.0)),
            near_edge(&slab, Point3::new(15.0, d / 2.0, 5.0)),
        ];
        let (start, bend) = (
            near_vertex(&slab, Point3::new(0.0, 0.0, 5.0)),
            near_vertex(&slab, Point3::new(10.0, 0.0, 5.0)),
        );
        (slab, e, start, bend)
    }

    /// Row `PF6274` (t2 1221zzRX): a pair edge's run goes on only where a seam parts its
    /// smooth curve. On the bent front's top edge, the same two faces and one asked radius
    /// either side of the bare vertex: at a turn (`d` 3, 16.7 degrees) the run stops there and
    /// the step finds no continuation; with no turn (`d` 0) it runs on into the next edge.
    #[test]
    fn a_pair_run_stops_at_a_turn_between_the_same_two_faces() {
        for (d, goes_on) in [(3.0, false), (0.0, true)] {
            let (slab, [e1, e2], start, bend) = bent_front(d);
            let faces = |e: EdgeId| {
                let mut f: Vec<FaceId> = slab.edge(e).unwrap().fins().map(|f| f.face).collect();
                f.sort_unstable();
                f
            };
            assert_eq!(faces(e1), faces(e2), "d {d}");
            assert_eq!(slab.vertex(bend).unwrap().edges().count(), 2, "d {d}");
            assert_eq!(
                crate::chain::seam_continuation(&slab, e1, bend),
                Ok(goes_on.then_some(e2)),
                "d {d}"
            );
            let asked = [BlendAsk {
                edges: vec![e1, e2],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }];
            let plan = crate::plan::plan(
                &slab,
                &asked,
                slab.resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let run = pair_run(&slab, &plan, &asked, start, e1, 1.0)
                .unwrap()
                .unwrap();
            let (want, far) = if goes_on {
                (vec![e1, e2], Point3::new(20.0, 0.0, 5.0))
            } else {
                (vec![e1], Point3::new(10.0, 0.0, 5.0))
            };
            assert_eq!(run, want, "d {d}");
            let [on, other] = [faces(e1)[0], faces(e1)[1]];
            let sides = [on, other];
            let round = Beside::new(
                &slab,
                start,
                &run,
                sides,
                1.0,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            let (_, end, _) = round.rest(&slab, round.end()).unwrap();
            assert!((end - far).length() < 1e-9, "d {d}: {end:?}");
        }
    }

    /// The floor's reading is one answer for a surface and its NURBS image (row `PF6218`, t2
    /// 1221zzQA): a tilted plane (its image's curvatures read 1e-17) and a cylinder (one way
    /// flat) never bend both ways, in either form; a sphere of radius 10 does, in either form.
    /// Read at a point inside each image's box, a ball of radius 1 at tolerance 1e-6.
    #[test]
    fn a_floor_bends_both_ways_alike_in_either_form() {
        use scx_num::extent2d::Extent2d;
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_surface::{Cylinder, Plane, Sphere, Surface};
        use std::sync::Arc;
        let f = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let mm = Length::from_mm;
        let boxed = |u0, v0, u1, v1| Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
        let plane = Plane::new(f);
        let cyl = Cylinder::new(f, mm(2.0), Sense::Forward).unwrap();
        let ball = Sphere::new(f, mm(10.0), Sense::Forward).unwrap();
        let (pb, cb, sb) = (
            boxed(0.0, 0.0, 6.0, 6.0),
            boxed(0.2, 0.0, 1.2, 5.0),
            boxed(0.1, 0.2, 0.6, 0.9),
        );
        let kinds = [
            (
                Surface::Plane(plane),
                Surface::Nurbs(Arc::new(plane.to_nurbs(&pb).unwrap())),
                pb,
                false,
            ),
            (
                Surface::Cylinder(cyl),
                Surface::Nurbs(Arc::new(cyl.to_nurbs(&cb).unwrap())),
                cb,
                false,
            ),
            (
                Surface::Sphere(ball),
                Surface::Nurbs(Arc::new(ball.to_nurbs(&sb).unwrap())),
                sb,
                true,
            ),
        ];
        for (exact, image, over, both) in kinds {
            for at in [0.0, 0.3, 0.7] {
                // (0, 0), (0.3, 0.3), (0.7, 0.3) of the box
                let uv = over.evaluate(at, at.min(1.0 - at));
                let p = exact.point(uv);
                for s in [&exact, &image] {
                    let k = bends(s, p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap();
                    assert_eq!(bends_both_ways(k, 1.0, 1e-6), both, "{s:?} at {p:?}: {k:?}");
                }
            }
        }
    }

    /// Row `PF6099`: a block's upright edge at the origin, rounded `r`. The ball resting on a
    /// side along that side's foot edge clears the other side by `t - r` at `t` from the
    /// vertex, so the round leaves the foot edge at `r`, the setback of a square wedge, and the
    /// rounds at its two ends leave a piece of it where their radii sum to less than its length;
    /// the block's NURBS image reads the same.
    #[test]
    fn a_round_leaves_a_square_wedge_s_foot_edges_at_its_radius_in_either_form() {
        let flat = block(10.0, 12.0, 20.0);
        let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
        let at = |body: &Brep, v: VertexId| body.vertex(v).unwrap().point();
        for body in [&flat, &net] {
            let faces_at = |body: &Brep, v: VertexId| {
                let on: Vec<FaceId> = (body.vertex(v).unwrap().edges())
                    .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                    .collect();
                on.into_iter()
            };
            let edges = corner(body);
            let from = body
                .vertices()
                .find(|v| v.point().to_vec().length() < 1e-9)
                .unwrap()
                .id();
            let along = |e: EdgeId, axis: Vec3| {
                let ends = body.edge(e).unwrap().ends().map(|v| at(body, v));
                (ends[1] - ends[0]).cross(axis).length() < 1e-9
            };
            let foot = *edges.iter().find(|&&e| along(e, Vec3::X)).unwrap();
            let up = *edges.iter().find(|&&e| along(e, Vec3::Z)).unwrap();
            let faces = |e: EdgeId| body.edge(e).unwrap().fins().map(|f| f.face);
            let on = faces(foot).find(|f| faces(up).any(|g| g == *f)).unwrap();
            let other = faces(up).find(|f| *f != on).unwrap();
            let made = |v, sides, radius| {
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                Beside::new(body, v, &[foot], sides, radius, budget, stop)
                    .unwrap()
                    .unwrap()
            };
            let round = |radius| made(from, [on, other], radius);
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let r3 = round(3.0);
            assert!((r3.clear_at(body, 0.0, budget, stop).unwrap() + 3.0).abs() < 1e-9);
            assert!((r3.clear_at(body, r3.end(), budget, stop).unwrap() - 7.0).abs() < 1e-9);
            // the foot edge is 10 long: rounds of 3 and 6.9 leave a piece, 3 and 7.1 none
            let to = body
                .edge(foot)
                .unwrap()
                .ends()
                .into_iter()
                .find(|&w| w != from)
                .unwrap();
            let far = |radius: f64| {
                let square = faces_at(body, to).find(|f| *f != on && !faces(foot).any(|g| g == *f));
                made(to, [on, square.unwrap()], radius)
            };
            let mut fits = |near: &Beside, far: Option<&Beside>| {
                room(body, (near, 1e-4), far.map(|x| (x, 1e-4)), budget, stop).unwrap()
            };
            assert!(fits(&r3, Some(&far(6.9))));
            assert!(!fits(&r3, Some(&far(7.1))));
            assert!(fits(&far(6.9), Some(&r3)));
            assert!(!fits(&far(7.1), Some(&r3)));
            assert!(r3.faces(&far(1.0)));
            // one round alone, narrower than the edge or covering it whole
            assert!(fits(&round(9.9), None));
            assert!(!fits(&round(10.1), None));
        }
    }

    /// Row `PF6494`: a clearance with two crests, the higher one narrow (0.002 of the run wide at
    /// 0.8301) beside a broad one that never clears. The two first places a golden section reads,
    /// 0.38 and 0.62, stand on the broad crest's flanks and send it away from the narrow one.
    /// The search finds it, its first clear place to the length it looks at, and proves there is
    /// none without it.
    #[test]
    fn a_narrow_crest_beside_a_broad_one_is_found() {
        let broad = |s: f64| 0.5 - (s - 0.3).abs();
        let narrow = |s: f64| 2.0 - 1000.0 * (s - 0.8301).abs();
        let run = |peaks: &dyn Fn(f64) -> f64, slope: f64, until: f64| {
            let mut looks = 0;
            let found = first_clear(1, until, false, |[lo, hi]| {
                looks += 1;
                let (at, reach) = (peaks(lo + (hi - lo) / 2.0), slope * (hi - lo) / 2.0);
                Ok(if at > 1.0 {
                    Look::Clear {
                        fine: reach <= 1e-6,
                    }
                } else if at + reach <= 1.0 + 1e-6 {
                    Look::Never
                } else {
                    Look::Unsure
                })
            });
            (found.unwrap(), looks)
        };
        let both = |s: f64| broad(s).max(narrow(s));
        // clear past 1: from 0.8291 on
        let (found, looks) = run(&both, 1000.0, 1.0);
        assert!((found.unwrap() - 0.8291).abs() < 1e-8, "{found:?}");
        assert!(looks < 4000, "{looks} looks");
        // none before it, and none on the broad crest alone
        assert_eq!(run(&both, 1000.0, 0.829).0, None);
        assert_eq!(run(&broad, 1.0, 1.0), (None, 1));
    }

    /// Row `PF6494`: a side that winds back beside itself, two of its turns at `x` 0 and 2 seen
    /// from the same side. A ball's centre at `x` 0.9 has the first turn nearest and is outside
    /// it; moved 0.2 on, less than its distance, it has the second nearest and is inside that. So
    /// the nearest point does not say it stays outside; without the second turn it does.
    #[test]
    fn a_side_that_winds_back_beside_itself_does_not_say_a_ball_stays_outside() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let sheet = |line: &[[f64; 2]]| {
            let n = line.len();
            #[allow(clippy::cast_precision_loss)]
            let mut knots: Vec<f64> = (0..n).map(|k| k as f64).collect();
            knots.insert(0, 0.0);
            knots.push(knots[n]);
            let points = (line.iter())
                .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 10.0]])
                .collect();
            let net = Net::new(n, 2, points).unwrap();
            let along = KnotVector::new(1, knots).unwrap();
            let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(along, up, net, None).unwrap(),
            ))
        };
        let body = block(10.0, 12.0, 20.0);
        let [e, ..] = corner(&body);
        let edge = body.edge(e).unwrap();
        let [on, other] = {
            let f: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            [f[0], f[1]]
        };
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let from = edge.ends()[0];
        let mut round = Beside::new(&body, from, &[e], [on, other], 0.5, budget, stop)
            .unwrap()
            .unwrap();
        let turn = [
            [0.0, 0.0],
            [0.0, 10.0],
            [5.0, 10.0],
            [5.0, -3.0],
            [2.0, -3.0],
            [2.0, 8.0],
        ];
        let centre = Point3::new(0.9, 4.0, 5.0);
        for flip in [false, true] {
            for (line, stays) in [(&turn[..], false), (&turn[..2], true)] {
                let mut line = line.to_vec();
                if flip {
                    line.reverse();
                }
                let side = sheet(&line);
                let foot = side.invert(centre, None, None, budget, stop).unwrap();
                let uv = foot.into_foot().at;
                let natural = side.normal(uv, [Approach::Above; 2]).unwrap();
                let m = crate::chain::outward(&body, other, Vec3::from(natural)).unwrap();
                let to = side.point(uv) - centre;
                round.support = Some(side);
                let ball = Stand {
                    at: centre,
                    centre,
                    depth: to.dot(m),
                    away: to.length(),
                    ended: false,
                };
                assert!((ball.away - 0.9).abs() < 1e-9);
                // one of the two senses is the outside one
                let outside = ball.depth < 0.0;
                assert_eq!(
                    round.outside(&body, &ball, 0.2, budget).unwrap(),
                    outside && stays,
                    "flip {flip}, {} turns, depth {}",
                    line.len(),
                    ball.depth
                );
            }
        }
    }

    /// Row `PF6494`: a block 40 long and 7.2 wide between two ends that are arcs of radius 6
    /// about (4.8, 3.6) and (35.2, 3.6), through its corners. The ball of radius 2 on the flat
    /// side `y = 0` has its centre `x` along at `(x, 2)`, clear of the near end's cylinder where
    /// it is within 4 of its axis, `x` in 4.8 -+ sqrt(16 - 2.56), and of the far end's where 40 -
    /// `x` is: no place is clear of both. Each round leaves the side at 1.13394 from its corner,
    /// so the side has room; the least clearance of the two, read at one place, says it has none.
    #[test]
    fn rounds_that_are_never_clear_at_one_place_still_leave_a_piece() {
        let frame =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let doc = Document::default();
        let mm = Length::from_mm;
        let settings = scx_brep::op::Settings::new();
        let mut scratch = scx_brep::op::Scratch::new();
        let stop = Stop::new();
        let cx = &mut scx_brep::op::Cx::new(
            &doc,
            &settings,
            &mut scratch,
            &stop,
            &scx_brep::op::NoTrace,
        );
        let slab = |x: f64, long: f64| {
            made::block(&frame(x, 0.0, 0.0), [mm(long), mm(7.2), mm(10.0)], &doc)
                .unwrap()
                .body
        };
        let mut bar = slab(4.8, 30.4);
        for x in [4.8, 35.2] {
            let round = made::cylinder(&frame(x, 3.6, -5.0), mm(6.0), mm(20.0), &doc)
                .unwrap()
                .body;
            let op = scx_boolean::BooleanOp::Intersect;
            let end = scx_boolean::boolean(&slab(x - 10.0, 20.0), &round, op, cx)
                .unwrap()
                .body;
            let op = scx_boolean::BooleanOp::Union;
            bar = scx_boolean::boolean(&bar, &end, op, cx).unwrap().body;
        }
        let net = scx_bodyq::nurbs_twin(&bar, &[]).unwrap().body;
        for (body, whole) in [(&bar, true), (&net, false)] {
            let corner = |x: f64| {
                (body.vertices())
                    .find(|v| (v.point() - Point3::new(x, 0.0, 0.0)).length() < 1e-9)
                    .unwrap()
                    .id()
            };
            let ends = [corner(0.0), corner(40.0)];
            let sides = |e: &scx_brep::Edge| e.fins().map(|f| f.face).collect::<Vec<_>>();
            let foot = (body.edges())
                .find(|e| ends.iter().all(|v| e.ends().contains(v)))
                .unwrap();
            // the flat side: the foot edge's face an upright edge at the corner holds too
            let upright = |v: VertexId| {
                (body.edges())
                    .find(|e| {
                        let [a, b] = e.ends().map(|w| body.vertex(w).unwrap().point());
                        e.ends().contains(&v) && (a - b).cross(Vec3::Z).length() < 1e-9
                    })
                    .unwrap()
            };
            let beside = |v: VertexId, radius: f64| {
                let up = sides(&upright(v));
                let on = *up.iter().find(|f| sides(&foot).contains(f)).unwrap();
                let other = *up.iter().find(|&&f| f != on).unwrap();
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                Beside::new(body, v, &[foot.id()], [on, other], radius, budget, stop)
                    .unwrap()
                    .unwrap()
            };
            let (near, far) = (beside(ends[0], 2.0), beside(ends[1], 2.0));
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            // the whole cylinders come back; the net of an end stops at its corners, and past it
            // the ball is clear
            for k in (0..=40).filter(|_| whole) {
                let s = f64::from(k) / 40.0;
                let a = near.clear_at(body, s, budget, stop).unwrap();
                let b = far.clear_at(body, 1.0 - s, budget, stop).unwrap();
                assert!(a.min(b) < 0.0, "at {s}: {a}, {b}");
            }
            // read from either end
            for (a, b) in [(&near, &far), (&far, &near)] {
                assert!(room(body, (a, 1e-5), Some((b, 1e-5)), budget, stop).unwrap());
            }
            // the first place it is clear, not the nearest found: sqrt(16 - 2.56) before 4.8
            let left = near
                .leaves(body, near.end(), 1e-5, false, budget, stop)
                .unwrap()
                .unwrap();
            let truth = 4.8 - 13.44_f64.sqrt();
            assert!(
                (40.0 * left - truth).abs() < 1e-4,
                "{} vs {truth}",
                40.0 * left
            );
            // a ball wider than the ends' cylinders is never clear of them, inside or past them
            let wide = beside(ends[0], 3.0);
            assert!(
                wide.leaves(body, wide.end(), 1e-5, true, budget, stop)
                    .unwrap()
                    .is_some()
            );
            // no ball that wide rolls inside them: the whole cylinder proves it, and a net, whose
            // continuation ends somewhere, never says there is room
            let wider = beside(ends[0], 6.5);
            let said = room(body, (&wider, 1e-5), None, budget, stop);
            if whole {
                assert!(!said.unwrap());
            } else {
                assert!(
                    matches!(said, Ok(false) | Err(InsertError::SideClearance { .. })),
                    "{said:?}"
                );
                // the short net's own edge, read by its tangent plane, stands the ball 7 clear at
                // the far end; that foot is an end of the net, and says nothing
                let mut short = wider.clone();
                short.support = None;
                let ball = short.stand(body, 1.0, budget, stop).unwrap();
                assert!(ball.ended && ball.depth > 6.5, "{}", ball.depth);
            }
            // while the ball leaves the end, the net run on past its corners reads the cylinder
            let bow = |x: f64| fmath::hypot(x - 4.8, 1.6);
            for x in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0] {
                let clear = near.clear_at(body, x / 40.0, budget, stop).unwrap();
                assert!((clear - (4.0 - bow(x))).abs() < 1e-9, "at {x}: {clear}");
            }
        }
    }
}
