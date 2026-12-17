// Written for solidcorex. Apache-2.0.
//! A convex blend whose contact line on a flat face runs off that face across a concave edge
//! into a wall standing on it, built as the part is drawn: the blend on the part without the
//! walls' solid, the part's material within each wall carried on through the face given back
//! (row `PF5313`, the pin's `blend::round_into_wall` and solidcore-ops
//! `round_into_wall::blend_into_walls`, tangency-labs/solidcore#3466, T-6921).
//!
//! A disc's bottom rim rounded where a boss stands on the bottom face near the rim: the bottom
//! face between the rim and the boss's foot is narrower than the round, so the round's contact
//! line on it would lie inside the boss's foot. The blend refuses the round there (its rail
//! runs into the material, [`InsertError::IntoMaterial`], answered as too large), and where
//! the boss's foot touches the rim, so the face narrows to a point, as a face that no blend
//! fits ([`InsertError::FaceClosesToPoint`]). The round users draw is the round of the disc,
//! kept at its radius, cut off by the boss's wall carried on up into the disc: the boss stays
//! whole, and the round dies out where the wall meets the rim.
//!
//! [`plan`] finds where that applies and measures it. For each flat face beside a picked edge,
//! the concave edges of that face that are not picked and whose other face (the wall) is ruled
//! square to the face (a plane square to it or a cylinder about an axis square to it, read
//! exactly, or a NURBS surface of extrusion along its normal) and which close up into loops are the feet of walls the blend can run into; a loop
//! within the blend's reach of a picked edge is planned as a [`WallColumn`]: the loop's pieces
//! in the face's plane, and how far the column reaches either side of the face.
//! [`blend_into_walls`] then:
//!
//! 1. cuts from the part the box below each loop: the loop's box grown by the size, from the
//!    face along its outward normal past the part (the walls' solid, and anything else of the
//!    part on that side within it, given back whole at the end; no side of the box lies on a
//!    wall, so the cut meets no wall along a face);
//! 2. blends the picked edges, found again through their middles, on that part, as asked;
//! 3. joins back on what the part had within each box below, and within each loop's column
//!    from the face to [`ABOVE`] sizes into the face's material.
//!
//! The material within a column is then the part's, untouched; outside every column it is the
//! blend on the part without the walls. So the blend keeps its size and stops on each wall
//! carried on through the face.
//!
//! Tried after the blend's refusal, where the pin tries it (after the pinched wall's turns,
//! before the run-out): the pin's own retry, each face it makes owing [`Owed::PinRetry`]
//! (RD row of `PF5313`). Every step that gives nothing (no plan, a prism, a Boolean, the edges
//! not found again, the blend on the part without the walls refused) leaves the blend's own
//! refusal standing; only a stop or the budget ends the route with its own cause.
//!
//! pin-shape: the pin sweeps the loop's 3D pieces moved [`ABOVE`] sizes into the material
//! along the face's normal, and marks the made faces with an attribute carried through the
//! joins; here the loop is a planar region in a frame on the face extruded over a span, and the
//! made faces are followed through the composed [`Changes`].
//!
//! The pin's third wall kind, a surface of extrusion along the face's normal: scx holds no
//! `SurfOfExtrusion` kind, so it is a NURBS wall whose net is one (`net_is_extrusion`), its foot
//! cut into the segments of its spans.

use scx_bodyq::closest_to_point;
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Segment, nurbs_segments};
use scx_surface::Surface;

use crate::carry_on::{asked, concave_edge, own, stopped, stops};
use crate::fill_past_rim::{Ruling, SQUARE, frame_square_to, seen};
use crate::insert::{Blended, InsertError, MadeFace};
use crate::past_opening::{edge_middle, edges_through, faces_of, op, prism, then};
use crate::{BlendAsk, BlendOptions};

/// How far past a picked edge, in blend sizes, a wall's foot can be for the blend to run into
/// it (the pin's `REACH`): the contact line on the face lies the size times the cotangent of
/// half the edge's angle from the edge, at most twice the size for an edge of 53 degrees or
/// more; three sizes take sharper edges too. A loop past it is not planned.
pub const REACH: f64 = 3.0;

/// How far the column reaches into the face's material, in blend sizes (the pin's `ABOVE`):
/// past the contact line on the picked edge's other face for an edge of 37 degrees or more
/// (`cot(18.5 deg) = 3`).
pub const ABOVE: f64 = 3.0;

/// Samples along each piece of a loop for the distance to a picked edge (the pin's
/// `SAMPLES`; a filter only: a loop planned that the blend does not reach gives back
/// nothing).
const SAMPLES: u32 = 16;

/// How a wall stands on the face: its foot a line, an arc of the cylinder whose axis runs
/// through `origin`, or a curve of a surface of extrusion.
#[derive(Debug, Clone, Copy)]
enum Wall {
    Plane,
    Cylinder { origin: Point3 },
    Extrusion,
}

/// A wall loop the blend runs into, as the columns [`blend_into_walls`] builds from it (the
/// pin's `WallColumn`).
#[derive(Debug, Clone)]
pub(crate) struct WallColumn {
    /// The frame on the face's plane, its z axis the face's outward normal (from the face
    /// towards the walls).
    frame: Frame,
    /// The loop's pieces in the frame, each one's end the next one's start.
    pieces: Vec<Segment>,
    /// How far along the outward normal from the face the box below reaches: past the body.
    below: f64,
    /// How far against the outward normal (into the face's material) the column reaches.
    above: f64,
    /// The box below's outline in the frame, the loop's box grown by the blend's size.
    box_corners: [Point2; 4],
    /// How near an edge of the part without the walls is to a picked edge's middle to be that
    /// edge found again: the larger of the body's tolerance and a millionth of the size.
    tolerance: f64,
}

/// How face `w` stands on a face of outward normal `up`, where it is ruled along `up`: a plane
/// holding `up` or a cylinder about an axis along `up`, read exactly (the pin's `wall_of` on
/// `exact_ruling`). `None` otherwise.
fn wall_of(body: &Brep, w: FaceId, up: Vec3) -> Option<Wall> {
    let surface = body.face(w)?.surface();
    match Ruling::of(surface) {
        Some(r @ Ruling::Plane { .. }) => r.holds(up).then_some(Wall::Plane),
        Some(r @ Ruling::Axis { origin, .. }) => r.holds(up).then_some(Wall::Cylinder { origin }),
        None => match surface {
            Surface::Nurbs(n) if net_is_extrusion(n, up) => Some(Wall::Extrusion),
            _ => None,
        },
    }
}

/// Whether the NURBS surface `s` is an extrusion along the unit `up`, read from its net (the
/// pin's `net_is_extrusion`): in one direction it is of degree 1 with two rows of points, each
/// point of the second row the matching point of the first moved by one vector along `up` (to
/// the rounding of the points, relative to the net's size), with the same weight. Every
/// ruling of the surface is then that vector's line, exactly as the net holds it.
fn net_is_extrusion(s: &NurbsSurface<3>, up: Vec3) -> bool {
    let net = s.points();
    let weight = |i: usize, j: usize| {
        s.weights()
            .and_then(|w| w.get(i, j).copied())
            .unwrap_or(1.0)
    };
    let size = net
        .rows()
        .flatten()
        .map(|p| Vec3::new(p[0], p[1], p[2]).length())
        .fold(0.0_f64, f64::max)
        .max(1.0);
    // the pin's tolerance: 16 roundings of the net's size
    let tol = 1e-12 * size * 16.0;
    // the pairs of points across the degree-1 direction
    let pairs: Vec<((usize, usize), (usize, usize))> =
        if s.degree(ParamAxis::U) == 1 && net.nrows() == 2 {
            (0..net.ncols()).map(|j| ((0, j), (1, j))).collect()
        } else if s.degree(ParamAxis::V) == 1 && net.ncols() == 2 {
            (0..net.nrows()).map(|i| ((i, 0), (i, 1))).collect()
        } else {
            return false;
        };
    let mut shift: Option<Vec3> = None;
    for ((i0, j0), (i1, j1)) in pairs {
        let (Some(a), Some(b)) = (net.get(i0, j0), net.get(i1, j1)) else {
            return false;
        };
        let (wa, wb) = (weight(i0, j0), weight(i1, j1));
        if (wa - wb).abs() > tol.max(1e-14 * wa.abs()) {
            return false;
        }
        let d = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        match shift {
            None => shift = Some(d),
            Some(first) if (d - first).length() > tol => return false,
            Some(_) => {}
        }
    }
    let Some(d) = shift else {
        return false;
    };
    let len = d.length();
    len > tol && (d * (1.0 / len)).cross(up).length() <= SQUARE.max(tol / len)
}

/// The point of edge `e` at the fraction `s` of its interval.
fn edge_point(body: &Brep, e: EdgeId, s: f64) -> Option<Point3> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    Some(curve.point(interval.evaluate(s)))
}

/// The edge's start and end vertices.
fn ends(body: &Brep, e: EdgeId) -> Option<[VertexId; 2]> {
    body.edge(e).map(scx_brep::Edge::ends)
}

/// The piece of the loop along edge `e` (run from its end to its start where `reversed`) on a
/// wall of kind `wall`, seen in `frame` (the pin's `piece`): a line, or the arc about the
/// cylinder's axis through the edge's middle (the whole circle for a closed edge).
fn piece(
    body: &Brep,
    e: EdgeId,
    reversed: bool,
    wall: Wall,
    frame: &Frame,
) -> Option<Vec<Segment>> {
    let (s, t) = if reversed { (1.0, 0.0) } else { (0.0, 1.0) };
    let a = seen(frame, edge_point(body, e, s)?);
    let z = seen(frame, edge_point(body, e, t)?);
    match wall {
        Wall::Plane => Some(vec![Segment::line(a, z)]),
        Wall::Extrusion => nurbs_of(body, e, reversed, frame),
        Wall::Cylinder { origin } => {
            // the axis is along the frame's z (the wall holds it): its points seen are one,
            // the centre
            let centre = seen(frame, origin);
            let [v0, v1] = ends(body, e)?;
            if v0 == v1 {
                // a loop of its own: the region takes its sense as it is
                let radius = a.distance(centre);
                return Segment::circle_seamed_at(centre, radius, a, Sense::Forward)
                    .map(|c| vec![c]);
            }
            let mid = seen(frame, edge_point(body, e, 0.5)?);
            // counter-clockwise where the middle lies on the way from a to z that way
            let angle = |p: Point2| (p - centre).angle();
            let ccw = |from: f64, to: f64| (to - from).rem_euclid(core::f64::consts::TAU);
            let (a0, am, a1) = (angle(a), angle(mid), angle(z));
            let sense = if ccw(a0, am) <= ccw(a0, a1) {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Some(vec![Segment::arc(centre, a, z, sense)])
        }
    }
}

/// The NURBS curve of edge `e` over its interval, seen in `frame` (the foot of a surface of
/// extrusion lies in the face's plane, so its control points seen with their weights are the
/// curve seen), run backwards where `reversed`, as the segments of its spans
/// ([`scx_planar::nurbs_segments`]; the pin's `nurbs_of`). `None` for an edge that is not a
/// NURBS curve, or a curve no segments hold.
fn nurbs_of(body: &Brep, e: EdgeId, reversed: bool, frame: &Frame) -> Option<Vec<Segment>> {
    let EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        interval,
    } = body.edge(e)?.shape()
    else {
        return None;
    };
    let domain = c.domain();
    let whole = interval.min() <= domain.min() && interval.max() >= domain.max();
    let trimmed = if whole {
        (**c).clone()
    } else {
        c.trimmed(*interval).ok()?
    };
    let points: Vec<[f64; 2]> = trimmed
        .points()
        .iter()
        .map(|p| {
            let q = seen(frame, Point3::new(p[0], p[1], p[2]));
            [q.x, q.y]
        })
        .collect();
    let degree = trimmed.knots().len().checked_sub(points.len() + 1)?;
    let knots = KnotVector::new(degree, trimmed.knots().to_vec()).ok()?;
    let flat = NurbsCurve::<2>::new(knots, points, trimmed.weights().map(<[f64]>::to_vec)).ok()?;
    let flat = if reversed { flat.reversed() } else { flat };
    nurbs_segments(&flat).ok()
}

/// Whether the loop `chain` of wall feet, seen in `frame`, has a point of one of the edges
/// `picked` inside it: the winding number about the point of the loop drawn through its edges'
/// points at [`SAMPLES`] steps each, at the picked edges' points at as many. The chords of a
/// boss's round foot lie within it, so a rim touching it from outside counts as outside.
fn surrounds(body: &Brep, chain: &[(EdgeId, bool)], picked: &[EdgeId], frame: &Frame) -> bool {
    let mut ring: Vec<Point2> = Vec::new();
    for &(g, reversed) in chain {
        for i in 0..SAMPLES {
            let t = f64::from(i) / f64::from(SAMPLES);
            let Some(p) = edge_point(body, g, if reversed { 1.0 - t } else { t }) else {
                return false;
            };
            ring.push(seen(frame, p));
        }
    }
    if ring.len() < 3 {
        return false;
    }
    let inside = |q: Point2| {
        let mut winding = 0_i32;
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let side = (b - a).cross(q - a);
            if a.y <= q.y && b.y > q.y && side > 0.0 {
                winding += 1;
            } else if a.y > q.y && b.y <= q.y && side < 0.0 {
                winding -= 1;
            }
        }
        winding != 0
    };
    picked.iter().any(|&e| {
        (0..=SAMPLES).any(|i| {
            edge_point(body, e, f64::from(i) / f64::from(SAMPLES))
                .is_some_and(|p| inside(seen(frame, p)))
        })
    })
}

/// A loop of wall feet: each edge, with whether the loop runs it from its end to its start.
type Loop = Vec<(EdgeId, bool)>;

/// The loops the edges `feet` close into (the pin's `loops`): `None` where they do not close
/// into loops one way only (a vertex where three or more of them meet, or a chain left open).
fn loops(body: &Brep, feet: &[EdgeId]) -> Option<Vec<Loop>> {
    let mut used = vec![false; feet.len()];
    let mut out = Vec::new();
    for start in 0..feet.len() {
        if *used.get(start)? {
            continue;
        }
        let e0 = *feet.get(start)?;
        let [v0, mut at] = ends(body, e0)?;
        *used.get_mut(start)? = true;
        let mut chain = vec![(e0, false)];
        // each step takes one edge: at most one per edge
        let mut steps = 0;
        while at != v0 {
            steps += 1;
            if steps > feet.len() {
                return None;
            }
            let mut next = None;
            for (i, &e) in feet.iter().enumerate() {
                if *used.get(i)? {
                    continue;
                }
                let [s, t] = ends(body, e)?;
                let step = if s == at {
                    Some((e, false, t))
                } else if t == at {
                    Some((e, true, s))
                } else {
                    None
                };
                if let Some(step) = step {
                    if next.is_some() {
                        return None;
                    }
                    next = Some((i, step));
                }
            }
            let (i, (e, reversed, onto)) = next?;
            *used.get_mut(i)? = true;
            chain.push((e, reversed));
            at = onto;
        }
        out.push(chain);
    }
    Some(out)
}

/// The rectangle around `pieces` in their plane (an arc within its circle's box), grown by
/// `grow`, corner to corner (the pin's `box_around`).
fn box_around(pieces: &[Segment], grow: f64) -> Option<[Point2; 4]> {
    let (mut lx, mut ly, mut hx, mut hy) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    let mut take = |p: Point2, r: f64| {
        lx = lx.min(p.x - r);
        hx = hx.max(p.x + r);
        ly = ly.min(p.y - r);
        hy = hy.max(p.y + r);
    };
    for piece in pieces {
        match *piece {
            Segment::Line { start, end } => {
                take(start, 0.0);
                take(end, 0.0);
            }
            Segment::Arc { centre, start, .. } => take(centre, start.distance(centre)),
            Segment::Circle { centre, radius, .. } => take(centre, radius),
            // within its control points' box
            Segment::Cubic { start, c1, c2, end } => {
                for p in [start, c1, c2, end] {
                    take(p, 0.0);
                }
            }
            Segment::Conic {
                start, apex, end, ..
            } => {
                for p in [start, apex, end] {
                    take(p, 0.0);
                }
            }
            Segment::Bezier(ref b) => {
                for &p in b.controls() {
                    take(p, 0.0);
                }
            }
            // within its larger axis's circle
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => take(centre, major.length() * ratio.max(1.0)),
            _ => return None,
        }
    }
    if ![lx, ly, hx, hy].iter().all(|t| t.is_finite()) {
        return None;
    }
    Some([
        Point2::new(lx - grow, ly - grow),
        Point2::new(hx + grow, ly - grow),
        Point2::new(hx + grow, hy + grow),
        Point2::new(lx - grow, hy + grow),
    ])
}

/// The least distance from `p` to the edges `picked`; `None` where none is read.
fn nearest(
    body: &Brep,
    picked: &[EdgeId],
    p: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let mut budget = cx.budget();
    let found = closest_to_point(body, &[], picked, p, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    match found {
        Ok(n) => Ok(n.map(|n| n.distance.mm())),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// Each wall loop a convex blend of `size` on the edges `picked` runs into, as the columns
/// [`blend_into_walls`] builds from it (the pin's `plan`, module docs). Empty where there is
/// none.
///
/// # Errors
///
/// A spent budget or a stop.
fn plan(
    body: &Brep,
    picked: &[EdgeId],
    size: f64,
    cx: &mut Cx<'_>,
) -> Result<Vec<WallColumn>, InsertError> {
    let mut columns = Vec::new();
    let mut seen_faces: Vec<FaceId> = Vec::new();
    // the body's box, read once the first wall loop is found (the pin's 28c70464da)
    let mut corners: Option<[Point3; 8]> = None;
    let tolerance = cx.doc.resolution().approx().mm().max(1e-6 * size.max(1.0));
    for &e in picked {
        for f in faces_of(body, e) {
            if seen_faces.contains(&f) {
                continue;
            }
            seen_faces.push(f);
            let Ok(plane) = scx_bodyq::outward_plane(body, f) else {
                continue;
            };
            let (origin, up) = (plane.point, plane.outward);
            let Some(frame) = frame_square_to(origin, up) else {
                continue;
            };
            // the concave edges of the face not picked whose walls are ruled along its normal
            let mut feet = Vec::new();
            let mut walls = Vec::new();
            let edges: Vec<EdgeId> = match body.face(f) {
                Some(face) => face
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .map(|u| u.edge().id())
                    .collect(),
                None => continue,
            };
            for g in edges {
                if picked.contains(&g) || feet.contains(&g) {
                    continue;
                }
                let mut budget = cx.budget();
                let concave = concave_edge(body, g, size, &mut budget, cx);
                cx.scratch.note_charged(budget.used());
                if concave? != Some(true) {
                    continue;
                }
                let others: Vec<FaceId> =
                    faces_of(body, g).into_iter().filter(|w| *w != f).collect();
                let [w] = others.as_slice() else {
                    continue;
                };
                if let Some(wall) = wall_of(body, *w, up) {
                    feet.push(g);
                    walls.push(wall);
                }
            }
            if feet.is_empty() {
                continue;
            }
            let Some(found) = loops(body, &feet) else {
                continue;
            };
            let corners = match corners {
                Some(c) => c,
                None => match body.bounding_box() {
                    Some(b) => *corners.insert(b.corners()),
                    None => return Ok(Vec::new()),
                },
            };
            let below = corners
                .iter()
                .map(|c| (*c - origin).dot(up))
                .fold(0.0_f64, f64::max)
                + size;
            let on_face: Vec<EdgeId> = picked
                .iter()
                .copied()
                .filter(|&q| faces_of(body, q).contains(&f))
                .collect();
            for chain in found {
                // within the blend's reach of a picked edge of this face
                let mut near = f64::INFINITY;
                for &(g, _) in &chain {
                    for i in 0..=SAMPLES {
                        let Some(p) = edge_point(body, g, f64::from(i) / f64::from(SAMPLES)) else {
                            continue;
                        };
                        if let Some(d) = nearest(body, &on_face, p, cx)? {
                            near = near.min(d);
                        }
                    }
                }
                if near > REACH * size {
                    continue;
                }
                // the wall's material within its loop, the picked edges outside it: a loop
                // round a picked edge (a pocket's sides about a bore in its floor) holds the
                // face's material, not a wall's, and its column would take the edge away (the
                // pin's ops find no edge there; scx's might find another's, so it is read here)
                if surrounds(body, &chain, &on_face, &frame) {
                    continue;
                }
                let mut pieces = Vec::with_capacity(chain.len());
                for &(g, reversed) in &chain {
                    let Some(at) = feet.iter().position(|x| *x == g) else {
                        break;
                    };
                    let Some(&wall) = walls.get(at) else {
                        break;
                    };
                    let Some(p) = piece(body, g, reversed, wall, &frame) else {
                        break;
                    };
                    pieces.push(p);
                }
                if pieces.len() != chain.len() {
                    continue;
                }
                let pieces: Vec<Segment> = pieces.into_iter().flatten().collect();
                let Some(box_corners) = box_around(&pieces, size) else {
                    continue;
                };
                columns.push(WallColumn {
                    frame,
                    pieces,
                    below,
                    above: ABOVE * size,
                    box_corners,
                    tolerance,
                });
            }
        }
    }
    Ok(columns)
}

/// The convex blend `asks` (one size, an equal chamfer or a constant round, no setbacks or
/// turn rules) refused as running into a wall standing on a face beside it, built as the
/// module says (the pin's `blend_into_walls`). `None`, the refusal standing, where no wall is
/// planned, a step gives nothing, the edges are not found again without the walls, or the
/// blend there is refused.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn blend_into_walls(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    if !opts.edge_turns.is_empty() {
        return Ok(None);
    }
    let Some((_, each)) = asked(asks, opts) else {
        return Ok(None);
    };
    let Some(&(_, size)) = each.first() else {
        return Ok(None);
    };
    if each.iter().any(|&(_, s)| s != size) || !(size.is_finite() && size > 0.0) {
        return Ok(None);
    }
    let picked: Vec<EdgeId> = each.iter().map(|&(e, _)| e).collect();
    // convex edges only: a blend that adds material is the overflow's, not this
    for &e in &picked {
        let mut budget = cx.budget();
        let concave = concave_edge(body, e, size, &mut budget, cx);
        cx.scratch.note_charged(budget.used());
        if concave? != Some(false) {
            return Ok(None);
        }
    }
    let columns = plan(body, &picked, size, cx)?;
    if columns.is_empty() {
        return Ok(None);
    }
    let mut mids = Vec::with_capacity(picked.len());
    for &e in &picked {
        let Some(m) = edge_middle(body, e) else {
            return Ok(None);
        };
        mids.push(m);
    }
    // the part without the walls' solids: each column's box below the face cut away; and
    // what the part has within each box below and each column above the face, given back
    let mut without = body.clone();
    let mut cuts: Option<Changes> = None;
    let mut back = Vec::with_capacity(2 * columns.len());
    for column in &columns {
        let [c0, c1, c2, c3] = column.box_corners;
        let rect = vec![
            Segment::line(c0, c1),
            Segment::line(c1, c2),
            Segment::line(c2, c3),
            Segment::line(c3, c0),
        ];
        let Some(boxed) = prism(&column.frame, rect, Vec::new(), [0.0, column.below], cx)? else {
            return Ok(None);
        };
        if let Some(under) = op(body, &boxed, BooleanOp::Intersect, cx)? {
            back.push(under.body);
        }
        let Some(cut) = op(&without, &boxed, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        cuts = Some(then(cuts, cut.changes, &cut.body));
        without = cut.body;
        let Some(above) = prism(
            &column.frame,
            column.pieces.clone(),
            Vec::new(),
            [-column.above, 0.0],
            cx,
        )?
        else {
            return Ok(None);
        };
        if let Some(over) = op(body, &above, BooleanOp::Intersect, cx)? {
            back.push(over.body);
        }
    }
    let before = cuts.unwrap_or_default();
    // the picked edges again, through their middles
    let tolerance = columns.iter().map(|c| c.tolerance).fold(0.0_f64, f64::max);
    let mut at: Vec<EdgeId> = Vec::new();
    for &m in &mids {
        let Some(through) = edges_through(&without, m, tolerance, cx)? else {
            return Ok(None);
        };
        if through.is_empty() {
            return Ok(None);
        }
        for e in through {
            if !at.contains(&e) {
                at.push(e);
            }
        }
    }
    let Some(first) = asks.first() else {
        return Ok(None);
    };
    let ask = BlendAsk {
        edges: at,
        ..first.clone()
    };
    let blended = match crate::insert::blend_seams(&without, &[ask], opts, cx) {
        Ok(done) => done,
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
        Err(_) => return Ok(None),
    };
    let Blended { done, made, .. } = blended;
    let mut changes = before.clone().then(done.changes, &done.body, |o| o);
    let mut work = done.report.work;
    // the part's material within each column given back
    let mut out = done.body;
    let mut joins: Option<Changes> = None;
    for kept in &back {
        let Some(joined) = op(&out, kept, BooleanOp::Union, cx)? else {
            return Ok(None);
        };
        joins = Some(then(joins, joined.changes, &joined.body));
        work += joined.report.work;
        out = joined.body;
    }
    let joins = joins.unwrap_or_default();
    // the made faces as they are after the joins, each named by the asked edge it runs on
    let ask_of = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e)).unwrap_or(0);
    let mut faces = Vec::new();
    for m in made {
        let original = picked
            .iter()
            .copied()
            .find(|&p| before.edges.kept(p).contains(&m.edge))
            .or_else(|| picked.first().copied());
        let Some(original) = original else {
            continue;
        };
        for f in joins.faces.kept(m.face) {
            if out.face(f).is_some() {
                faces.push(MadeFace {
                    face: f,
                    edge: original,
                    chain: m.chain,
                    ask: ask_of(original),
                    blend: m.blend.clone(),
                });
            }
        }
    }
    if faces.is_empty() {
        return Ok(None);
    }
    changes = changes.then(joins, &out, |o| o);
    let changes = own(changes, &faces);
    // the pin's round into a wall, tried after the blend's refusal (PF5313)
    for m in &faces {
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(m.face)));
    }
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, Vec::new(), Vec::new(), work);
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        faces,
        Vec::new(),
    )))
}
