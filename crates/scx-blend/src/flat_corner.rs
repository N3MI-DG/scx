// Written for solidcorex. Apache-2.0.
//! Two picked edges of a narrow flat that are one corner (row `PF3962`, ruled by the owner
//! 12-14).
//!
//! **The case.** A vertical edge of a block broken by a narrow flat at 45 degrees (a hair-thin
//! chamfer nobody sees), and both edges of the flat rounded at `r` in one ask: the user means
//! "round this corner at `r`", one round tangent to the two side faces across the corner,
//! which takes the flat with it. Two rounds cut one by one do not build that: each is wider
//! than the flat ([`crate::Overflow::Off`]) and the crease trim refuses them as changing the same
//! faces ([`crate::RollWhy::Interacts`]); the pin fails to sew them (pin 1dd23931a8, probe in
//! research 88 `PF3962`). Rule B's `A ∩ B` (two crossing bands tied) is no answer either: it
//! holds only where the two bands' other faces are parallel (the owner's 12-14 Q1 (a)).
//!
//! **Read** ([`find`]), from closed forms before anything is built: a plane face `F` with one
//! loop of four line edges, two opposite of which, `e1` and `e2`, are asked as circular rounds
//! (radii `r1`, `r2`, one ask or two) or as equal chord chamfers (setback `d`), `F` meeting a
//! plane `A` at `e1` and a plane `B` at `e2`, both edges convex and parallel; the two picks'
//! bands on `F` overlap, so they cannot be cut side by side: `w < r1 tan(α1/2) + r2
//! tan(α2/2)` (`α` the turn between `F`'s and the side's outward normals), or `w < 2d`. Where
//! the bands fit, the picks are two blends, answered as before. `A` and `B` meet at an angle
//! (parallel planes hold no corner: rule B's case), along a line parallel to the edges, the
//! virtual corner `K`.
//!
//! - **Rounds** (rows `PF3962`, `PF4027`, `PF4029`): one round across the corner at the
//!   larger radius `r` (the owner's 12-14 ruling: the smaller pick is named,
//!   [`NotHonoured::CornerAtLarger`]). Where the bands overlap, its axis lies at least `r`
//!   inside `F`'s plane, so the round lies wholly behind `F` and takes it whole: at equal radii
//!   the two conditions are one (the two rounds' centres and the corner round's meet at the
//!   width where the bands just meet, `2 r tan(α/2)` at a symmetric flat, `0.83 r` at a 45
//!   degree flat on a square corner), so the corner round runs up to the width where the two
//!   rounds meet as one round, and the result goes on smoothly into two rounds past it, with
//!   no refused width between. The round's feet, `r cot(θ/2)` from `K` (`θ` the angle between
//!   `A` and `B`), lie on `A` and `B` themselves: the strip of each between its picked edge
//!   and the foot line holds no other edge of the face (each a line), so the round runs on the
//!   two side faces and nowhere else. A rib whose top is the flat and whose drafted walls meet
//!   far past the body (1 degree: the feet 57 mm down, past the walls) answers as before; one
//!   whose walls meet within reach (10 or 30 degrees) is rounded as its pointed twin is.
//! - **Chamfers** (row `PF4028`, reading A of the owner's 12-14 ruling): one chamfer across
//!   the corner, set back `d` from the flat's own edges along `A` and `B` (measured from what
//!   is there, not from the cut-off corner `K`): the two-distance chamfer of `K`, its setbacks
//!   `d` plus each edge's distance from `K`. Its feet lie on `A` and `B` (the same strip test).
//!   The chamfer's plane cuts off the triangle (`K`, feet), which holds the sliver (`K`,
//!   `e1`, `e2`), so it takes the flat whole at any width where the bands overlap. Past
//!   `w = 2d` the two chamfers fit and are cut as asked; the two results differ there (one
//!   plane against two), as the reading asks.
//!
//! `A` and `B` share no edge before the flat goes, so its deletion leaves them one, the
//! corner.
//!
//! **Built.** The flat is deleted, `A` and `B` closing to their sharp corner
//! (`scx_local::delete_faces`, the four-neighbour collapse), and that corner's edge is blended
//! in the asks' place. Because the flat separates the corner from what the blend leaves (the
//! round's axis behind `F`, its feet on `A` and `B` past `e1` and `e2`; the chamfer's feet past
//! them), the material the deletion adds (the sliver between `F` and the corner) lies inside
//! what the blend takes: the result is the body less the corner's region, no point outside the
//! body. The asked edges' intent carries to the blend in their place (07 §12 rule 2), the
//! larger round's pick answering. The flat is reported gone:
//! [`scx_brep::op::WarningKind::FeatureRemoved`] on `F` with [`Removal::Rounded`] and a
//! record: its area, and bound 0, since the result is exact (the sliver the deletion adds is
//! taken whole by the blend, so nothing moves the volume from the exact one).
//!
//! **Not taken** (the blend answers as before): a round on one edge and a chamfer on the other,
//! unequal chamfers, conic chamfers, concave flats, curved faces, a flat with other edges
//! asked, turn rules or setbacks on the picks, or a corner whose sliver
//! another face reaches into deeper than the deletion's section tolerance, twice the resolution
//! (row `PF4058`; shallower, the deletion closes the corner over it). An end face the flat
//! stands on (a concave end, as a column on a base) is taken, square to the edges or not: the
//! deletion closes the corner on it, or refuses by name where its patches run into the base
//! (as on main from about 0.1 rad of slope), never the silent normal path. A curved end face
//! the flat stands in (a trough bending up toward it, or a curved face not read in closed
//! form) is not taken: the deletion's patches run into the base it rises to. A flat whose end
//! edge is a curve (its end face curved across the flat: a column on a hump not running along
//! the flat, or under a dome, row `PF4148`) is taken as one with straight ends: the sliver's
//! end there reaches the edge's farthest point along the edges, and the record's area is
//! enclosed by the flat's width times its reach. Declined, the hump corner went down the
//! normal path to a Full-clean wrong body with no warning (`th 45`, R1/1.5, rel 1.9e-3 to
//! 3.2e-3). A curved end edge whose enclosure reaches across the edges past the strip between
//! them (a coin standing proud of the flat, row `PF4237`) is not taken: the flat is no longer
//! in the strip that bound and the sliver assume. An end face that collapses to a point over
//! the corner (a sphere's pole, a cone's apex, a horn torus's or a procedural revolution's
//! pole, [`Surface::pole_lines`]) is not taken: the deletion cannot carry a face through it.

use scx_brep::op::{Mm, NotHonoured, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::runout::outward;
use crate::{BlendAsk, Chamfer, InsertError, Size};

/// A narrow flat whose two asked edges are one corner ([`find`]).
#[derive(Debug, Clone)]
pub(crate) struct FlatCorner {
    /// The flat.
    pub flat: FaceId,
    /// Its two asked edges: the one whose pick the corner's blend answers for (the larger
    /// round's, row `PF4027`), and the other.
    pub edges: [EdgeId; 2],
    /// The two faces either side, `sides[i]` across the flat's edge `edges[i]`.
    pub sides: [FaceId; 2],
    /// The corner's blend: its size (a chamfer's setbacks measured from the flat's edges,
    /// `PF4028`) and section.
    pub size: Size,
    /// The corner blend's section.
    pub section: Section,
    /// The smaller round's pick, rounded at the larger radius (`PF4027`): its edge and the
    /// radius asked on it.
    pub smaller: Option<(EdgeId, f64)>,
    /// The record of the flat's removal: its area, bound 0 (the result is exact).
    pub removed: Removed,
}

/// What an asked edge of a flat is asked as, where [`find`] reads it.
#[derive(Debug, Clone, Copy)]
enum Pick {
    /// A circular round of this radius.
    Round(f64),
    /// A chord chamfer set back this far along both faces.
    Chamfer(f64),
}

/// A line edge's point and unit direction, within `tol`.
fn line(body: &Brep, e: EdgeId, tol: f64) -> Option<(Point3, Vec3, f64)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (p, d) = line_of(curve, *interval, tol)?;
    let len = (edge.end().point() - edge.start().point()).length();
    let n = d.length();
    (n > 0.0).then(|| (p, d / n, len))
}

/// The two faces of `e`, `None` unless it has exactly two distinct ones.
fn two_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let fins: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    match fins.as_slice() {
        [a, b] if a != b => Some([*a, *b]),
        _ => None,
    }
}

/// What `e` is asked as, where its ask is a circular round of one radius or a chord chamfer
/// of one setback.
fn pick_of(asks: &[BlendAsk], e: EdgeId) -> Option<Pick> {
    let ask = asks.iter().find(|a| a.edges.contains(&e))?;
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(Pick::Round(r.mm())),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(Pick::Chamfer(d.mm())),
        _ => None,
    }
}

/// `tan(α/2)` for the turn `α` between unit normals `a` and `b`: a round of radius `r` on
/// their edge reaches `r tan(α/2)` across either face.
fn half_turn_tan(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length() / (1.0 + a.dot(b))
}

/// The first narrow flat of `body` whose two asked edges are one corner (module docs), or
/// `None`.
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    resolution: Resolution,
) -> Option<FlatCorner> {
    let tol = resolution.approx().mm();
    if !opts.setbacks.is_empty() {
        return None;
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let turned = |e: EdgeId| opts.edge_turns.iter().any(|t| t.edge == e);
    for &e1 in &asked {
        if pick_of(asks, e1).is_none() {
            continue;
        }
        let Some(faces) = two_faces(body, e1) else {
            continue;
        };
        for flat in faces {
            if let Some(found) = flat_at(
                body,
                asks,
                &asked,
                flat,
                e1,
                (tol, resolution.zone().mm(), resolution.xsect().mm()),
            ) && !found.edges.into_iter().any(turned)
            {
                return Some(found);
            }
        }
    }
    None
}

/// The side face across `e` from `flat`.
fn side(body: &Brep, flat: FaceId, e: EdgeId) -> Option<FaceId> {
    let [x, y] = two_faces(body, e)?;
    Some(if x == flat { y } else { x })
}

/// [`find`] at one flat `flat` of asked edge `e1`.
fn flat_at(
    body: &Brep,
    asks: &[BlendAsk],
    asked: &[EdgeId],
    flat: FaceId,
    e1: EdgeId,
    (tol, zone, reach): (f64, f64, f64),
) -> Option<FlatCorner> {
    let face = body.face(flat)?;
    if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    let ring: Vec<EdgeId> = face.loops().next()?.uses().map(|u| u.edge().id()).collect();
    let [a, b, c, d] = ring.as_slice() else {
        return None;
    };
    let ring = [*a, *b, *c, *d];
    let i = ring.iter().position(|&x| x == e1)?;
    let e2 = *ring.get((i + 2) % 4)?;
    let ends = [*ring.get((i + 1) % 4)?, *ring.get((i + 3) % 4)?];
    // the flat's other edges are not asked, and the opposite one is, as the same kind
    if ends.iter().any(|e| asked.contains(e)) || e2 == e1 {
        return None;
    }
    let (p1, p2) = (pick_of(asks, e1)?, pick_of(asks, e2)?);
    let (sa, sb) = (side(body, flat, e1)?, side(body, flat, e2)?);
    // the end faces, across the flat's two other edges: the corner's blend runs out through
    // them, as the pointed twin's does, square to the edges or not (row PF4057)
    let caps = [side(body, flat, ends[0])?, side(body, flat, ends[1])?];
    if caps.iter().any(|c| [flat, sa, sb].contains(c)) {
        return None;
    }
    if sa == sb || sa == flat || sb == flat || share_edge(body, sa, sb)? {
        return None;
    }
    let (n_f, n_a, n_b) = (outward(body, flat)?, outward(body, sa)?, outward(body, sb)?);
    let (q1, t1, len1) = line(body, e1, tol)?;
    let (q2, t2, len2) = line(body, e2, tol)?;
    // parallel edges: the far one's direction off the near one's within tol over its length
    if t1.cross(t2).length() * len1.max(len2) > tol {
        return None;
    }
    // each edge convex: the flat runs from it behind the other face's plane
    let across = q2 - q1;
    let off = across - t1 * across.dot(t1);
    let w = off.length();
    if n_a.dot(off) >= -tol || n_b.dot(-off) >= -tol {
        return None;
    }
    // the corner line, where A and B meet, and the line r inside both, each where it crosses
    // the plane square to the edges at q1 (one 3 x 3 solve by Cramer's rule); A and B
    // parallel hold no corner
    let den = n_a.dot(n_b.cross(t1));
    if den.abs() <= f64::EPSILON {
        return None;
    }
    let at = |ha: f64, hb: f64| -> Point3 {
        let ht = t1.dot(q1 - Point3::ORIGIN);
        Point3::ORIGIN + (n_b.cross(t1) * ha + t1.cross(n_a) * hb + n_a.cross(n_b) * ht) / den
    };
    let (ha, hb) = (n_a.dot(q1 - Point3::ORIGIN), n_b.dot(q2 - Point3::ORIGIN));
    let k = at(ha, hb);
    let blend = match (p1, p2) {
        (Pick::Round(r1), Pick::Round(r2)) => {
            // the two rounds' bands on the flat overlap: they cannot be cut side by side
            // (where they fit, they are two rounds, answered as before). Where they overlap
            // the corner's round at the larger radius lies wholly behind the flat (its axis
            // r inside the flat's plane: both hold, or neither, where the bands just meet),
            // so it takes the flat whole, up to the width where the two rounds meet as one
            // (rows PF3962, PF4029)
            if w >= r1 * half_turn_tan(n_a, n_f) + r2 * half_turn_tan(n_b, n_f) {
                return None;
            }
            let r = r1.max(r2);
            let x = at(ha - r, hb - r);
            // the axis behind the flat, which the overlap gives; read within tol, which
            // only rounding moves it by
            if n_f.dot(x - q1) > -r + tol {
                return None;
            }
            // the round's feet, at r from its axis on A and on B (r cot(θ/2) from the
            // virtual corner k), on the two side faces themselves (row PF3962, ruled 12-14)
            for (side, e, foot) in [(sa, e1, x + n_a * r), (sb, e2, x + n_b * r)] {
                if !feet_on(body, side, e, caps, (t1, foot - k), foot, tol)? {
                    return None;
                }
            }
            Corner::Round { r1, r2 }
        }
        (Pick::Chamfer(d1), Pick::Chamfer(d2)) => {
            // equal chamfers whose bands on the flat overlap (each sets back d along it):
            // one chamfer across the corner, set back d from the flat's own edges on A and B
            // (reading A, the owner's 12-14 ruling, row PF4028)
            if (d1 - d2).abs() > tol || w >= d1 + d2 {
                return None;
            }
            let mut setbacks = [0.0; 2];
            for (s, (side, e, q)) in setbacks.iter_mut().zip([(sa, e1, q1), (sb, e2, q2)]) {
                // the edge's distance from the corner, along its side square to the edges
                let to = q - k;
                let out = to - t1 * to.dot(t1);
                let at_edge = out.length();
                if at_edge <= 0.0 {
                    return None;
                }
                let foot = k + out * ((at_edge + d1) / at_edge);
                if !feet_on(body, side, e, caps, (t1, foot - k), foot, tol)? {
                    return None;
                }
                *s = at_edge + d1;
            }
            Corner::Chamfer {
                first: setbacks[0],
                second: setbacks[1],
            }
        }
        _ => return None,
    };
    // the sliver between the flat and the corner, which the flat's deletion fills, is clear
    // of the rest of the body: a corner pointing into another arm of the part is no corner
    // the deletion can close, and the picks are answered as before (row PF4058)
    let sliver = Sliver::new(
        body,
        (flat, n_f),
        [(q1, n_a), (q2, n_b)],
        (k, t1),
        ends,
        (tol, zone, reach),
    )?;
    if sliver.met(body, [flat, sa, sb, caps[0], caps[1]])? {
        return None;
    }
    // a curved end face that collapses to a point over the corner (a sphere's pole or a
    // cone's apex above `K`, a procedural revolution's generator end on its axis: every pole
    // `Surface::pole_lines` lists, row PF4237): the deletion's face carried over the sliver
    // would run through that point, which it cannot bound (`PoleNeedsEdge`, a defect), so the
    // read declines and the picks are answered as on main (row PF4148)
    for cap in caps {
        if body
            .face(cap)?
            .surface()
            .pole_lines()
            .into_iter()
            .flatten()
            .any(|p| sliver.over(p.point))
        {
            return None;
        }
    }
    let straight = ends.iter().all(|&e| line(body, e, tol).is_some());
    let removed = Removed {
        how: Removal::Rounded,
        // a trapezoid (its two asked edges parallel, its ends lines), its ends square to
        // them or not; with a curved end (on a hump or under a dome, row PF4148) at most
        // its width times its reach along the edges, which encloses it
        area: if straight {
            w * (len1 + len2) / 2.0
        } else {
            w * (sliver.span.1 - sliver.span.0)
        },
        // exact: the sliver between the flat and the corner is inside what the blend
        // takes, so the volume stands nowhere off the exact one
        bound: 0.0,
    };
    let (edges, sides, size, section, smaller) = match blend {
        Corner::Round { r1, r2 } if r2 > r1 + tol => (
            [e2, e1],
            [sb, sa],
            Size::Radius(Length::from_mm(r2)),
            Section::Circle,
            Some((e1, r1)),
        ),
        Corner::Round { r1, r2 } => (
            [e1, e2],
            [sa, sb],
            Size::Radius(Length::from_mm(r1)),
            Section::Circle,
            (r1 > r2 + tol).then_some((e2, r2)),
        ),
        Corner::Chamfer { first, second } => (
            [e1, e2],
            [sa, sb],
            Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(first),
                second: Length::from_mm(second),
                along: sa,
            }),
            Section::Chord,
            None,
        ),
    };
    Some(FlatCorner {
        flat,
        edges,
        sides,
        size,
        section,
        smaller,
        removed,
    })
}

/// The blend [`flat_at`] reads across a corner.
#[derive(Debug, Clone, Copy)]
enum Corner {
    /// Rounds of radius `r1` on the first edge and `r2` on the second.
    Round { r1: f64, r2: f64 },
    /// A chamfer set back `first` along the first side, `second` along the second, from the
    /// corner.
    Chamfer { first: f64, second: f64 },
}

/// The sliver between a narrow flat and its virtual corner (row `PF4058`): the prism over the
/// triangle of the flat's two asked edges' lines and the corner line, between the end planes
/// (each an end face's plane, or the plane square to the edges through the flat's farthest
/// point that way where the end face is curved), as half-spaces `n . x <= h`.
struct Sliver {
    /// The half-spaces: `A`'s and `B`'s planes, the flat's (outside it), the two ends'.
    sides: [(Vec3, f64); 5],
    /// Its six corners: the asked edges' and the corner's lines at each end plane.
    corners: [[Point3; 3]; 2],
    /// Its own frame, from the body alone: the corner `K`, `z` along the edges, `x` the
    /// flat's outward normal. A face read by its box is boxed in it, so the read does not
    /// depend on where the part stands in the world.
    frame: Frame,
    /// The map from world coordinates to [`Self::frame`]'s.
    local: Affine,
    /// The resolution (the zone): what a face's box is grown by, and the side of the least
    /// area a face's piece inside the sliver keeps to meet it (thinner than the resolution is
    /// gone, the owner's 12-12 ruling).
    zone: f64,
    /// The resolution's rounding share (half the zone), within which an edge is read as a
    /// line.
    tol: f64,
    /// The deletion's section tolerance (twice the zone): a face reaching into the sliver no
    /// deeper lies on the planes the deletion extends to `K` within the tolerance it reads
    /// them to, so it closes the corner over it (main builds those exactly, and refuses by
    /// name deeper); only a face reaching in deeper meets the sliver (fix round 4 of row
    /// PF4057).
    reach: f64,
    /// The flat's reach along the edges from `K`, least and most (`t . (x - K)` over its
    /// boundary): its vertices', and a curved end edge's enclosure (row `PF4148`).
    span: (f64, f64),
}

impl Sliver {
    /// The sliver of the flat `(flat, n_f)` whose asked edges' lines are `(q, n)` (a point and
    /// their side face's outward normal) and whose virtual corner is `(k, t)`, its end edges
    /// `ends` (lines, or curves on a curved end face); `None` where an end face is parallel
    /// to the edges or a curved end edge cannot be enclosed.
    fn new(
        body: &Brep,
        (flat, n_f): (FaceId, Vec3),
        lines: [(Point3, Vec3); 2],
        (k, t): (Point3, Vec3),
        ends: [EdgeId; 2],
        (tol, zone, reach): (f64, f64, f64),
    ) -> Option<Self> {
        let [(q1, n_a), (q2, n_b)] = lines;
        let along = |p: Point3| t.dot(p - Point3::ORIGIN);
        let verts: Vec<Point3> = body
            .face(flat)?
            .loops()
            .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
            .collect();
        // the flat's middle, inside the sliver's end planes
        let mid = verts
            .iter()
            .fold(Vec3::ZERO, |a, p| a + (*p - Point3::ORIGIN))
            / 4.0;
        let mid = Point3::ORIGIN + mid;
        let frame = Frame::new(k, t, n_f)?;
        let local = frame.to_affine().inverse()?;
        // the strip between the asked edges' lines, across them (`y` in the sliver's frame)
        let (y1, y2) = (local.apply(q1).y, local.apply(q2).y);
        let span = span(body, flat, &local, (y1.min(y2), y1.max(y2)), tol)?;
        let mut planes = [(Vec3::ZERO, 0.0); 2];
        for (plane, end) in planes.iter_mut().zip(ends) {
            let cap = side(body, flat, end)?;
            let q = body.edge(end)?.start().point();
            *plane = if let Some(n) = outward(body, cap) {
                (n, n.dot(q - Point3::ORIGIN))
            } else {
                // a curved end face the flat stands on that bends up toward it (a trough the
                // column stands in): the deletion's patches of A and B run into the base it
                // rises to (`PatchIntersectsFace`, R 8 to 25 under a 0.6 flat), so the read
                // declines and the picks are answered as on main (fix round 4 of PF4057)
                if trough(body, cap, end, mid, n_f)? {
                    return None;
                }
                // the end face curved: the plane square to the edges through the flat's
                // farthest point on this end's side, its vertices or a curved end edge's
                // (on a hump, or under a dome whose edge bulges past its vertices: row
                // PF4148)
                let at_k = along(k);
                if along(q) >= along(mid) {
                    (t, at_k + span.1)
                } else {
                    (-t, -(at_k + span.0))
                }
            };
            // a concave end (the flat stands on the end face, as a column on a base): the
            // face's outward normal points into the sliver, so the sliver keeps the other
            // side of its plane, square to the edges or not (the deletion closes the corner
            // on it, or refuses by name: row PF4057's fix round)
            if plane.0.dot(mid - Point3::ORIGIN) > plane.1 {
                *plane = (-plane.0, -plane.1);
            }
            if plane.0.dot(t).abs() <= f64::EPSILON {
                return None;
            }
        }
        let mut corners = [[Point3::ORIGIN; 3]; 2];
        for (row, (n, h)) in corners.iter_mut().zip(planes) {
            for (c, p) in row.iter_mut().zip([q1, q2, k]) {
                *c = p + t * ((h - n.dot(p - Point3::ORIGIN)) / n.dot(t));
            }
        }
        let face = |n: Vec3, p: Point3| (n, n.dot(p - Point3::ORIGIN));
        Some(Self {
            sides: [
                face(n_a, q1),
                face(n_b, q2),
                face(-n_f, q1),
                planes[0],
                planes[1],
            ],
            corners,
            frame,
            local,
            zone,
            tol,
            reach,
            span,
        })
    }

    /// Whether `p` lies over the sliver's triangle, at any height along the edges: inside
    /// `A`'s, `B`'s and the flat's planes, grown by the zone.
    fn over(&self, p: Point3) -> bool {
        self.sides
            .iter()
            .take(3)
            .all(|&(n, h)| n.dot(p - Point3::ORIGIN) <= h + self.zone)
    }

    /// The signed area, about `n`, of the polygon `pts` clipped to the sliver shrunk by
    /// [`Self::reach`] (Sutherland-Hodgman: one half-space at a time keeps a polygon's sense).
    fn clipped_area(&self, pts: &[Point3], n: Vec3) -> f64 {
        let mut poly = pts.to_vec();
        for (m, h) in self.sides {
            let d = |p: Point3| m.dot(p - Point3::ORIGIN) - (h - self.reach);
            let mut next = Vec::with_capacity(poly.len() + 1);
            for (i, &p) in poly.iter().enumerate() {
                let Some(&q) = poly.get((i + 1) % poly.len()) else {
                    break;
                };
                let (dp, dq) = (d(p), d(q));
                if dp <= 0.0 {
                    next.push(p);
                }
                if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
                    next.push(p + (q - p) * (dp / (dp - dq)));
                }
            }
            poly = next;
            if poly.len() < 3 {
                return 0.0;
            }
        }
        let o = poly.first().copied().unwrap_or(Point3::ORIGIN);
        poly.iter()
            .zip(poly.iter().skip(1))
            .map(|(a, b)| n.dot((*a - o).cross(*b - o)))
            .sum::<f64>()
            / 2.0
    }

    /// Whether a face of `body` but `skip` runs into the sliver; `None` where a face cannot
    /// be read. A plane face of line edges is read exactly: the face less its holes, clipped
    /// to the sliver shrunk by [`Self::reach`], keeps more than the zone squared of area.
    /// Any other face is read by its box in the sliver's own frame (its surface carried there
    /// and enclosed over the face's uv, grown by the zone): one whose box overlaps the
    /// sliver's by more than four zones along every axis (the deletion's own box gate), and
    /// that no side of the sliver shrunk by the reach and the zone keeps out, is taken as
    /// meeting it. Neither read depends on the world frame.
    fn met(&self, body: &Brep, skip: [FaceId; 5]) -> Option<bool> {
        let (tol, zone) = (self.tol, self.zone);
        let world = Extent3d::hull(self.corners.iter().flatten().copied())?;
        let own = Extent3d::hull(
            self.corners
                .iter()
                .flatten()
                .map(|p| self.frame.to_local(*p)),
        )?;
        // the sides in the sliver's frame: n . x <= h is n' . x' <= h - n . o
        let o = self.frame.origin() - Point3::ORIGIN;
        let sides = self
            .sides
            .map(|(n, h)| (self.frame.dir_to_local(n), h - n.dot(o)));
        for face in body.faces() {
            if skip.contains(&face.id()) {
                continue;
            }
            let exact = matches!(face.surface(), Surface::Plane(_))
                && face
                    .loops()
                    .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                    .all(|e| line(body, e, tol).is_some());
            if exact {
                // a face whose box keeps clear of the sliver's box is not read further (a
                // sound skip: the exact read below finds no area there either)
                if apart(face.bounding_box()?, world, zone) {
                    continue;
                }
                let Surface::Plane(plane) = face.surface() else {
                    return None;
                };
                // the face less its holes, clipped to the sliver: area left means it runs in
                let n = Vec3::from(plane.frame().z());
                let area: f64 = face
                    .loops()
                    .map(|l| {
                        let pts: Vec<Point3> = l.uses().map(|u| u.start().point()).collect();
                        self.clipped_area(&pts, n)
                    })
                    .sum();
                if area.abs() > zone * zone {
                    return Some(true);
                }
            } else {
                // a plane face with curved edges keeps out where the sliver's corners all lie
                // strictly on one side of its plane (the sliver is their hull), however its box
                // falls: a slab's side wall 20 mm off, turned 45 degrees to the sliver's frame,
                // has a box over the whole sliver (row PF4148, a column on an R60 hump)
                if let Surface::Plane(plane) = face.surface() {
                    let n = Vec3::from(plane.frame().z());
                    let h = n.dot(plane.frame().origin() - Point3::ORIGIN);
                    let d = self
                        .corners
                        .iter()
                        .flatten()
                        .map(|c| n.dot(*c - Point3::ORIGIN) - h);
                    let (lo, hi) = d.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                        (lo.min(x), hi.max(x))
                    });
                    if lo > 0.0 || hi < 0.0 {
                        continue;
                    }
                }
                // perf: one surface carried into the sliver's frame and enclosed per face read
                // by its box (row PF4058 fix), only on the flat-corner read
                // a box overlap under four zones is below the resolution, as the deletion's
                // own box gate reads it (boxes grown by the zone overlap by twice it where
                // two faces only touch): the deletion closes the corner over such a face
                let bx = self.own_box(face)?;
                if apart(bx, own, 4.0 * zone) {
                    continue;
                }
                let kept_out = sides.iter().any(|&(n, h)| {
                    bx.corners()
                        .iter()
                        .all(|c| n.dot(*c - Point3::ORIGIN) >= h - zone - self.reach)
                });
                if !kept_out {
                    return Some(true);
                }
            }
        }
        Some(false)
    }

    /// A box holding `face` in the sliver's frame: its surface carried there by
    /// [`Self::local`] (an exact image, `Surface::transformed`), enclosed over the face's uv
    /// enclosure mapped along, grown by its rim's records and the resolution as
    /// `Face::bounding_box` grows its world box. `None` where it cannot be enclosed.
    fn own_box(&self, face: scx_brep::Face<'_>) -> Option<Extent3d> {
        let (surface, map) = face.surface().transformed(&self.local).ok()?;
        let uv = face.uv_enclosure()?;
        let (lo, hi) = (uv.min(), uv.max());
        let uv = Extent2d::hull(
            [
                Point2::new(lo.x, lo.y),
                Point2::new(hi.x, lo.y),
                Point2::new(lo.x, hi.y),
                Point2::new(hi.x, hi.y),
            ]
            .map(|p| map.apply(p)),
        )?;
        let rim = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
        surface.box_over(uv)?.expanded(rim + self.zone)
    }
}

/// Whether the curved end face `cap`, met by the flat along its end edge `end` (a line), is a
/// trough the flat stands in: an end face the flat stands on (its outward normal at the end
/// edge's middle points over the flat, toward `mid`) that bends toward that normal across the
/// edge (along the flat's outward normal `n_f`, carried into its tangent plane). Read in
/// closed form on a cylinder, cone, sphere or torus (the foot of the edge's middle is the
/// kind's own closed form); any other curved face is taken as one (`true`), so the read
/// declines where it cannot tell. `None` where a face, edge or normal is missing.
fn trough(body: &Brep, cap: FaceId, end: EdgeId, mid: Point3, n_f: Vec3) -> Option<bool> {
    const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
    let face = body.face(cap)?;
    let s = face.surface();
    if !matches!(
        s,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return Some(true);
    }
    let edge = body.edge(end)?;
    let (a, b) = (edge.start().point(), edge.end().point());
    let m = a + (b - a) * 0.5;
    // the analytic kinds' foot is their closed form: no budget is read
    let at = s
        .invert(m, None, None, &mut Budget::unlimited(), &Stop::new())
        .ok()?
        .foot()
        .at;
    let n = s.normal(at, ABOVE)?.as_vec();
    // the face's outward normal is the surface's where the solid lies behind it
    let sign = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    if (n * sign).dot(mid - m) <= 0.0 {
        return Some(false);
    }
    let bend = s.normal_curvature(at, ABOVE, n_f - n * n_f.dot(n))?;
    Some(bend.along * sign > 0.0)
}

/// The least and most `z` over the boundary of `flat` in the frame `local` maps into (`z` along
/// the flat's edges): a line edge's ends, a curved edge's enclosure carried there exactly
/// ([`scx_curve::Curve::transformed`], [`scx_curve::Curve::enclose_over`]). `None` where an
/// edge or its image is missing, or where the boundary's enclosure reaches across the edges
/// (along `y`) past the strip `strip` between the asked edges' lines by more than `tol`.
///
/// The second is the read's own limit (row `PF4237`): the record's area with a curved end, the
/// width times this reach, holds the flat only while it stays in the strip, and the sliver's
/// prism is the strip's. A curved end bulging out past an asked edge's line (a coin standing
/// proud of the flat's plane, its disk merged with the flat) holds area outside both: true
/// area 6.11 against a width times reach of about 3.8. Taken, the deletion refused it by name
/// or failed on it (`Pcurves(Winds)`); declined, the picks are answered as before.
fn span(
    body: &Brep,
    flat: FaceId,
    local: &Affine,
    strip: (f64, f64),
    tol: f64,
) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut across_lo, mut across_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for l in body.face(flat)?.loops() {
        for u in l.uses() {
            let edge = u.edge();
            let ((a, b), (c, d)) = if line(body, edge.id(), tol).is_some() {
                let (p, q) = (
                    local.apply(edge.start().point()),
                    local.apply(edge.end().point()),
                );
                ((p.z.min(q.z), p.z.max(q.z)), (p.y.min(q.y), p.y.max(q.y)))
            } else {
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    return None;
                };
                let (image, shift) = curve.transformed(local).ok()?;
                let over = shift.extent(*interval)?;
                let p = image.enclose_over(over.min(), over.max());
                ((p.z.lo, p.z.hi), (p.y.lo, p.y.hi))
            };
            lo = lo.min(a);
            hi = hi.max(b);
            across_lo = across_lo.min(c);
            across_hi = across_hi.max(d);
        }
    }
    (lo <= hi && across_lo >= strip.0 - tol && across_hi <= strip.1 + tol).then_some((lo, hi))
}

/// Whether boxes `a` and `b` keep apart, or overlap by no more than `zone`, along some axis.
fn apart(a: Extent3d, b: Extent3d, zone: f64) -> bool {
    let (al, ah, bl, bh) = (a.min(), a.max(), b.min(), b.max());
    [
        (al.x, ah.x, bl.x, bh.x),
        (al.y, ah.y, bl.y, bh.y),
        (al.z, ah.z, bl.z, bh.z),
    ]
    .into_iter()
    .any(|(al, ah, bl, bh)| ah < bl + zone || al > bh - zone)
}

/// Whether faces `a` and `b` already share an edge, `None` where a face is missing.
fn share_edge(body: &Brep, a: FaceId, b: FaceId) -> Option<bool> {
    let face = body.face(a)?;
    Some(
        face.loops()
            .any(|l| l.uses().any(|u| u.edge().fins().any(|f| f.face == b))),
    )
}

/// Whether the round's foot line through `foot` (parallel to `t`) lies on the side face
/// `side`, which `e` bounds: the strip of `side` from `e` out to the foot line, over `e`'s
/// length, holds no other edge of the face but its edges with the end faces `caps`. `out`
/// points from the virtual corner to the foot (the foot's way in from `e`, in the side's
/// plane, square to `t`). An edge with an end face is where the blend runs out, as the pointed
/// twin's does: one not square to the edges (a top sloping from the flat) runs into the strip
/// and is no wall the feet stop at (row `PF4057`). Closed form: each other edge of `side` is a
/// line (`None`, no route, otherwise) clipped against the strip shrunk by `tol`. A foot on the
/// corner's side of `e` is off the face.
fn feet_on(
    body: &Brep,
    side: FaceId,
    e: EdgeId,
    caps: [FaceId; 2],
    (t, out): (Vec3, Vec3),
    foot: Point3,
    tol: f64,
) -> Option<bool> {
    let n = out.length();
    if n <= 0.0 {
        return None;
    }
    let out = out / n;
    let edge = body.edge(e)?;
    let q0 = edge.start().point();
    let uv = |p: Point3| (t.dot(p - q0), out.dot(p - q0));
    let s = out.dot(foot - q0);
    if s < -tol {
        return Some(false);
    }
    let ue = t.dot(edge.end().point() - q0);
    let lo = (ue.min(0.0) + tol, tol);
    let hi = (ue.max(0.0) - tol, s - tol);
    if lo.0 >= hi.0 || lo.1 >= hi.1 {
        return Some(true);
    }
    for l in body.face(side)?.loops() {
        for u in l.uses() {
            let other = u.edge();
            if other.id() == e || other.fins().any(|f| caps.contains(&f.face)) {
                continue;
            }
            line(body, other.id(), tol)?;
            let (p, q) = (uv(other.start().point()), uv(other.end().point()));
            if crosses(p, q, lo, hi) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Whether the segment `p` to `q` meets the open box `lo` to `hi` (Liang-Barsky clipping).
fn crosses(p: (f64, f64), q: (f64, f64), lo: (f64, f64), hi: (f64, f64)) -> bool {
    let d = (q.0 - p.0, q.1 - p.1);
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for (dk, room) in [
        (-d.0, p.0 - lo.0),
        (d.0, hi.0 - p.0),
        (-d.1, p.1 - lo.1),
        (d.1, hi.1 - p.1),
    ] {
        if dk.abs() < f64::MIN_POSITIVE {
            // parallel to this side: inside its half-plane or not at all
            if room <= 0.0 {
                return false;
            }
        } else {
            let at = room / dk;
            if dk < 0.0 {
                t0 = t0.max(at);
            } else {
                t1 = t1.min(at);
            }
        }
    }
    t0 < t1
}

/// The asks with `corner` asked in place of the flat's two edges, and each such ask's place
/// among `asks`: the ask of `found.edges[0]` takes `corner` (as its own ask, in front of the
/// rest of its edges, where the corner's size is not the ask's: a chamfer's setbacks from
/// the corner), `found.edges[1]` goes from its ask, and an ask left with no edge goes.
pub(crate) fn asks_on(
    asks: &[BlendAsk],
    found: &FlatCorner,
    corner: EdgeId,
) -> (Vec<BlendAsk>, Vec<usize>) {
    let edges = found.edges;
    let mut out = Vec::with_capacity(asks.len() + 1);
    let mut places = Vec::with_capacity(asks.len() + 1);
    for (k, a) in asks.iter().enumerate() {
        let same = a.size == found.size && a.section == found.section;
        if !same && a.edges.contains(&edges[0]) {
            out.push(BlendAsk {
                edges: vec![corner],
                size: found.size.clone(),
                section: found.section,
            });
            places.push(k);
        }
        let picks: Vec<EdgeId> = a
            .edges
            .iter()
            .filter_map(|&e| {
                if e == edges[0] {
                    same.then_some(corner)
                } else if e == edges[1] {
                    None
                } else {
                    Some(e)
                }
            })
            .collect();
        if picks.is_empty() {
            continue;
        }
        out.push(BlendAsk {
            edges: picks,
            size: a.size.clone(),
            section: a.section,
        });
        places.push(k);
    }
    (out, places)
}

/// The edge of `body` between `sides`, the corner the flat's deletion closed.
pub(crate) fn corner_edge(body: &Brep, sides: [FaceId; 2]) -> Option<EdgeId> {
    let mut found = body.edges().filter(|e| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.len() == 2 && fs.contains(&sides[0]) && fs.contains(&sides[1])
    });
    let e = found.next()?;
    found.next().is_none().then_some(e.id())
}

/// The warnings of `found`: the flat gone with the corner's blend
/// ([`WarningKind::FeatureRemoved`]), and the smaller round's pick rounded at the larger
/// radius ([`NotHonoured::CornerAtLarger`], row `PF4027`).
pub(crate) fn warnings(found: &FlatCorner) -> Vec<Warning> {
    let mut out = vec![Warning {
        entity: Entity::Face(found.flat),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Rounded,
        },
    }];
    if let (Some((edge, asked)), Size::Radius(built)) = (found.smaller, &found.size) {
        out.push(Warning {
            entity: Entity::Edge(edge),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger {
                    by: found.edges[0],
                    asked: Mm::new(asked),
                    built: Mm::new(built.mm()),
                },
            },
        });
    }
    out
}

/// [`InsertError::FlatCorner`] for the flat's deletion refused.
pub(crate) fn deleted(flat: FaceId, cause: scx_local::LocalError) -> InsertError {
    InsertError::FlatCorner { face: flat, cause }
}
