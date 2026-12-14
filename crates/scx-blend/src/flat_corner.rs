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
//! of one radius `r` (one ask or two asks of that radius), `F` meeting a plane `A` at `e1` and
//! a plane `B` at `e2`, both edges convex and parallel; `F` narrower than either round's band
//! on it (`w < r tan(α/2)` at each, `α` the turn between the two faces' outward normals), so
//! neither round fits the flat; and the round of radius `r` tangent to `A` and `B` lies wholly
//! behind `F`: its axis at least `r` inside `F`'s plane. `A` and `B` then meet at an angle
//! (parallel planes hold no such round), along a line parallel to the edges.
//!
//! **Built.** The flat is deleted, `A` and `B` closing to their sharp corner
//! (`scx_local::delete_faces`, the four-neighbour collapse), and that corner's edge is rounded
//! at `r` in the asks' place. Because the round's axis lies behind `F` and its feet on `A` and
//! `B` lie past `e1` and `e2` (the flat separates the corner from the round), the material the
//! deletion adds (the sliver between `F` and the corner) lies inside what the round takes: the
//! result is the body less the corner's region, no point outside the body. The asked edges'
//! intent carries to the round in their place (07 §12 rule 2). The flat is reported gone:
//! [`scx_brep::op::WarningKind::FeatureRemoved`] on `F` with [`Removal::Rounded`] and a
//! record (its area, and the sliver's volume as the bound: the material between `F` and the
//! corner, which the round takes with the rest).
//!
//! **Not taken** (the blend answers as before): chamfers (a chamfer's setback is measured from
//! its edge; across the corner there is no edge of the two picks to measure from, so the
//! chamfer meant is not one body: a question for the owner), unequal radii (no one corner
//! radius is meant; the larger-first reading of rule B would round the corner at the larger
//! and drop the smaller pick, the pin's own unequal build drops one too, and that is a
//! question for the owner), concave flats, curved faces, a flat with other edges asked, or
//! turn rules or setbacks on the picks.

use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::runout::outward;
use crate::{BlendAsk, InsertError, Size};

/// A narrow flat whose two asked edges are one corner ([`find`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct FlatCorner {
    /// The flat.
    pub flat: FaceId,
    /// Its two asked edges, on `A`'s side and on `B`'s.
    pub edges: [EdgeId; 2],
    /// The two faces either side, `A` and `B`.
    pub sides: [FaceId; 2],
    /// The record of the flat's removal: its area and the sliver's volume.
    pub removed: Removed,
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

/// The radius `e` is asked at, where its ask is a circular round of one radius.
fn radius_of(asks: &[BlendAsk], e: EdgeId) -> Option<f64> {
    let ask = asks.iter().find(|a| a.edges.contains(&e))?;
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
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
    tol: f64,
) -> Option<FlatCorner> {
    if !opts.setbacks.is_empty() {
        return None;
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let turned = |e: EdgeId| opts.edge_turns.iter().any(|t| t.edge == e);
    for &e1 in &asked {
        let Some(r) = radius_of(asks, e1) else {
            continue;
        };
        let Some(faces) = two_faces(body, e1) else {
            continue;
        };
        for flat in faces {
            if let Some(found) = flat_at(body, asks, &asked, flat, e1, r, tol)
                && !found.edges.into_iter().any(turned)
            {
                return Some(found);
            }
        }
    }
    None
}

/// [`find`] at one flat `flat` of asked edge `e1` (radius `r`).
fn flat_at(
    body: &Brep,
    asks: &[BlendAsk],
    asked: &[EdgeId],
    flat: FaceId,
    e1: EdgeId,
    r: f64,
    tol: f64,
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
    // the flat's other edges are not asked, and the opposite one is, at the same radius
    if ends.iter().any(|e| asked.contains(e)) || e2 == e1 {
        return None;
    }
    let r2 = radius_of(asks, e2)?;
    if (r2 - r).abs() > tol {
        return None;
    }
    let side = |e: EdgeId| -> Option<FaceId> {
        let [x, y] = two_faces(body, e)?;
        Some(if x == flat { y } else { x })
    };
    let (sa, sb) = (side(e1)?, side(e2)?);
    if sa == sb || sa == flat || sb == flat {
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
    // the flat narrower than either round's band on it
    if w >= r * half_turn_tan(n_a, n_f) || w >= r * half_turn_tan(n_b, n_f) {
        return None;
    }
    // the corner round's axis, at r inside A and B, and the corner line, each where it
    // crosses the plane square to the edges at q1 (one 3 x 3 solve by Cramer's rule)
    let den = n_a.dot(n_b.cross(t1));
    if den.abs() <= f64::EPSILON {
        return None;
    }
    let at = |ha: f64, hb: f64| -> Point3 {
        let ht = t1.dot(q1 - Point3::ORIGIN);
        Point3::ORIGIN + (n_b.cross(t1) * ha + t1.cross(n_a) * hb + n_a.cross(n_b) * ht) / den
    };
    let (ha, hb) = (n_a.dot(q1 - Point3::ORIGIN), n_b.dot(q2 - Point3::ORIGIN));
    let x = at(ha - r, hb - r);
    // wholly behind the flat: the axis at least r inside its plane
    if n_f.dot(x - q1) > -r - tol {
        return None;
    }
    // the sliver between the corner and the flat
    let k = at(ha, hb);
    let depth = n_f.dot(k - q1).max(0.0);
    let length = len1.max(len2);
    let area = w * length;
    Some(FlatCorner {
        flat,
        edges: [e1, e2],
        sides: [sa, sb],
        removed: Removed {
            how: Removal::Rounded,
            area,
            // the triangle between the flat and the corner, along the longer edge
            bound: 0.5 * w * depth * length,
        },
    })
}

/// The asks with `corner` asked in place of the flat's two edges, and each such ask's place
/// among `asks`: the ask of `edges[0]` takes `corner`, `edges[1]` goes from its ask, and an
/// ask left with no edge goes.
pub(crate) fn asks_on(
    asks: &[BlendAsk],
    edges: [EdgeId; 2],
    corner: EdgeId,
) -> (Vec<BlendAsk>, Vec<usize>) {
    let mut out = Vec::with_capacity(asks.len());
    let mut places = Vec::with_capacity(asks.len());
    for (k, a) in asks.iter().enumerate() {
        let picks: Vec<EdgeId> = a
            .edges
            .iter()
            .filter_map(|&e| {
                if e == edges[0] {
                    Some(corner)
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

/// The warning that `flat` is gone with the round ([`WarningKind::FeatureRemoved`]).
pub(crate) fn warning(flat: FaceId) -> Warning {
    Warning {
        entity: Entity::Face(flat),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Rounded,
        },
    }
}

/// [`InsertError::FlatCorner`] for the flat's deletion refused.
pub(crate) fn deleted(flat: FaceId, cause: scx_local::LocalError) -> InsertError {
    InsertError::FlatCorner { face: flat, cause }
}
