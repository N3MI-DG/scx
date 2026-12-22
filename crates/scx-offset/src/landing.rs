// Written for solidcorex. Apache-2.0.
//! An inward shell whose slot floor lands on the face below it, or passes it (row `PF5723`,
//! SolidCraft's `issue_32553` and `issue_32555`), told from the body and the wall before
//! anything is offset.
//!
//! **The event.** A slot or notch with the flat floor `F` runs out through a flat side `R`. A
//! face `P` lies below `F`, facing the other way, `h` from it. Between them `R` is a strip,
//! from `F`'s edge down to `P`'s, or to the top of the round of radius `r` between `R` and
//! `P`. Moved in by the wall `t`, `F` stands at `h - t` over `P` and the strip's foot at
//! `t`, or at `r` where the round survives (`t < r`: its radius is `r - t`, its axis stays at
//! `r`). The strip is gone once `h - t` is no more than that foot. An offset that keeps every
//! face its loops cannot say so: at the landing `R`'s loop runs along itself, past it the loop
//! crosses itself.
//!
//! **What is built** ([`cavity`]). The identity of `crate::features`, for the landed features
//! alone: the inward offset of the body with them filled, less each one's material grown out.
//! Every other feature stays in the filled body, whose offset passes the ordinary gate. So a
//! pinch elsewhere (a round-ended notch tangent to the back wall's offset, a hole's wall
//! tangent to a side's) is refused there as it is with no landed feature beside it, whichever
//! face or loop it is on: that refusal is the shell's.
//!
//! **What is taken** ([`landed`]). All of it is read from support distances along the body's
//! own planes, so it does not change where the body is turned.
//!
//! - The feature is one of `crate::features`' ([`features::pockets`]), no face of it open. Its
//!   faces are planes, each parallel or square to every other and to every side it runs out
//!   through; `F` is its only face facing as it does, and no part of it lies below one of its
//!   own faces.
//! - The strip is on one side `R`: `F`'s edge and the foot's edge are parallel lines there, and
//!   `F`'s edge, grown by the wall at both ends, lies inside the foot's.
//! - The feature owns the event: every other face of the body but its sides, `P` and the
//!   strips' rounds lies more than two walls behind one of its faces. Asked again of the
//!   filled body's offset, one wall behind the grown face, since a sharp corner of an offset
//!   may reach farther than the wall.
//!
//! Anything else is no landed feature, and the shell takes its ordinary route.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, Use};
use scx_curve::Curve;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::consumed::extent;
use crate::error::OffsetError;
use crate::features::{self, Feature};
use crate::join::Offset;
use crate::thin::outward_plane;

/// A face's plane: a point on it and its unit normal, out of the material.
type Plane = (Point3, Vec3);

/// A feature whose floor lands on the face below it or passes it (module docs).
pub(crate) struct Landed {
    /// The feature.
    pub(crate) feature: Feature,
    /// The planes of its faces, in the body.
    walls: Vec<Plane>,
    /// The faces its grown material may meet: the sides it runs out through, the face below
    /// and the strips' rounds.
    meets: BTreeSet<FaceId>,
}

impl Landed {
    /// Whether every face of `body` but the feature's own and those it may meet lies more than
    /// `depth` behind one of the feature's faces.
    pub(crate) fn apart(&self, body: &Brep, depth: f64) -> bool {
        let past = depth + body.resolution().zone().mm();
        body.faces()
            .filter(|f| !self.meets.contains(&f.id()) && !self.feature.faces().contains(&f.id()))
            .all(|f| {
                self.walls.iter().any(|&(o, n)| {
                    reach(f, -n).is_some_and(|(lo, _)| lo + n.dot(o.to_vec()) > past)
                })
            })
    }
}

/// Bounds on `u · q` over the points `q` of `face`: from its edges' closed forms, else from
/// its box, which only reaches farther.
fn reach(face: Face<'_>, u: Vec3) -> Option<(f64, f64)> {
    extent(face, u).or_else(|| {
        let b = face.bounding_box()?;
        b.corners()
            .iter()
            .map(|c| u.dot(c.to_vec()))
            .fold(None, |at: Option<(f64, f64)>, x| {
                Some(at.map_or((x, x), |(lo, hi)| (lo.min(x), hi.max(x))))
            })
    })
}

/// Whether two unit vectors are parallel or opposite.
fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= EFF_ZERO_RAD
}

/// Whether two unit vectors are square to each other.
fn square(a: Vec3, b: Vec3) -> bool {
    a.dot(b).abs() <= EFF_ZERO_RAD
}

/// The ends of `e` where it is a straight edge.
fn line(e: Edge<'_>) -> Option<(Point3, Point3)> {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
    .then(|| (e.start().point(), e.end().point()))
}

/// The one face across `e` from `f`.
fn across<'a>(body: &'a Brep, e: Edge<'a>, f: FaceId) -> Option<Face<'a>> {
    let mut other = e.fins().map(|x| x.face).filter(|&g| g != f);
    let g = other.next()?;
    other.next().is_none().then(|| body.face(g))?
}

/// What lies under a floor along one side: the face below, how far below the floor, and the
/// round between that face and the side with its radius.
struct Foot {
    below: FaceId,
    h: f64,
    round: Option<(FaceId, f64)>,
}

/// The foot of the strip of side `r` that runs down from the floor `f` (edge `top`), for the
/// wall `t` (module docs). `None` where there is none, or it is of a kind not read.
fn foot(
    body: &Brep,
    r: Face<'_>,
    top: Edge<'_>,
    f: Plane,
    opened: &BTreeSet<FaceId>,
    t: f64,
) -> Option<Foot> {
    let tol = body.resolution().xsect().mm();
    let side = outward_plane(r)?;
    let (a, b) = line(top)?;
    let along = (b - a).normalized()?.as_vec();
    let under = |p: Face<'_>| -> Option<f64> {
        let (o, n) = outward_plane(p)?;
        let h = f.1.dot(f.0 - o);
        (parallel(n, f.1) && n.dot(f.1) < 0.0 && h > tol && !opened.contains(&p.id())).then_some(h)
    };
    // The floor's edge, grown by the wall at both ends, inside the foot's.
    let inside = |e: Edge<'_>| {
        line(e).is_some_and(|(c, d)| {
            let (c, d) = (along.dot(c - a), along.dot(d - a));
            let len = along.dot(b - a);
            (d - c).abs() > tol
                && parallel(along, (line_dir(e)).unwrap_or(f.1))
                && c.min(d) < -t - tol
                && c.max(d) > len + t + tol
        })
    };
    r.uses().map(Use::edge).find_map(|e| {
        if e.id() == top.id() || !inside(e) {
            return None;
        }
        let g = across(body, e, r.id())?;
        if let Some(h) = under(g) {
            return Some(Foot {
                below: g.id(),
                h,
                round: None,
            });
        }
        let Surface::Cylinder(c) = g.surface() else {
            return None;
        };
        let (axis, radius) = (c.frame().z().as_vec(), c.radius().mm());
        if !parallel(axis, along) || opened.contains(&g.id()) || radius <= t {
            return None;
        }
        // The round is tangent to the side and to the face below, its axis its radius inside
        // both.
        let deep = |(o, n): Plane| (n.dot(o - c.frame().origin()) - radius).abs() <= tol;
        if !deep(side) {
            return None;
        }
        g.uses().map(Use::edge).find_map(|e| {
            line(e)?;
            let p = across(body, e, g.id())?;
            let h = under(p)?;
            deep(outward_plane(p)?).then(|| Foot {
                below: p.id(),
                h,
                round: Some((g.id(), radius)),
            })
        })
    })
}

/// A straight edge's unit direction.
fn line_dir(e: Edge<'_>) -> Option<Vec3> {
    let (a, b) = line(e)?;
    Some((b - a).normalized()?.as_vec())
}

/// The feet under the floor `floor` along its sides where at least one is reached by the floor
/// moved in by `t`: every one over the same face. `None` where no strip closes.
fn feet(body: &Brep, floor: Face<'_>, opened: &BTreeSet<FaceId>, t: f64) -> Option<Vec<Foot>> {
    let zone = body.resolution().zone().mm();
    let f = outward_plane(floor)?;
    let feet: Vec<Foot> = floor
        .uses()
        .map(Use::edge)
        .filter_map(|e| {
            let r = across(body, e, floor.id())?;
            square(outward_plane(r)?.1, f.1).then_some(())?;
            foot(body, r, e, f, opened, t)
        })
        .collect();
    let below = feet.first()?.below;
    let lands = |x: &Foot| x.h - t <= x.round.map_or(t, |(_, r)| r) + zone;
    (feet.iter().all(|x| x.below == below) && feet.iter().any(lands)).then_some(feet)
}

/// The features of `body` whose floor, moved in by the wall `t > 0` with the faces `opened`
/// open, lands on the face below or passes it (module docs). Empty where there is none, or
/// where a floor lands and anything about its feature is not of the kind read here: the
/// ordinary route runs.
pub(crate) fn landed(body: &Brep, opened: &BTreeSet<FaceId>, t: f64, cx: &Cx<'_>) -> Vec<Landed> {
    // perf: the floors are read first, in closed form, each side's edges once per floor edge
    // on it; the features' convexity is asked only where a strip closes.
    let floors: Vec<(FaceId, Vec<Foot>)> = body
        .faces()
        .filter(|f| !opened.contains(&f.id()))
        .filter_map(|f| Some((f.id(), feet(body, f, opened, t)?)))
        .collect();
    if floors.is_empty() {
        return Vec::new();
    }
    let Some(found) = features::pockets(body, cx) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for feature in found {
        let mut own = floors.iter().filter(|(f, _)| feature.faces().contains(f));
        let (Some((floor, feet)), None) = (own.next(), own.next()) else {
            continue;
        };
        if let Some(l) = owned(body, feature, *floor, feet, opened, t) {
            out.push(l);
        }
    }
    out
}

/// `feature` with the floor `floor` over `feet` as a landed feature, where it is of the kind
/// read and owns the event (module docs).
fn owned(
    body: &Brep,
    feature: Feature,
    floor: FaceId,
    feet: &[Foot],
    opened: &BTreeSet<FaceId>,
    t: f64,
) -> Option<Landed> {
    let tol = body.resolution().xsect().mm();
    if feature.faces().iter().any(|f| opened.contains(f)) {
        return None;
    }
    let mut walls = Vec::new();
    let mut sides = BTreeSet::new();
    for &f in feature.faces() {
        let face = body.face(f)?;
        walls.push(outward_plane(face)?);
        for e in face.uses().map(Use::edge) {
            line(e)?;
            sides.extend(e.fins().map(|x| x.face));
        }
    }
    sides.retain(|s| !feature.faces().contains(s));
    let mut planes = walls.clone();
    for &s in &sides {
        planes.push(outward_plane(body.face(s)?)?);
    }
    let straight = walls
        .iter()
        .all(|&(_, a)| planes.iter().all(|&(_, b)| parallel(a, b) || square(a, b)));
    // No part of the feature lies behind one of its own faces, so each bounds it.
    let bounded = walls.iter().all(|&(o, n)| {
        feature.faces().iter().all(|&f| {
            body.face(f)
                .and_then(|f| extent(f, n))
                .is_some_and(|(lo, _)| lo >= n.dot(o.to_vec()) - tol)
        })
    });
    let up = outward_plane(body.face(floor)?)?.1;
    let one_floor = walls.iter().filter(|(_, n)| n.dot(up) > 0.5).count() == 1;
    if !(straight && bounded && one_floor) {
        return None;
    }
    let mut meets = sides;
    for x in feet {
        meets.insert(x.below);
        meets.extend(x.round.map(|(f, _)| f));
    }
    let l = Landed {
        feature,
        walls,
        meets,
    };
    l.apart(body, 2.0 * t).then_some(l)
}

/// The cavity of `body`'s inward shell by `thickness` (negative), open through `opened`, where
/// a feature's floor lands ([`landed`]); `None` where none does, or where the split of the
/// landed features declines (`features::cavity_less`).
///
/// # Errors
///
/// [`OffsetError::WallsTouch`] where the body with the landed features filled is pinched
/// elsewhere; a stop, an exhausted budget and a defect from any step.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Landing, OffsetError> {
    let found = landed(body, opened, -thickness.mm(), cx);
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    if found.is_empty() {
        return Ok(Landing::None);
    }
    Ok(
        match features::cavity_less(body, opened, thickness, &found, cx)? {
            Some(done) => Landing::Built(Box::new(done)),
            None => Landing::Declined,
        },
    )
}

/// What [`cavity`] makes of a body.
pub(crate) enum Landing {
    /// No feature lands: the ordinary route.
    None,
    /// The cavity.
    Built(Box<Done<Offset>>),
    /// A feature lands and a step of its split refused: the ordinary route runs, and owes
    /// `ScxRetry` for what it builds.
    Declined,
}
