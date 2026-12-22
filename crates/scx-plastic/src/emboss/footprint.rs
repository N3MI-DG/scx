// Written for solidcorex. Apache-2.0.
//! What of a profile lands on a cylinder's wall or a flat face (PF6541, PF6657).
//!
//! On a cylinder the prism of a profile stands square to the wall at the profile's centroid, so it meets the
//! wall in the profile's shape seen along the wall's radius there: a point `s` across and `h` along
//! the axis from the centroid lands `sqrt(r^2 - s^2)` out from the axis plane. [`Placed`] is that
//! one frame, for the prism and for every reading of the fit. On a flat face the prism runs along the
//! sketch's normal, so everything is read in the sketch's own axes, seen along that normal.
//!
//! [`cover`] says how much of the profile the wall is under. The wall's faces together end only at
//! the edges one of them has and no other shares ([`rims`]: a seam, or an edge between two faces of
//! the wall, is inside it), so the profile, being connected, lies on the wall exactly when none of
//! those edges runs into it and one point of it is on the wall. An opening under the profile has
//! its edges in it; one under a hole of the profile has none. Edges are read as chords with a proved
//! bound on how far the curve leaves each, halved until each piece is proved off the profile, proved
//! into it no deeper than two resolutions, or shown inside it. What is not decided is an error
//! ([`Unread`]), never an answer.
//!
//! The edges that meet at their ends make the wall's outlines. Those round an opening of the wall
//! run clockwise about it seen from outside, and close without going round the axis; the others are
//! where the wall ends.

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Place, Region, Segment};
use scx_surface::Surface;

use super::wrap::{reach, segments};

/// Why a profile's fit was not read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Unread {
    /// The work ran out, was stopped, or a query of the body failed.
    Query(BodyqError),
    /// A curve with no bound on how far it bends, one the numbers cannot split further, or an
    /// outline whose sense does not show.
    Unsettled,
}

impl<E: Into<BodyqError>> From<E> for Unread {
    fn from(e: E) -> Self {
        Self::Query(e.into())
    }
}

/// The most pieces each edge of an outline is read in to tell which way the outline runs.
const FINEST: u32 = 1 << 14;

/// The wall a profile is laid on.
#[derive(Debug, Clone, Copy)]
pub(super) enum Shape {
    /// A cylinder of this radius about [`Placed::axis`].
    Round {
        /// The radius.
        radius: f64,
    },
    /// The plane through a point, by its face's normal.
    Flat {
        /// The point.
        at: Point3,
        /// The normal.
        normal: Vec3,
    },
}

/// Where a profile is laid on a wall: its centroid on the wall, and the sketch's axes turned onto
/// the wall's. The prism is made in this frame, so the fit is read in it too.
#[derive(Debug, Clone, Copy)]
pub(super) struct Placed {
    /// The profile's centroid, on the sketch.
    pub centre: Point2,
    /// The sketch's x runs along the axis (its y across), rather than across it.
    pub along_axis: bool,
    /// The sign of the sketch's axial direction along the wall's axis.
    pub sign: f64,
    /// The point of the axis level with the centroid; on a flat face, the centroid on the sketch.
    pub foot: Point3,
    /// The wall's axis; on a flat face, the sketch's y.
    pub axis: Vec3,
    /// Square to the axis, through the centroid; on a flat face, the sketch's normal.
    pub radial: Vec3,
    /// Across the wall at the centroid, square to both.
    pub tangent: Vec3,
    /// What the wall is.
    pub shape: Shape,
}

impl Placed {
    /// The sketch directions across the wall and along its axis.
    fn directions(&self) -> (Vec2, Vec2) {
        let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        if self.along_axis {
            (y, x * self.sign)
        } else {
            (x, y * self.sign)
        }
    }

    /// The sketch point `s` across and `h` along from the centroid.
    fn sketch(&self, p: Point2) -> Point2 {
        let (across, along) = self.directions();
        self.centre + across * p.x + along * p.y
    }

    /// How far a sketch point is across the wall and along its axis from the centroid.
    pub(super) fn local(&self, p: Point2) -> Point2 {
        let (across, along) = self.directions();
        let d = p - self.centre;
        Point2::new(d.dot(across), d.dot(along))
    }

    /// A profile's box in [`Placed::local`]'s coordinates, which holds it.
    pub(super) fn extent(&self, region: &Region) -> (Point2, Point2) {
        let (across, along) = self.directions();
        let c = self.centre - Point2::ORIGIN;
        let over = |d: Vec2| {
            region
                .outer()
                .segments()
                .iter()
                .map(|s| reach(s, d))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), (a, b)| {
                    (l.min(a - c.dot(d)), h.max(b - c.dot(d)))
                })
        };
        let ((s0, s1), (h0, h1)) = (over(across), over(along));
        (Point2::new(s0, h0), Point2::new(s1, h1))
    }

    /// A point of space: across and along from the centroid, and out from the axis. A flat face is
    /// all on the prism's near side.
    fn read(&self, p: Point3) -> (Point2, f64) {
        let w = p - self.foot;
        let out = match self.shape {
            Shape::Round { .. } => w.dot(self.radial),
            Shape::Flat { .. } => 1.0,
        };
        (Point2::new(w.dot(self.tangent), w.dot(self.axis)), out)
    }

    /// The point of the wall under a point across and along from the centroid.
    fn on_wall(&self, q: Point2) -> Point3 {
        let p = self.foot + self.tangent * q.x + self.axis * q.y;
        match self.shape {
            Shape::Round { radius } => {
                p + self.radial * (radius * radius - q.x * q.x).max(0.0).sqrt()
            }
            Shape::Flat { at, normal } => {
                p + self.radial * ((at - p).dot(normal) / self.radial.dot(normal))
            }
        }
    }
}

/// A piece of a curve: its chord, and how far the curve is from it at most.
#[derive(Debug, Clone, Copy)]
struct Chord {
    a: Point2,
    b: Point2,
    off: f64,
}

/// `|v . d|` at most, over a box of vectors.
fn along2(v: Vec2<Ivl>, d: Vec2) -> f64 {
    (v.x * Ivl::new(d.x, d.x) + v.y * Ivl::new(d.y, d.y)).mag()
}

fn along3(v: Vec3<Ivl>, d: Vec3) -> f64 {
    (v.x * Ivl::new(d.x, d.x) + v.y * Ivl::new(d.y, d.y) + v.z * Ivl::new(d.z, d.z)).mag()
}

/// A profile's whole boundary, holes too, as chords within a quarter of `tol` of it, in
/// [`Placed::local`]'s coordinates. One unit of `budget` a piece.
///
/// # Errors
///
/// [`Unread::Query`] when `budget` runs out or `stop` is set; [`Unread::Unsettled`] for a segment
/// with no curve or no bound.
fn boundary(
    region: &Region,
    laid: &Placed,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Chord>, Unread> {
    let mut out = Vec::new();
    for seg in segments(region) {
        budget.charge(1)?;
        stop.check()?;
        if let Segment::Line { start, end } = *seg {
            out.push(Chord {
                a: laid.local(start),
                b: laid.local(end),
                off: 0.0,
            });
            continue;
        }
        let (curve, over) = seg.to_curve().map_err(|_| Unread::Unsettled)?;
        let mut open = vec![(over.min(), over.max())];
        while let Some((lo, hi)) = open.pop() {
            budget.charge(1)?;
            stop.check()?;
            let bend = curve.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d[1];
            // a curve leaves its chord by at most the parameter's square over 8 by its bend
            let k = 0.125 * (hi - lo) * (hi - lo);
            let off = fmath::hypot(
                k * along2(bend, Vec2::new(1.0, 0.0)),
                k * along2(bend, Vec2::new(0.0, 1.0)),
            );
            let mid = 0.5 * (lo + hi);
            if off <= 0.25 * tol {
                out.push(Chord {
                    a: laid.local(curve.point(lo)),
                    b: laid.local(curve.point(hi)),
                    off,
                });
            } else if off.is_nan() || mid <= lo || mid >= hi {
                return Err(Unread::Unsettled);
            } else {
                open.extend([(mid, hi), (lo, mid)]);
            }
        }
    }
    Ok(out)
}

fn to_chord(p: Point2, c: &Chord) -> f64 {
    let (d, w) = (c.b - c.a, p - c.a);
    let len2 = d.dot(d);
    let t = if len2 > 0.0 {
        (w.dot(d) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (w - d * t).length()
}

/// The distance between two chords; 0 where they cross.
fn between(p: &Chord, q: &Chord) -> f64 {
    let side = |c: &Chord, x: Point2| (c.b - c.a).cross(x - c.a);
    let split = |c: &Chord, o: &Chord| side(c, o.a) * side(c, o.b) <= 0.0;
    let ends = to_chord(p.a, q)
        .min(to_chord(p.b, q))
        .min(to_chord(q.a, p))
        .min(to_chord(q.b, p));
    // two chords in one line, apart, split each other too: their ends tell the distance
    let (d, e) = (p.b - p.a, q.b - q.a);
    if split(p, q) && split(q, p) && d.cross(e) != 0.0 {
        0.0
    } else {
        ends
    }
}

/// How much of a profile the wall is under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Cover {
    /// All of it, but for the tolerance at its rims.
    Whole,
    /// Part of it: the edges of openings in the wall run into it, and nothing else ends the wall
    /// there.
    Opened,
    /// None of it, or the wall ends under it.
    Off,
}

/// An edge that bounds the wall's faces taken together, as the one face it bounds runs along it.
struct Rim<'a> {
    curve: &'a Curve,
    over: (f64, f64),
    ends: [VertexId; 2],
    /// The edge's recorded accuracy (mm).
    own: f64,
    /// 1 where the wall is on the left of the edge's direction, seen from outside the cylinder or
    /// from the head of the flat face's normal; -1 where it is on the right.
    left: f64,
}

/// The edges only one of the wall's faces has, and has once.
fn rims<'a>(body: &'a Brep, wall: &[FaceId]) -> Result<Vec<Rim<'a>>, Unread> {
    let mut uses: BTreeMap<EdgeId, (usize, f64)> = BTreeMap::new();
    for &f in wall {
        let face = body.face(f).ok_or(Unread::Unsettled)?;
        // a face lies to the left of its loops about its surface's normal
        let outward = match face.surface() {
            Surface::Cylinder(c) => c.sense().sign(),
            Surface::Plane(_) => 1.0,
            _ => return Err(Unread::Unsettled),
        };
        for u in face.uses() {
            let left = match u.record().sense {
                Sense::Forward => outward,
                Sense::Reversed => -outward,
            };
            uses.entry(u.record().edge).or_insert((0, left)).0 += 1;
        }
    }
    uses.into_iter()
        .filter(|&(_, (n, _))| n == 1)
        .map(|(id, (_, left))| {
            let edge = body.edge(id).ok_or(Unread::Unsettled)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(Unread::Unsettled);
            };
            Ok(Rim {
                curve,
                over: (interval.min(), interval.max()),
                ends: edge.ends(),
                own: edge.accuracy().map_or(0.0, |r| r.acc.length().mm()),
                left,
            })
        })
        .collect()
}

/// A profile as the edges of the wall are read against it.
struct Under<'a> {
    region: &'a Region,
    laid: &'a Placed,
    boundary: &'a [Chord],
    /// The profile's box.
    lo: Point2,
    hi: Point2,
}

impl Under<'_> {
    fn place(&self, q: Point2) -> Result<Place, Unread> {
        self.region
            .classify(self.laid.sketch(q))
            .map_err(|_| Unread::Unsettled)
    }

    /// Whether an edge runs into the profile, deeper than twice `tol`. Each turn is one unit of
    /// work and one more for every 64 chords read.
    fn entered(
        &self,
        rim: &Rim<'_>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Unread> {
        // a piece of the edge and the chords of the boundary not yet proved more than `tol` off it
        let all: Vec<&Chord> = self.boundary.iter().collect();
        let mut open = vec![(rim.over, all)];
        while let Some(((lo, hi), near)) = open.pop() {
            budget.charge(1 + near.len() as u64 / 64)?;
            stop.check()?;
            let mid = 0.5 * (lo + hi);
            let split = |open: &mut Vec<_>, near: Vec<_>| {
                if mid <= lo || mid >= hi {
                    return Err(Unread::Unsettled);
                }
                open.push(((mid, hi), near.clone()));
                open.push(((lo, mid), near));
                Ok(())
            };
            let ((a, xa), (b, xb)) = (
                self.laid.read(rim.curve.point(lo)),
                self.laid.read(rim.curve.point(hi)),
            );
            let bend = rim.curve.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d[1];
            let k = 0.125 * (hi - lo) * (hi - lo);
            let [es, eh, ex] =
                [self.laid.tangent, self.laid.axis, self.laid.radial].map(|d| k * along3(bend, d));
            if !(es.is_finite() && eh.is_finite() && ex.is_finite()) {
                split(&mut open, near)?;
                continue;
            }
            // on a cylinder's far side: the prism does not reach it
            let round = matches!(self.laid.shape, Shape::Round { .. });
            if round && xa.max(xb) + ex < 0.0 {
                continue;
            }
            // into the profile's box, from one side of it, no deeper than the tolerance
            let into =
                |a: f64, b: f64, e: f64, l: f64, h: f64| (a.max(b) + e - l).min(h - a.min(b) + e);
            if into(a.x, b.x, es, self.lo.x, self.hi.x) <= tol
                || into(a.y, b.y, eh, self.lo.y, self.hi.y) <= tol
            {
                continue;
            }
            let chord = Chord {
                a,
                b,
                off: fmath::hypot(es, eh),
            };
            let near: Vec<&Chord> = near
                .into_iter()
                .filter(|c| between(&chord, c) <= c.off + chord.off + tol)
                .collect();
            // along one chord of the boundary, all of it
            if near
                .iter()
                .any(|c| to_chord(a, c).max(to_chord(b, c)) + c.off + chord.off <= 2.0 * tol)
            {
                continue;
            }
            let (m, xm) = self.laid.read(rim.curve.point(mid));
            if near.iter().all(|c| to_chord(m, c) - c.off > tol) {
                match self.place(m)? {
                    Place::Inside if xm > 0.0 => return Ok(true),
                    // none of the boundary is near the piece: all of it is where its middle is
                    Place::Outside if near.is_empty() => continue,
                    _ => {}
                }
            }
            split(&mut open, near)?;
        }
        Ok(false)
    }

    /// A point of the profile further than `clear` from its boundary.
    fn inner_point(&self, clear: f64) -> Option<Point2> {
        let size = (self.hi - self.lo).length();
        [0.25, 0.06, 0.015, 0.004, 0.001, 2e-4, 5e-5]
            .iter()
            .find_map(|k| {
                self.boundary.iter().find_map(|c| {
                    let n = (c.b - c.a).perp().normalized()?;
                    let m = c.a + (c.b - c.a) * 0.5;
                    [size * k, -size * k].into_iter().find_map(|t| {
                        let q = m + Vec2::from(n) * t;
                        (self.place(q) == Ok(Place::Inside)
                            && self.boundary.iter().all(|c| to_chord(q, c) - c.off > clear))
                        .then_some(q)
                    })
                })
            })
    }
}

/// Which outline of the wall each rim is in: the rims that meet at their ends share a number.
fn outlines(rims: &[Rim<'_>]) -> Vec<usize> {
    let mut of: Vec<usize> = (0..rims.len()).collect();
    let mut at: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, r) in rims.iter().enumerate() {
        for v in r.ends {
            let (Some(&here), Some(&there)) = (of.get(i), of.get(*at.entry(v).or_insert(i))) else {
                continue;
            };
            if here != there {
                for o in &mut of {
                    if *o == here {
                        *o = there;
                    }
                }
            }
        }
    }
    of
}

/// Whether an outline of the wall is round an opening in it: it closes without going round the
/// axis, and the area it bounds, unrolled, with the wall on its left, is below 0. An opening that
/// touches the wall's end is in one outline with it, and is not one. On a flat face the area is the
/// one seen along the sketch's normal, and the distance across stands for the angle.
///
/// The area is the integral of `-h` over the angle, read piece by piece at the height of the
/// piece's ends' middle. The height leaves that by at most half the piece's length by its speed, so
/// a piece is wrong by at most that by the angle it can turn; the pieces are halved until the sum
/// shows its sign.
fn is_opening(
    outline: &[&Rim<'_>],
    laid: &Placed,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Unread> {
    let start = outline
        .first()
        .map_or(0.0, |r| laid.read(r.curve.point(r.over.0)).0.y);
    // the frame's across may run either way round the axis
    let front = match laid.shape {
        Shape::Round { .. } => laid.radial,
        Shape::Flat { normal, .. } => normal,
    };
    let hand = laid.tangent.cross(laid.axis).dot(front).signum();
    let mut pieces = 8_u32;
    while pieces <= FINEST {
        let (mut turned, mut area, mut wrong, mut short) = (0.0, 0.0, 0.0, true);
        for rim in outline {
            let (lo, hi) = rim.over;
            let step = (hi - lo) / f64::from(pieces);
            let at = |k: u32| {
                let (p, out) = laid.read(rim.curve.point(if k == pieces {
                    hi
                } else {
                    lo + step * f64::from(k)
                }));
                let turn = match laid.shape {
                    Shape::Round { .. } => fmath::atan2(p.x, out),
                    Shape::Flat { .. } => p.x,
                };
                (turn, p.y - start)
            };
            let mut from = at(0);
            for k in 0..pieces {
                budget.charge(1)?;
                stop.check()?;
                let to = at(k + 1);
                let (l, h) = (lo + step * f64::from(k), lo + step * f64::from(k + 1));
                let speed = rim
                    .curve
                    .enclose_derivs_over::<2>(Ivl::new(l.min(h), h.max(l)))
                    .d[0];
                let up = along3(speed, laid.axis) * step;
                let across = along3(speed, laid.tangent);
                let turn = to.0 - from.0;
                let (round, turn) = match laid.shape {
                    Shape::Round { radius } => (
                        fmath::hypot(across, along3(speed, laid.radial)) * step / radius,
                        turn - TAU * (turn / TAU).round(),
                    ),
                    Shape::Flat { .. } => (across * step, turn),
                };
                if matches!(laid.shape, Shape::Round { .. }) {
                    // below a radian, so the angle between the ends is not taken the wrong way
                    // round
                    short &= round < 1.0;
                    turned += rim.left * turn;
                }
                area -= hand * rim.left * 0.5 * (from.1 + to.1) * turn;
                wrong += 0.5 * up * round;
                from = to;
            }
        }
        if short {
            if turned.abs() > PI {
                return Ok(false);
            }
            // a hundredth for the wall's own accuracy about its cylinder
            if area.abs() > 1.01 * wrong {
                return Ok(area < 0.0);
            }
        }
        pieces *= 2;
    }
    Err(Unread::Unsettled)
}

/// What a profile is asked of its wall.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ask {
    /// How far across the wall a profile may reach (mm).
    pub widest: f64,
    /// Only the whole profile will do: an opening is not told from the wall's end, and
    /// [`Cover::Opened`] is not an answer.
    pub whole: bool,
    /// The resolution (mm).
    pub tol: f64,
}

/// How much of a profile laid as `laid` the wall, its faces taken together, is under, but for the
/// resolution and the edges' own accuracy at its rims.
///
/// # Errors
///
/// [`Unread::Query`] when `budget` runs out, `stop` is set or a query of a face fails;
/// [`Unread::Unsettled`] where a curve is missing or does not show its place.
pub(super) fn cover(
    body: &Brep,
    wall: &[FaceId],
    region: &Region,
    laid: &Placed,
    ask: &Ask,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cover, Unread> {
    let tol = ask.tol;
    let boundary = boundary(region, laid, tol, budget, stop)?;
    // a point of the profile is known to be that far out
    let reach = boundary
        .iter()
        .fold(0.0_f64, |m, c| m.max(c.a.x.abs()).max(c.b.x.abs()));
    if reach > ask.widest + tol {
        return Ok(Cover::Off);
    }
    let (lo, hi) = laid.extent(region);
    let under = Under {
        region,
        laid,
        boundary: &boundary,
        lo,
        hi,
    };
    let rims = rims(body, wall)?;
    let mut entered = Vec::new();
    for (i, rim) in rims.iter().enumerate() {
        if under.entered(rim, tol + rim.own, budget, stop)? {
            if ask.whole {
                return Ok(Cover::Off);
            }
            entered.push(i);
        }
    }
    if !entered.is_empty() {
        let of = outlines(&rims);
        let mut asked: Vec<usize> = entered.iter().filter_map(|&i| of.get(i).copied()).collect();
        asked.sort_unstable();
        asked.dedup();
        for o in asked {
            let outline: Vec<&Rim<'_>> = rims
                .iter()
                .zip(&of)
                .filter(|&(_, &n)| n == o)
                .map(|(r, _)| r)
                .collect();
            if !is_opening(&outline, laid, budget, stop)? {
                return Ok(Cover::Off);
            }
        }
        return Ok(Cover::Opened);
    }
    let q = under.inner_point(4.0 * tol).ok_or(Unread::Unsettled)?;
    for &f in wall {
        if scx_bodyq::face_contains(body, f, laid.on_wall(q), budget, stop)? {
            return Ok(Cover::Whole);
        }
    }
    Ok(Cover::Off)
}
