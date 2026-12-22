// Written for solidcorex. Apache-2.0.
//! Where a convex round's ball touches the side it rolls on, along a pair edge (rows `PF6609`,
//! `PF6656`; [`super::saddle::rolled`]).
//!
//! At a corner of one convex and two concave rounds the convex round is built first and
//! takes the start of each pair edge. It takes a pair edge up to where its ball, centred `r`
//! under the pair edge's own side (`own`), touches the convex edge's other side (`other`):
//! there the centre's distance to `other` is `r`. This module finds that contact on the pair
//! edge's run and proves what lies either side of it. Whether the corner is built in two
//! passes rests on it, and the two routes give different solids, so nothing is concluded from
//! the stations read alone.
//!
//! **Between two stations.** The centre `c = p - r n` moves no further than the edge does, plus
//! `r` times the turn of `own`'s normal ([`Travel`]: the derivative's enclosure over the
//! piece, and the cone of the normals over the pcurve's box). The distance to a surface changes
//! no faster than the point it is read from moves. So over a piece whose ends read `d0` and
//! `d1` and over which the centre's path is at most `m`, the distance stays within
//! `(d0 + d1 +- m) / 2`. A piece on which that settles the distance against `r` is done; any
//! other is halved, by its parameter, until its *length* is under an eighth of the
//! resolution, whatever the parameter's speed.
//!
//! **The branch.** A foot is the nearest over the whole surface, which on a curved side need not
//! be the one the ball rolls on from the corner. Along a piece on one branch the foot moves with
//! the centre, faster only by the side's curvature (`1 / (1 - d k)`); a piece whose ends' feet
//! are further apart is not settled as short of the contact, and is halved. A foot on
//! the surface's own border, off the normal there, is no contact.
//!
//! **What is answered.** [`Contact::At`]: every piece before the bracket is proved short of
//! the contact, the piece after it proved past. [`Contact::Never`]: the whole run is proved
//! short, so the round has no room. [`Contact::Unresolved`]: neither, with the place. The
//! three are kept apart: only the second is a lack of room.
//!
//! Work: one foot a station (a search on a NURBS side, started from the last foot), about 20
//! to 60 stations a run between flat sides, at most [`PIECES`].

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::norm3_upper;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use crate::InsertError;
use scx_num::budget::Stopped;

/// A piece no longer than this share of the resolution is not halved again.
const FINEST: f64 = 0.125;

/// The longest bracket of a contact, in resolutions: half the room a run is asked to keep
/// past it ([`super::saddle::ROOM`]). A crossing so shallow that its bracket is longer is not
/// resolved.
const BRACKET: f64 = 5.0;

/// The most pieces read along one run: a ball that stays within the resolution of touching
/// over a length is given up as unresolved, not followed.
const PIECES: usize = 4096;

/// The rounding allowed on a distance, as a share of the lengths it is made from: ten times the
/// gap a NURBS foot is searched to (`1e-12` of its net, [`Surface::invert`]).
const ROUNDING: f64 = 1e-11;

/// A place on a run: the link, and the fraction along it from the run's start.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub(crate) struct Place {
    pub(crate) link: usize,
    pub(crate) at: f64,
}

/// A place and its point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Station {
    pub(crate) place: Place,
    pub(crate) point: Point3,
}

/// Where the ball first touches the other side along a run (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Contact {
    /// Between two stations: short of it before the first, past it after the second.
    At { before: Station, past: Station },
    /// Nowhere on the run.
    Never,
    /// Not settled, about this point.
    Unresolved(Point3),
}

/// What is left of a run past a contact ([`kept`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Kept {
    /// The ball stays clear of the other side; the piece is at least this long.
    Clear(f64),
    /// The ball is not proved to stay clear about this point: the round may come back to the
    /// pair edge there and take a second piece of it.
    Returns(Point3),
}

/// The ball at one station.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Reading {
    /// The pair edge's point.
    pub(super) point: Point3,
    /// The centre's distance to the other side's surface.
    pub(super) distance: f64,
    /// Whether the centre lies under the other side (in the material).
    pub(super) under: bool,
    /// Whether the foot is a contact: inside the surface's domain, or on the normal at its
    /// border.
    pub(super) square: bool,
    /// The foot.
    pub(super) foot: Point3,
    /// How much faster than the centre the foot may move here (at least 1).
    pub(super) rate: f64,
    /// The size of the lengths the reading is made from.
    pub(super) scale: f64,
}

/// How far the ball moves over a piece, at most.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Travel {
    /// The pair edge's length.
    pub(super) edge: f64,
    /// The centre's path.
    pub(super) centre: f64,
}

/// A run the ball is rolled along. Fractions run from the corner.
pub(super) trait Track {
    /// How many links it has.
    fn links(&self) -> usize;

    /// The ball at `place`; `None` where a side has no normal.
    fn read(
        &mut self,
        place: Place,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reading>, InsertError>;

    /// How far the ball moves over `[a, b]` of a link; `None` where that has no bound.
    fn travel(&self, link: usize, a: f64, b: f64) -> Option<Travel>;
}

/// What a piece's ends and travel prove of the ball over it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    /// It has not reached the contact anywhere on the piece.
    Short,
    /// It is past the contact all along the piece: under the other side, touching nowhere.
    Past,
    /// Neither is proved.
    Open,
}

/// `r` against the distances over a piece from `a` to `b` whose centre moves `moved` at most.
fn judge(a: &Reading, b: &Reading, moved: f64, r: f64, tol: f64) -> Verdict {
    let slack = ROUNDING * (r + a.scale.max(b.scale));
    let (least, most) = (
        0.5 * (a.distance + b.distance - moved) - slack,
        0.5 * (a.distance + b.distance + moved) + slack,
    );
    if a.under && b.under && least > r {
        return Verdict::Past;
    }
    // one branch: the feet are no further apart than the centre's move carries one foot
    let one = (a.foot - b.foot).length() <= 2.0 * moved * a.rate.max(b.rate) + BRACKET * tol;
    // over the other side all along (a sharp wedge's start), the ball has not come under it
    let over = !a.under && !b.under && a.square && b.square && least > 0.0;
    if one && (most < r || over) {
        Verdict::Short
    } else {
        Verdict::Open
    }
}

/// Pieces of a run in order, halved on demand: the walk [`first`] and [`kept`] share.
struct Walk<'a, T: Track> {
    track: &'a mut T,
    r: f64,
    tol: f64,
    /// The pieces not walked yet, the next one last.
    left: Vec<(usize, f64, f64)>,
    /// The last station read.
    last: Option<(Place, Reading)>,
    walked: usize,
}

/// One step of a [`Walk`].
enum Step {
    /// A piece settled, or too short to halve ([`Verdict::Open`]): its ends, whether the
    /// first one's foot is square, and its length.
    Piece(Verdict, [Station; 2], bool, f64),
    /// Given up at this point: a side with no normal, or too many pieces.
    Lost(Point3),
    /// The run's end.
    End,
}

impl<'a, T: Track> Walk<'a, T> {
    /// Over the run from `from` to `until` (the run's end where `None`).
    fn new(track: &'a mut T, r: f64, tol: f64, from: Place, until: Option<Place>) -> Self {
        let mut left: Vec<(usize, f64, f64)> = (from.link..track.links())
            .map(|i| (i, if i == from.link { from.at } else { 0.0 }, 1.0))
            .collect();
        if let Some(end) = until {
            left.retain(|x| x.0 <= end.link);
            if let Some(x) = left.last_mut().filter(|x| x.0 == end.link) {
                x.2 = end.at;
            }
        }
        left.retain(|x| x.1 < x.2);
        left.reverse();
        Self {
            track,
            r,
            tol,
            left,
            last: None,
            walked: 0,
        }
    }

    fn at(
        &mut self,
        place: Place,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reading>, InsertError> {
        if let Some((p, x)) = self.last
            && p == place
        {
            return Ok(Some(x));
        }
        self.track.read(place, budget, stop)
    }

    fn next(
        &mut self,
        lost_at: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Step, InsertError> {
        while let Some((link, a, b)) = self.left.pop() {
            stop.check().map_err(|_| Stopped)?;
            budget.charge(1)?;
            self.walked += 1;
            let ends = [Place { link, at: a }, Place { link, at: b }];
            let Some(x) = self.at(ends[0], budget, stop)? else {
                return Ok(Step::Lost(lost_at));
            };
            if self.walked > PIECES {
                return Ok(Step::Lost(x.point));
            }
            self.last = Some((ends[0], x));
            let Some(y) = self.at(ends[1], budget, stop)? else {
                return Ok(Step::Lost(x.point));
            };
            let travel = self.track.travel(link, a, b);
            let verdict =
                travel.map_or(Verdict::Open, |t| judge(&x, &y, t.centre, self.r, self.tol));
            let mid = 0.5 * (a + b);
            let fine = travel.is_some_and(|t| t.edge <= FINEST * self.tol);
            if verdict == Verdict::Open && !fine {
                if !(a < mid && mid < b) {
                    // the parameter's own floor, on a piece still too long
                    return Ok(Step::Lost(x.point));
                }
                self.left.push((link, mid, b));
                self.left.push((link, a, mid));
                continue;
            }
            self.last = Some((ends[1], y));
            let station = |place, x: &Reading| Station {
                place,
                point: x.point,
            };
            return Ok(Step::Piece(
                verdict,
                [station(ends[0], &x), station(ends[1], &y)],
                x.square,
                travel.map_or(0.0, |t| t.edge),
            ));
        }
        Ok(Step::End)
    }
}

/// Where a ball of radius `r` first touches the other side along `track`, from its start at
/// `start` (module docs).
///
/// # Errors
///
/// A spent budget or a stop; [`InsertError::Full`] where a foot's search fails inside.
pub(super) fn first<T: Track>(
    track: &mut T,
    start: Point3,
    r: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Contact, InsertError> {
    let from = Place { link: 0, at: 0.0 };
    let mut walk = Walk::new(track, r, tol, from, None);
    // the pieces not settled in a row: the first one's start, and their length
    let mut open: Option<(Station, f64)> = None;
    let mut here = start;
    loop {
        let (verdict, [a, b], square, length) = match walk.next(here, budget, stop)? {
            Step::Piece(v, s, x, l) => (v, s, x, l),
            Step::Lost(p) => return Ok(Contact::Unresolved(p)),
            // a contact at the run's very end leaves nothing of it
            Step::End => return Ok(Contact::Never),
        };
        here = b.point;
        match (verdict, open) {
            (Verdict::Short, None) => {}
            // it came within the resolution of touching and went back
            (Verdict::Short, Some((s, _))) => return Ok(Contact::Unresolved(s.point)),
            (Verdict::Past, _) => {
                return Ok(if square {
                    Contact::At {
                        before: open.map_or(a, |(s, _)| s),
                        past: a,
                    }
                } else {
                    // the ball leaves the other side over its surface's border
                    Contact::Unresolved(a.point)
                });
            }
            (Verdict::Open, _) => {
                let (s, long) = open.map_or((a, length), |(s, l)| (s, l + length));
                if long > BRACKET * tol {
                    return Ok(Contact::Unresolved(s.point));
                }
                open = Some((s, long));
            }
        }
    }
}

/// What the ball leaves of `track` from the contact's far side `from` to `until` (the run's
/// end where `None`): how long the piece is at least, by its chords, where the ball stays
/// clear of the other side all along it.
///
/// # Errors
///
/// As [`first`].
pub(super) fn kept<T: Track>(
    track: &mut T,
    from: Station,
    until: Option<Place>,
    r: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Kept, InsertError> {
    let mut walk = Walk::new(track, r, tol, from.place, until);
    let (mut long, mut here) = (0.0, from.point);
    loop {
        match walk.next(here, budget, stop)? {
            Step::Piece(Verdict::Past, [a, b], ..) => {
                long += (b.point - a.point).length();
                here = b.point;
            }
            Step::Piece(_, [a, _], ..) => return Ok(Kept::Returns(a.point)),
            Step::Lost(p) => return Ok(Kept::Returns(p)),
            Step::End => return Ok(Kept::Clear(long)),
        }
    }
}

/// One edge of a run with its image on the pair edge's own side.
struct Link<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    interval: Extent1d,
    image: &'a Curve2,
    /// Whether the run goes along the edge's curve or against it.
    along: bool,
}

/// A pair edge's run on a body: the ball rolls under `own` and is read against `other`.
pub(super) struct Rolled<'a> {
    body: &'a Brep,
    links: Vec<Link<'a>>,
    own: (FaceId, &'a Surface),
    other: (FaceId, &'a Surface),
    r: f64,
    tol: f64,
    /// The last foot, where the next search starts.
    near: Option<Point2>,
}

impl<'a> Rolled<'a> {
    /// The run `run` from the corner at `v` on `own`, against `other`; `None` where an edge has
    /// no curve or no image on `own`.
    pub(super) fn new(
        body: &'a Brep,
        run: &[EdgeId],
        v: VertexId,
        [own, other]: [FaceId; 2],
        r: f64,
    ) -> Option<Self> {
        let (own_face, other_face) = (body.face(own)?, body.face(other)?);
        let mut from = v;
        let mut links = Vec::new();
        for &e in run {
            let edge = body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let image =
                own_face
                    .uses()
                    .find(|u| u.edge().id() == e)
                    .and_then(|u| match u.geom() {
                        UseGeom::Pcurve { curve, .. } => Some(curve),
                        UseGeom::Point(_) => None,
                    })?;
            let [start, end] = edge.ends();
            let along = start == from;
            from = if along { end } else { start };
            links.push(Link {
                edge: e,
                curve,
                interval: *interval,
                image,
                along,
            });
        }
        Some(Self {
            body,
            links,
            own: (own, own_face.surface()),
            other: (other, other_face.surface()),
            r,
            tol: body.resolution().approx().mm(),
            near: None,
        })
    }

    /// `place` of the run `from` (another corner's, over the same edges) on this one; `None`
    /// where its edge is not on this run.
    pub(super) fn place_of(&self, from: &Self, place: Place) -> Option<Place> {
        let theirs = from.links.get(place.link)?;
        let link = self.links.iter().position(|l| l.edge == theirs.edge)?;
        let ours = self.links.get(link)?;
        let at = if ours.along == theirs.along {
            place.at
        } else {
            1.0 - place.at
        };
        Some(Place { link, at })
    }

    /// Whether the two runs have an edge in common.
    pub(super) fn shares(&self, with: &Self) -> bool {
        self.links
            .iter()
            .any(|l| with.links.iter().any(|m| m.edge == l.edge))
    }

    fn parameter(link: &Link<'_>, at: f64) -> f64 {
        link.interval
            .evaluate(if link.along { at } else { 1.0 - at })
    }
}

/// Whether `uv` is inside `s`'s domain, off its ends.
fn inside(s: &Surface, uv: Point2) -> bool {
    let holds = |d: ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => {
            let off = 1e-9 * (e.max() - e.min());
            e.min() + off < x && x < e.max() - off
        }
        d => d.holds(x),
    };
    let d = s.domain();
    holds(d.u, uv.x) && holds(d.v, uv.y)
}

/// `s`'s unit normal at `uv` out of the material over the face `f`.
fn outward(body: &Brep, f: FaceId, s: &Surface, uv: Point2) -> Option<Vec3> {
    let n = s.normal(uv, [Approach::Above; 2])?;
    crate::chain::outward(body, f, n.as_vec())
}

impl Track for Rolled<'_> {
    fn links(&self) -> usize {
        self.links.len()
    }

    fn read(
        &mut self,
        place: Place,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reading>, InsertError> {
        let Some(link) = self.links.get(place.link) else {
            return Ok(None);
        };
        let t = Self::parameter(link, place.at);
        let (point, uv) = (link.curve.point(t), link.image.point(t));
        let Some(n) = outward(self.body, self.own.0, self.own.1, uv) else {
            return Ok(None);
        };
        let c = point - n * self.r;
        let s = self.other.1;
        let uv = match s.invert(c, self.near, None, budget, stop) {
            Ok(x) => x.into_foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
            Err(SurfaceError::Stopped) => return Err(Stopped.into()),
            Err(_) => return Err(InsertError::Full),
        };
        self.near = Some(uv);
        let Some(n) = outward(self.body, self.other.0, s, uv) else {
            return Ok(None);
        };
        let foot = s.point(uv);
        let up = foot - c;
        let distance = up.length();
        let high = up.dot(n);
        // the foot's speed over the centre's, whichever side the surface curves to
        let rate = s
            .principal_curvatures(uv, [Approach::Above; 2])
            .map_or(1.0, |k| {
                k.iter()
                    .flat_map(|k| [1.0 - distance * k, 1.0 + distance * k])
                    .map(|x| 1.0 / x.abs())
                    .fold(1.0, f64::max)
            });
        Ok(Some(Reading {
            point,
            distance,
            under: high >= 0.0,
            square: inside(s, uv) || (up - n * high).length() <= self.tol,
            foot,
            rate,
            scale: c.to_vec().length(),
        }))
    }

    fn travel(&self, link: usize, a: f64, b: f64) -> Option<Travel> {
        let link = self.links.get(link)?;
        let (s, t) = (Self::parameter(link, a), Self::parameter(link, b));
        let (lo, hi) = (s.min(t), s.max(t));
        let [d] = link.curve.enclose_jet_over(lo, hi).d;
        let edge = norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]) * (hi - lo);
        let uv = link.image.enclose_over(lo, hi);
        let over = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)?;
        let (_, half) = self.own.1.normal_cone_over(over)?;
        // two normals in the cone are at most the chord of its whole angle apart, and the
        // path between the piece's ends and any point of it takes two such steps
        let turn = 4.0 * scx_num::fmath::sin(half.min(std::f64::consts::FRAC_PI_2));
        let centre = edge + self.r * turn;
        centre.is_finite().then_some(Travel { edge, centre })
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const TOL: f64 = 1e-5;

    /// A pair edge `curve` on the flat side `y = 0` (the material above it), against the flat
    /// side `x = side` square to it, so the ball's distance is the curve's own from the wall.
    struct Wall {
        curve: Curve,
        side: f64,
        r: f64,
        along: bool,
        read: usize,
    }

    impl Wall {
        fn t(&self, at: f64) -> f64 {
            if self.along { at } else { 1.0 - at }
        }

        fn first(&mut self) -> Contact {
            let (start, r) = (self.curve.point(self.t(0.0)), self.r);
            first(self, start, r, TOL, &mut Budget::unlimited(), &Stop::new()).unwrap()
        }

        fn kept(&mut self, from: Station, until: Option<Place>) -> Kept {
            let r = self.r;
            kept(
                self,
                from,
                until,
                r,
                TOL,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        }
    }

    impl Track for Wall {
        fn links(&self) -> usize {
            1
        }

        fn read(
            &mut self,
            place: Place,
            _: &mut Budget,
            _: &Stop,
        ) -> Result<Option<Reading>, InsertError> {
            self.read += 1;
            let point = self.curve.point(self.t(place.at));
            Ok(Some(Reading {
                point,
                distance: (point.x - self.side).abs(),
                under: true,
                square: true,
                foot: Point3::new(self.side, self.r, point.z),
                rate: 1.0,
                scale: point.to_vec().length(),
            }))
        }

        fn travel(&self, _: usize, a: f64, b: f64) -> Option<Travel> {
            let (s, t) = (self.t(a), self.t(b));
            let (lo, hi) = (s.min(t), s.max(t));
            let [d] = self.curve.enclose_jet_over(lo, hi).d;
            let edge = norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]) * (hi - lo);
            Some(Travel { edge, centre: edge })
        }
    }

    /// The quadratic spline over 128 even spans of [0, 1] with the control points `(x(t), 0, 6 t)`
    /// at its own abscissae.
    fn spline(x: impl Fn(f64) -> f64) -> Curve {
        let n = 128_u32;
        let knot = |i: u32| f64::from(i) / f64::from(n);
        let knots: Vec<f64> = [0.0, 0.0]
            .into_iter()
            .chain((0..=n).map(knot))
            .chain([1.0, 1.0])
            .collect();
        let points = knots
            .windows(4)
            .map(|k| {
                let t = 0.5 * (k[1] + k[2]);
                [x(t), 0.0, 6.0 * t]
            })
            .collect::<Vec<_>>();
        let knots = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// `x` rising to `low` by t = 0.2 and a bump over it about t = 0.3125 reaching 1.1.
    fn bulge(t: f64, low: f64) -> f64 {
        let s = (t / 0.2).min(1.0);
        let u = (t - 0.3125) / 0.022;
        low * s * s * (3.0 - 2.0 * s) + (1.105 - low) * scx_num::fmath::exp(-u * u)
    }

    /// Between two of eight even stations the pair edge bulges past the contact and comes
    /// back (t2 1222bF): every station and both ends read short, and the contact is on the
    /// bulge all the same; what is left past it is not one piece. So too where the edge
    /// reaches the contact again further on: the last crossing does not hide the first two.
    #[test]
    fn a_contact_between_stations_is_found_and_a_return_is_told() {
        for rise in [false, true] {
            let curve =
                spline(|t| bulge(t, 0.5) + if rise { 2.0 * (t - 0.6).max(0.0) } else { 0.0 });
            let x = |t: f64| curve.point(t).x;
            let stations = if rise { 5 } else { 8 };
            assert!((0..=stations).all(|i| x(f64::from(i) / 8.0) < 0.95));
            let crest = (0..=1000).map(|i| x(f64::from(i) / 1000.0));
            assert!(rise || (1.09..1.12).contains(&crest.fold(0.0, f64::max)));
            for along in [true, false] {
                if rise && !along {
                    continue;
                }
                let mut wall = Wall {
                    curve: curve.clone(),
                    side: 0.0,
                    r: 1.0,
                    along,
                    read: 0,
                };
                let Contact::At { before, past } = wall.first() else {
                    panic!("no contact, rise {rise} along {along}");
                };
                assert!(before.point.x <= 1.0 + 1e-9 && past.point.x >= 1.0 - 1e-9);
                assert!((past.point - before.point).length() <= BRACKET * TOL);
                let t = wall.t(past.place.at);
                assert!((t - 0.3125).abs() < 0.0625 && (t < 0.3125) == along, "{t}");
                let Kept::Returns(p) = wall.kept(past, None) else {
                    panic!("the return is not told, rise {rise} along {along}");
                };
                assert!((p.x - 1.0).abs() < 1e-3, "{p:?}");
            }
        }
    }

    /// An edge that comes within the resolution of the contact and goes back, or stays there,
    /// is neither a contact nor a lack of room; one that stays clearly short is a lack of room.
    #[test]
    fn a_graze_is_unresolved_and_only_a_proof_is_no_room() {
        let got = |x: &dyn Fn(f64) -> f64| {
            let mut wall = Wall {
                curve: spline(x),
                side: 0.0,
                r: 1.0,
                along: true,
                read: 0,
            };
            let got = wall.first();
            assert!(wall.read < 3 * PIECES, "{}", wall.read);
            got
        };
        let rise = |t: f64| (4.0 * t).min(1.0);
        assert!(matches!(got(&rise), Contact::Unresolved(_)));
        assert_eq!(got(&|t| 0.999 * rise(t)), Contact::Never);
        assert!(matches!(got(&|t| 1.001 * rise(t)), Contact::At { .. }));
    }

    /// The room between two corners' rounds of radius 1 on one straight edge, `2 + room` long,
    /// told alike however the edge is parametrised: evenly, or as `t^9`, whose first half is
    /// 1/512 of its length. The contacts are compared in one order along the edge and by the
    /// length between them.
    #[test]
    fn the_room_between_two_contacts_does_not_depend_on_the_parameter() {
        for power in [1_usize, 9] {
            for room in [1.3e-4, 0.8e-4, 0.3, -0.3] {
                let long = 2.0 + room;
                let mut points = vec![[0.0; 3]; power];
                points.push([long, 0.0, 0.0]);
                let knots = [vec![0.0; power + 1], vec![1.0; power + 1]].concat();
                let knots = KnotVector::new(power, knots).unwrap();
                let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
                let end = |side: f64, along: bool| Wall {
                    curve: curve.clone(),
                    side,
                    r: 1.0,
                    along,
                    read: 0,
                };
                let (mut a, mut b) = (end(0.0, true), end(long, false));
                let past = |w: &mut Wall| match w.first() {
                    Contact::At { past, .. } => past,
                    other => panic!("{other:?}"),
                };
                let (pa, pb) = (past(&mut a), past(&mut b));
                assert!((pa.point.x - 1.0).abs() < TOL, "{pa:?}");
                assert!((pb.point.x - (long - 1.0)).abs() < TOL, "{pb:?}");
                assert!(a.read < 200 && b.read < 200, "{} {}", a.read, b.read);
                let until = Place {
                    link: 0,
                    at: 1.0 - pb.place.at,
                };
                assert_eq!(until > pa.place, room > 0.0, "power {power} room {room}");
                if room > 0.0 {
                    let Kept::Clear(kept) = a.kept(pa, Some(until)) else {
                        panic!("power {power} room {room}: not clear");
                    };
                    assert!((kept - room).abs() < TOL, "{kept} for {room}");
                }
            }
        }
    }

    /// A foot that leaps to another part of the side, or lies on the side's border, is not read
    /// as the corner's: neither proves the round short of its contact or touching there.
    #[test]
    fn a_foot_on_another_branch_or_a_border_settles_nothing() {
        struct Leap {
            on: Wall,
            /// From here on the nearest foot is on another part of the side.
            leaps: f64,
            /// Whether the feet past the contact are on the side's border.
            border: bool,
        }
        impl Track for Leap {
            fn links(&self) -> usize {
                1
            }
            fn read(
                &mut self,
                place: Place,
                budget: &mut Budget,
                stop: &Stop,
            ) -> Result<Option<Reading>, InsertError> {
                let got = self.on.read(place, budget, stop)?;
                Ok(got.map(|x| {
                    if place.at >= self.leaps {
                        Reading {
                            distance: 0.5,
                            foot: Point3::new(5.0, 5.0, 5.0),
                            ..x
                        }
                    } else {
                        Reading {
                            square: !self.border || x.distance < 0.9,
                            ..x
                        }
                    }
                }))
            }
            fn travel(&self, link: usize, a: f64, b: f64) -> Option<Travel> {
                self.on.travel(link, a, b)
            }
        }
        for (leaps, border) in [(0.1, false), (2.0, true)] {
            let mut track = Leap {
                on: Wall {
                    curve: spline(|t| 2.0 * t),
                    side: 0.0,
                    r: 1.0,
                    along: true,
                    read: 0,
                },
                leaps,
                border,
            };
            let got = first(
                &mut track,
                Point3::new(0.0, 0.0, 0.0),
                1.0,
                TOL,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(
                matches!(got, Contact::Unresolved(_)),
                "leaps {leaps} border {border}: {got:?}"
            );
        }
    }

    /// On a block's square wedge the ball of radius `r` reaches `r` along each pair edge
    /// (`R cot(phi / 2)`), read alike off the block and its NURBS image, and nowhere where the
    /// edge is shorter than the radius. On the image a side ends with its face: where the
    /// ball reaches past the side's far edge the answer is open there, never a contact.
    #[test]
    fn a_ball_s_contact_is_read_alike_off_a_face_and_its_nurbs_image() {
        let doc = Document::default();
        let size = [4.0, 3.0, 2.0].map(Length::from_mm);
        let block = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let net = scx_bodyq::nurbs_twin(&block, &[]).unwrap().body;
        for (body, is_net) in [(&block, false), (&net, true)] {
            let mut read = 0;
            for e in body.edges() {
                let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                let at = |v: VertexId| body.vertex(v).unwrap().point();
                let long = (at(e.ends()[0]) - at(e.ends()[1])).length();
                for v in e.ends() {
                    // the third face at the vertex, and either face of the edge
                    let third = body
                        .edges()
                        .filter(|x| x.id() != e.id() && x.ends().contains(&v))
                        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
                        .find(|f| !fs.contains(f))
                        .unwrap();
                    for (i, &own) in fs.iter().enumerate() {
                        // how far the third side runs on under `own`
                        let deep = body
                            .edges()
                            .find(|x| {
                                let f: Vec<_> = x.fins().map(|f| f.face).collect();
                                x.ends().contains(&v) && f.contains(&third) && !f.contains(&own)
                            })
                            .map(|x| (at(x.ends()[0]) - at(x.ends()[1])).length())
                            .unwrap();
                        for r in [0.5, 2.5] {
                            let mut track =
                                Rolled::new(body, &[e.id()], v, [own, third], r).unwrap();
                            let got = first(
                                &mut track,
                                at(v),
                                r,
                                TOL,
                                &mut Budget::unlimited(),
                                &Stop::new(),
                            )
                            .unwrap();
                            let what = format!("{got:?} for {r} on {long} by {deep}, side {i}");
                            match got {
                                Contact::At { before, past } => {
                                    assert!(r < long && (r < deep || !is_net), "{what}");
                                    for p in [before, past] {
                                        assert!(((p.point - at(v)).length() - r).abs() < TOL);
                                    }
                                }
                                Contact::Never => assert!(r > long, "{what}"),
                                Contact::Unresolved(_) => assert!(is_net && r > deep, "{what}"),
                            }
                            read += 1;
                        }
                    }
                }
            }
            assert_eq!(read, 96);
        }
    }
}
