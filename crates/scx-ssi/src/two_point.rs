// Written for solidcorex. Apache-2.0.
//! The pin's two-point surface intersection (`sm_TwoPntsIntersection`,
//! `fillet_geom/p1.rs`, over `PointBasedSurfaceIntersect`): the curve where two sides meet,
//! traced from a known point on both to another, as the pin's `TraceCurve` steps it with its
//! `ComputeNextPoint`, `TestSpanAccuracy` and `FlushCurve`.
//!
//! - **Steps.** The first is `100 tol`. A span that fails is shortened by 1.5 until it holds;
//!   an easy span (not clipped, not shortened, its distance under `tol / 8` and its turn under
//!   a quarter of [`TURN`]) is lengthened by 1.5 until a span fails, then steps back one. The
//!   step carries over to the next point, and the last step is clipped to the far end
//!   ([`Pair::clip`]).
//! - **Point.** Each point is the guess `x + rate h`, refined onto both sides in the plane
//!   through the guess across the previous tangent ([`Pair::refine`]).
//! - **Span test.** The tangent's turn within [`TURN`], and at five inner stations the sides'
//!   points at the span's Hermite in their parameters within `tol` of the span's 3D Hermite
//!   ([`Pair::gap`]).
//! - **Parameter.** Each point's parameter is the previous one's plus the 3D chord, and a last
//!   span under a tenth of the one before is merged into it where the merged span holds.
//!
//! Nothing here is proved: a span is taken by its samples. [`trace`] is the stepping over any
//! [`Pair`] (a round's patch and a swept wall, scx-blend's mixed corner); [`between`] traces
//! two [`Surface`]s in the sampled arm of a decision site, whose licence it takes.
//!
//! scx idiom over pin shape: the pin's intersector is one stateful object with overridable
//! steps (`IntersectorVirtuals`) and tsect-point tables; here the stepping is one function
//! over a [`Pair`] trait (the sides' evaluation, refinement and end) and its points are values.
//! The pin's through-point landing (`landed_on_through_point`) is the step clipped to the end
//! ([`Pair::clip`]).

use std::sync::Arc;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

/// The largest turn of the tangent over one traced span: the pin's two-point intersection's
/// angle tolerance, 30 degrees.
pub const TURN: f64 = core::f64::consts::PI / 6.0;

/// The most points a trace takes before it gives up.
const MOST: usize = 5000;

/// One traced point: the sides' parameters `x`, its place, its unit tangent, the rates of the
/// parameters along it (per unit of arc), and its chord-length parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station<const N: usize> {
    /// The sides' parameters.
    pub x: [f64; N],
    /// The point.
    pub p: Point3,
    /// The unit tangent.
    pub t: Vec3,
    /// The rates of `x` along the tangent, per unit of arc.
    pub rate: [f64; N],
    /// The chord-length parameter.
    pub s: f64,
}

/// The two sides of a trace, as [`trace`] reads them, in parameters `x` of `N` coordinates
/// (both sides' together).
pub trait Pair<const N: usize> {
    /// A failure of the sides' evaluation, handed on as [`TraceError::Pair`].
    type Error;

    /// The point at `x`.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn point(&self, x: [f64; N]) -> Result<Point3, Self::Error>;

    /// The station at `x` with its tangent along `along` (its `s` left 0); `None` where the
    /// sides have no crossing direction there (they touch, or a side has no normal).
    ///
    /// # Errors
    ///
    /// The sides'.
    fn station(&self, x: [f64; N], along: Vec3) -> Result<Option<Station<N>>, Self::Error>;

    /// The point on both sides nearest `guess` in the plane through `q` across `t` (the pin's
    /// local intersection in its trace), within `tol` of both; `None` where none is found.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn refine(
        &self,
        guess: [f64; N],
        q: Point3,
        t: Vec3,
        tol: f64,
    ) -> Result<Option<[f64; N]>, Self::Error>;

    /// How far the sides' points at `x` lie from `c`, the larger.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn gap(&self, x: [f64; N], c: Point3) -> Result<f64, Self::Error>;

    /// Where a step of length `h` from `prev` reaches the trace's far end: the step clipped
    /// to it and the end's parameters; `None` where it stops short.
    ///
    /// # Errors
    ///
    /// The sides'.
    fn clip(&self, prev: &Station<N>, h: f64) -> Result<Option<(f64, [f64; N])>, Self::Error>;
}

/// Why a trace stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraceError<E> {
    /// The sides' evaluation failed.
    Pair(E),
    /// No step holds: the trace does not reach its far end.
    Miss,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

/// A trace: its stations from the start to the far end, and the largest span distance read.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace<const N: usize> {
    /// The stations, the first at the start and the last at the far end.
    pub stations: Vec<Station<N>>,
    /// The largest distance a span's samples read.
    pub gap: f64,
}

/// The cubic Hermite blend of `a`, `da`, `b`, `db` at `w` in `[0, 1]`: weights of the four.
fn hermite(w: f64) -> [f64; 4] {
    let (w2, w3) = (w * w, w * w * w);
    [
        2.0 * w3 - 3.0 * w2 + 1.0,
        w3 - 2.0 * w2 + w,
        -2.0 * w3 + 3.0 * w2,
        w3 - w2,
    ]
}

/// The pin's span test (`TestSpanAccuracy`): the tangent's turn within [`TURN`], and at five
/// inner stations the sides' points at the span's Hermite in their parameters within `tol`
/// of the span's 3D Hermite. Returns whether the span holds, the largest distance and the
/// turn.
fn span<const N: usize, P: Pair<N>>(
    pair: &P,
    a: &Station<N>,
    b: &Station<N>,
    tol: f64,
) -> Result<(bool, f64, f64), P::Error> {
    let h = b.s - a.s;
    let turn = fmath::acos(a.t.dot(b.t).clamp(-1.0, 1.0));
    if turn > TURN && h > 1e-14 {
        return Ok((false, 0.0, turn));
    }
    let mut dev: f64 = 0.0;
    for i in 1..=5 {
        let [h0, h1, h2, h3] = hermite(f64::from(i) / 6.0);
        let mut x = [0.0; N];
        for (k, slot) in x.iter_mut().enumerate() {
            let (ax, bx) = (a.x.get(k).copied(), b.x.get(k).copied());
            let (ar, br) = (a.rate.get(k).copied(), b.rate.get(k).copied());
            let (Some(ax), Some(bx), Some(ar), Some(br)) = (ax, bx, ar, br) else {
                continue;
            };
            *slot = ax * h0 + ar * h * h1 + bx * h2 + br * h * h3;
        }
        let c = a.p + ((b.p - a.p) * h2 + a.t * (h * h1) + b.t * (h * h3));
        let d = pair.gap(x, c)?;
        dev = dev.max(d);
        if (d.is_nan() || d > tol) && h > 1e-14 {
            return Ok((false, dev, turn));
        }
    }
    Ok((true, dev, turn))
}

/// One step's outcome: the point, whether its span holds, the span's distance and turn,
/// and whether the step was clipped at the far end.
type Tried<const N: usize> = Option<(Station<N>, bool, f64, f64, bool)>;

/// The trace from `from` (on both sides), headed toward `toward`, to its far end
/// ([`Pair::clip`]) as the pin's two-point intersection traces it (the module docs): steps
/// from `100 tol`, the last clipped to the far end, each point's parameter the previous one's plus the chord to it, and a last span
/// under a tenth of the one before merged into it where the merged span holds.
///
/// Each step tried (a refined point and its span's samples) charges one unit of `budget`
/// and polls `stop`: up to 5000 points, each after up to about 70 shortenings.
///
/// # Errors
///
/// [`TraceError::Miss`] where no step holds or the trace runs past 5000 points; the sides'
/// failures, the budget's and the stop's.
pub fn trace<const N: usize, P: Pair<N>>(
    pair: &P,
    from: [f64; N],
    toward: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace<N>, TraceError<P::Error>> {
    let along = toward - pair.point(from).map_err(TraceError::Pair)?;
    let start = pair
        .station(from, along)
        .map_err(TraceError::Pair)?
        .ok_or(TraceError::Miss)?;
    let mut pts = vec![start];
    let mut gap: f64 = 0.0;
    let mut h = 100.0 * tol;
    // one step of length `h` from `prev`
    let step_of = |prev: &Station<N>, h: f64| -> Result<Tried<N>, P::Error> {
        let (h, next, clipped) = match pair.clip(prev, h)? {
            Some((h, x)) => (h, Some(x), true),
            None => (h, None, false),
        };
        if h.is_nan() || h <= 0.0 {
            return Ok(None);
        }
        let mut guess = prev.x;
        for (g, r) in guess.iter_mut().zip(prev.rate) {
            *g += r * h;
        }
        let next = if next.is_some() {
            next
        } else {
            let q = pair.point(guess)?.midpoint(prev.p + prev.t * h);
            pair.refine(guess, q, prev.t, tol)?
        };
        let Some(x) = next else {
            return Ok(None);
        };
        let Some(mut n) = pair.station(x, prev.t)? else {
            return Ok(None);
        };
        n.s = prev.s + n.p.distance(prev.p);
        let (ok, dev, turn) = span(pair, prev, &n, tol)?;
        Ok(Some((n, ok, dev, turn, clipped)))
    };
    let mut attempt = |prev: &Station<N>, h: f64| -> Result<Tried<N>, TraceError<P::Error>> {
        stop.check().map_err(|_| TraceError::Stopped)?;
        budget.charge(1).map_err(TraceError::Exhausted)?;
        step_of(prev, h).map_err(TraceError::Pair)
    };
    let mut done = false;
    while !done {
        if pts.len() > MOST {
            return Err(TraceError::Miss);
        }
        let prev = *pts.last().ok_or(TraceError::Miss)?;
        let mut got = attempt(&prev, h)?;
        let mut decreased = false;
        while !matches!(got, Some((_, true, ..))) {
            h /= 1.5;
            if h < 1e-13 {
                return Err(TraceError::Miss);
            }
            decreased = true;
            got = attempt(&prev, h)?;
        }
        let Some((mut next, _, mut dev, turn, mut clipped)) = got else {
            return Err(TraceError::Miss);
        };
        if !clipped && !decreased && dev < tol / 8.0 && turn < TURN / 4.0 {
            let mut last = next.s;
            let mut good = true;
            loop {
                h *= 1.5;
                match attempt(&prev, h)? {
                    Some((n, true, d, _, c)) if n.s > last + 1e-13 => {
                        last = n.s;
                        (next, dev, clipped) = (n, d, c);
                        if c {
                            break;
                        }
                    }
                    _ => {
                        good = false;
                        break;
                    }
                }
            }
            if !good {
                h /= 1.5;
                match attempt(&prev, h)? {
                    Some((n, true, d, _, c)) => (next, dev, clipped) = (n, d, c),
                    _ => return Err(TraceError::Miss),
                }
            }
        }
        gap = gap.max(dev);
        done = clipped;
        pts.push(next);
    }
    // a last span under a tenth of the one before merges into it where the merged span
    // holds (flush)
    if let [.., p0, p1, p2] = pts.as_slice() {
        let (d, df) = (p1.s - p0.s, p2.s - p1.s);
        if df / d < 0.1 && span(pair, p0, p2, tol).map_err(TraceError::Pair)?.0 {
            let k = pts.len() - 2;
            pts.remove(k);
        }
    }
    let total = pts.last().ok_or(TraceError::Miss)?.s;
    if total.is_nan() || total <= 0.0 {
        return Err(TraceError::Miss);
    }
    Ok(Trace { stations: pts, gap })
}

/// A parameter line of one of two surfaces, where [`between`] ends its trace: the line
/// `axis` (0 for `u`, 1 for `v`) `= at` of surface `side` (0 for `a`, 1 for `b`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Row {
    /// The surface the line is on: 0 for `a`, 1 for `b`.
    pub side: usize,
    /// The parameter held: 0 for `u`, 1 for `v`.
    pub axis: usize,
    /// Its value.
    pub at: f64,
}

/// Where a trace of two surfaces ends ([`Surfaces`]).
#[derive(Debug, Clone, Copy)]
enum End {
    /// Where it reaches a parameter line ([`between`]).
    Row(Row),
    /// At a given point, its parameters `x` on both surfaces (its feet), `p` the point there
    /// ([`between_points`]).
    Point { x: [f64; 4], p: Point3 },
}

/// Two surfaces as a [`Pair`] of four parameters (`a`'s `u, v`, then `b`'s), each over its
/// extent (a point may lie past it by a millionth of its width, as the pin's
/// `check_in_domains` allows its domain's tolerance), the trace ending at `end`: where it
/// reaches a parameter line (the step that would pass it clipped to it, the point there
/// solved onto both surfaces on the line to `tol`), or on a through point, taken as it is
/// given ([`Surfaces::through`]).
struct Surfaces<'a> {
    s: [&'a Surface; 2],
    d: [&'a Extent2d; 2],
    end: End,
    /// The trace's tolerance, which the point on the end line is solved to.
    tol: f64,
}

/// A side's point and first partials at `uv`.
fn partials(s: &Surface, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    let (p, su, sv) = (j.point().to_point(), j.get(1, 0)?, j.get(0, 1)?);
    (p.is_finite() && su.is_finite() && sv.is_finite()).then_some((p, su, sv))
}

/// The rates of a side's parameters along unit `t` (least squares on its partials).
fn rates(su: Vec3, sv: Vec3, t: Vec3) -> Option<[f64; 2]> {
    let (g11, g12, g22) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = g11 * g22 - g12 * g12;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (r1, r2) = (su.dot(t), sv.dot(t));
    Some([(g22 * r1 - g12 * r2) / det, (g11 * r2 - g12 * r1) / det])
}

impl Surfaces<'_> {
    fn uv(x: [f64; 4]) -> [Point2; 2] {
        [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])]
    }

    fn inside(&self, x: [f64; 4]) -> bool {
        Self::uv(x).into_iter().zip(self.d).all(|(uv, d)| {
            let (su, sv) = (1e-6 * d.x_length(), 1e-6 * d.y_length());
            uv.x >= d.x_min() - su
                && uv.x <= d.x_max() + su
                && uv.y >= d.y_min() - sv
                && uv.y <= d.y_max() + sv
        })
    }
}

impl Pair<4> for Surfaces<'_> {
    type Error = core::convert::Infallible;

    fn point(&self, x: [f64; 4]) -> Result<Point3, Self::Error> {
        let [a, b] = Self::uv(x);
        Ok(self.s[0].point(a).midpoint(self.s[1].point(b)))
    }

    fn station(&self, x: [f64; 4], along: Vec3) -> Result<Option<Station<4>>, Self::Error> {
        let [a, b] = Self::uv(x);
        let (Some((pa, au, av)), Some((pb, bu, bv))) =
            (partials(self.s[0], a), partials(self.s[1], b))
        else {
            return Ok(None);
        };
        let Some(t) = au.cross(av).cross(bu.cross(bv)).normalized() else {
            return Ok(None);
        };
        let t = t.as_vec();
        let t = if t.dot(along) < 0.0 { t * -1.0 } else { t };
        let (Some(ra), Some(rb)) = (rates(au, av, t), rates(bu, bv, t)) else {
            return Ok(None);
        };
        Ok(Some(Station {
            x,
            p: pa.midpoint(pb),
            t,
            rate: [ra[0], ra[1], rb[0], rb[1]],
            s: 0.0,
        }))
    }

    fn refine(
        &self,
        guess: [f64; 4],
        q: Point3,
        t: Vec3,
        tol: f64,
    ) -> Result<Option<[f64; 4]>, Self::Error> {
        let mut x = guess;
        for _ in 0..32 {
            if !self.inside(x) {
                return Ok(None);
            }
            let [a, b] = Self::uv(x);
            let (Some((pa, au, av)), Some((pb, bu, bv))) =
                (partials(self.s[0], a), partials(self.s[1], b))
            else {
                return Ok(None);
            };
            let f = pa - pb;
            let m = [
                [au.x, av.x, -bu.x, -bv.x, f.x],
                [au.y, av.y, -bu.y, -bv.y, f.y],
                [au.z, av.z, -bu.z, -bv.z, f.z],
                [t.dot(au), t.dot(av), 0.0, 0.0, (pa - q).dot(t)],
            ];
            let Some(d) = crate::general::solve4(m) else {
                return Ok(None);
            };
            for (xi, di) in x.iter_mut().zip(d) {
                *xi -= di;
            }
            let moved = (au * d[0] + av * d[1])
                .length()
                .max((bu * d[2] + bv * d[3]).length());
            if moved.is_nan() {
                return Ok(None);
            }
            if moved <= 1e-6 * tol {
                let [a, b] = Self::uv(x);
                let ok = self.inside(x) && self.s[0].point(a).distance(self.s[1].point(b)) <= tol;
                return Ok(ok.then_some(x));
            }
        }
        Ok(None)
    }

    fn gap(&self, x: [f64; 4], c: Point3) -> Result<f64, Self::Error> {
        let [a, b] = Self::uv(x);
        Ok(self.s[0]
            .point(a)
            .distance(c)
            .max(self.s[1].point(b).distance(c)))
    }

    fn clip(&self, prev: &Station<4>, h: f64) -> Result<Option<(f64, [f64; 4])>, Self::Error> {
        let row = match self.end {
            End::Row(row) => row,
            End::Point { x, p } => return Ok(Self::through(prev, h, x, p)),
        };
        let k = 2 * row.side + row.axis;
        let (Some(&x), Some(&r)) = (prev.x.get(k), prev.rate.get(k)) else {
            return Ok(None);
        };
        let to = (row.at - x) / r;
        if !(to > 0.0 && to <= h) {
            return Ok(None);
        }
        let mut guess = prev.x;
        for (g, r) in guess.iter_mut().zip(prev.rate) {
            *g += r * to;
        }
        Ok(self.on_row(row, guess, self.tol).map(|x| (to, x)))
    }
}

impl Surfaces<'_> {
    /// The step from `prev` of length `h` landed on the through point `p` (parameters `x`):
    /// the pin's snap of a step onto a through point it passes (`test_point_with` over
    /// `is_point_on_tsect_curve`, `surface_intersector/p3.rs`, `p1.rs`): where the point's
    /// foot on the step lies inside it and the point stands within half the step of it (the
    /// pin's interior rule, `dist <= length / 2`), the step ends on the point as it is given,
    /// its parameters its feet. The step is read as its straight prediction from `prev`
    /// along its tangent, for the pin's Hermite of the step's refined point: the trace's
    /// clip is asked before the step is solved.
    fn through(prev: &Station<4>, h: f64, x: [f64; 4], p: Point3) -> Option<(f64, [f64; 4])> {
        let d = p - prev.p;
        let to = d.dot(prev.t);
        if !(to > 0.0 && to <= h) {
            return None;
        }
        let off = (d - prev.t * to).length();
        (off <= 0.5 * h).then(|| (d.length(), x))
    }

    /// The point on both surfaces on the end line nearest `guess` (Newton's method on the
    /// three free parameters, to the rounding of `tol`, as [`Pair::refine`] solves), where it
    /// converges inside the extents with the surfaces within `tol` there.
    fn on_row(&self, row: Row, guess: [f64; 4], tol: f64) -> Option<[f64; 4]> {
        let k = 2 * row.side + row.axis;
        let mut x = guess;
        *x.get_mut(k)? = row.at;
        let free: Vec<usize> = (0..4).filter(|&i| i != k).collect();
        for _ in 0..32 {
            if !self.inside(x) {
                return None;
            }
            let [a, b] = Self::uv(x);
            let (pa, au, av) = partials(self.s[0], a)?;
            let (pb, bu, bv) = partials(self.s[1], b)?;
            let f = pa - pb;
            let cols = [au, av, bu * -1.0, bv * -1.0];
            let col = |j: usize| free.get(j).and_then(|&i| cols.get(i)).copied();
            let (c0, c1, c2) = (col(0)?, col(1)?, col(2)?);
            // Cramer's rule on [c0 c1 c2] d = f
            let det = c0.dot(c1.cross(c2));
            if !(det.abs() > 0.0 && det.is_finite()) {
                return None;
            }
            let d = [
                f.dot(c1.cross(c2)) / det,
                c0.dot(f.cross(c2)) / det,
                c0.dot(c1.cross(f)) / det,
            ];
            let mut moved: f64 = 0.0;
            for (&i, di) in free.iter().zip(d) {
                *x.get_mut(i)? -= di;
                moved = moved.max((*cols.get(i)? * di).length());
            }
            if moved.is_nan() {
                return None;
            }
            if moved <= 1e-6 * tol {
                let [a, b] = Self::uv(x);
                let ok = self.inside(x) && self.s[0].point(a).distance(self.s[1].point(b)) <= tol;
                return ok.then_some(x);
            }
        }
        None
    }
}

/// A traced curve between two surfaces ([`between`]): the curve, its pcurves on the two on
/// the same parameter (chord length from the start), and the largest span distance read.
#[derive(Debug, Clone)]
pub struct Between {
    /// The curve, piecewise cubic, from the start to the end.
    pub curve: Arc<NurbsCurve<3>>,
    /// Its pcurves on `a` and on `b`, on its parameter.
    pub pcurves: [Arc<NurbsCurve<2>>; 2],
    /// The largest distance a span's samples read from either surface.
    pub gap: f64,
}

/// Why [`between`] gave no curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BetweenMiss {
    /// No step holds, or a curve could not be written: the trace does not reach the end.
    Miss,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

/// The piecewise cubic Bezier through the stations' values `v` (the Hermite with derivative
/// `d` per unit of the chord parameter), on that parameter.
fn hermite_curve<const D: usize>(
    s: &[f64],
    v: &[[f64; D]],
    d: &[[f64; D]],
) -> Option<NurbsCurve<D>> {
    let n = s.len();
    if n < 2 || v.len() != n || d.len() != n {
        return None;
    }
    let mut knots = vec![*s.first()?; 4];
    let mut points = vec![*v.first()?];
    for i in 1..n {
        let (s0, s1) = (*s.get(i - 1)?, *s.get(i)?);
        let h = s1 - s0;
        let (v0, v1, d0, d1) = (v.get(i - 1)?, v.get(i)?, d.get(i - 1)?, d.get(i)?);
        let mut b1 = [0.0; D];
        let mut b2 = [0.0; D];
        for ((((b1, b2), v0), v1), (d0, d1)) in b1
            .iter_mut()
            .zip(&mut b2)
            .zip(v0)
            .zip(v1)
            .zip(d0.iter().zip(d1))
        {
            *b1 = v0 + d0 * h / 3.0;
            *b2 = v1 - d1 * h / 3.0;
        }
        points.extend([b1, b2, *v1]);
        knots.extend(core::iter::repeat_n(s1, if i + 1 == n { 4 } else { 3 }));
    }
    let kv = KnotVector::new(3, knots).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// The curve where `a` over `ae` meets `b` over `be` from the point at `from` (its parameters
/// on `a` and on `b`, a point on both) toward `toward` to where it reaches the parameter line
/// `end`, traced as the pin's two-point intersection traces it ([`trace`], the module docs) to
/// `tol`, in the sampled arm of the decision site whose licence `lic` is. Nothing is proved:
/// the spans are taken by their samples, and the gap is what they read.
///
/// # Errors
///
/// [`BetweenMiss::Miss`] where the trace does not reach the line; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub fn between(
    lic: &Licence<'_>,
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    from: [Point2; 2],
    toward: Point3,
    end: Row,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Between>, BetweenMiss> {
    let pair = Surfaces {
        s: [a, b],
        d: [ae, be],
        end: End::Row(end),
        tol,
    };
    trace_between(lic, &pair, from, toward, budget, stop)
}

/// The curve where `a` over `ae` meets `b` over `be` from the point at `from` to the point at
/// `to` (each given by its parameters on `a` and on `b`, its feet: a point the caller holds
/// on both to its own accuracy), traced as the pin's two-point intersection traces it with an
/// end point (`sm_TwoPntsIntersection` given `pEndV`, `fillet_geom/p1.rs`): the trace starts at
/// the start's feet as they are, not solved onto the curve, and ends on the end's feet where a
/// step passes it ([`Surfaces::through`]), so the curve runs from given point to given point
/// (each the middle of its feet), its spans between on both surfaces to `tol`. In the sampled
/// arm of the decision site whose licence `lic` is; nothing is proved.
///
/// # Errors
///
/// [`BetweenMiss::Miss`] where the trace does not land on the end; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub fn between_points(
    lic: &Licence<'_>,
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    from: [Point2; 2],
    to: [Point2; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Between>, BetweenMiss> {
    let x = [to[0].x, to[0].y, to[1].x, to[1].y];
    let p = a.point(to[0]).midpoint(b.point(to[1]));
    let pair = Surfaces {
        s: [a, b],
        d: [ae, be],
        end: End::Point { x, p },
        tol,
    };
    trace_between(lic, &pair, from, p, budget, stop)
}

/// [`trace`] of `pair` from `from` toward `toward`, written as a [`Between`].
fn trace_between(
    lic: &Licence<'_>,
    pair: &Surfaces<'_>,
    from: [Point2; 2],
    toward: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Between>, BetweenMiss> {
    let from = [from[0].x, from[0].y, from[1].x, from[1].y];
    let tol = pair.tol;
    let traced = trace(pair, from, toward, tol, budget, stop).map_err(|e| match e {
        TraceError::Exhausted(x) => BetweenMiss::Exhausted(x),
        TraceError::Stopped => BetweenMiss::Stopped,
        TraceError::Pair(never) => match never {},
        TraceError::Miss => BetweenMiss::Miss,
    })?;
    let st = &traced.stations;
    let s: Vec<f64> = st.iter().map(|p| p.s).collect();
    let p3: Vec<[f64; 3]> = st.iter().map(|p| [p.p.x, p.p.y, p.p.z]).collect();
    let t3: Vec<[f64; 3]> = st.iter().map(|p| [p.t.x, p.t.y, p.t.z]).collect();
    let on = |k: usize| -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        st.iter()
            .map(|p| {
                let [a, b, c, d] = p.x;
                let [ra, rb, rc, rd] = p.rate;
                if k == 0 {
                    ([a, b], [ra, rb])
                } else {
                    ([c, d], [rc, rd])
                }
            })
            .unzip()
    };
    let (va, da) = on(0);
    let (vb, db) = on(1);
    let curve = hermite_curve(&s, &p3, &t3).ok_or(BetweenMiss::Miss)?;
    let pa = hermite_curve(&s, &va, &da).ok_or(BetweenMiss::Miss)?;
    let pb = hermite_curve(&s, &vb, &db).ok_or(BetweenMiss::Miss)?;
    Ok(lic.unproved(Between {
        curve: Arc::new(curve),
        pcurves: [Arc::new(pa), Arc::new(pb)],
        gap: traced.gap,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_num::cert::{DecisionSite, Proofs};
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// The flat bilinear patch over `[0, 10] x [-5, 5]` with corner `at(u, v)`.
    fn quad(at: impl Fn(f64, f64) -> [f64; 3]) -> (Surface, Extent2d) {
        let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![at(0.0, -5.0), at(0.0, 5.0), at(10.0, -5.0), at(10.0, 5.0)];
        let n = NurbsSurface::new(
            kv(0.0, 10.0),
            kv(-5.0, 5.0),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap();
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(0.0, -5.0, 10.0, 5.0).unwrap(),
        )
    }

    /// A floor and a wall leaning `ang` off it, meeting along the x axis: the trace from
    /// `(1, 0, 0)` to `(9, 0, 0)` is the axis, its pcurves on it, under Sample.
    fn traced(ang: f64) -> Result<Between, BetweenMiss> {
        let (s, c) = fmath::sin_cos(ang);
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let (wall, we) = quad(|u, v| [u, v * c, v * s]);
        let from = [Point2::new(1.0, 0.0); 2];
        let end = Row {
            side: 0,
            axis: 0,
            at: 9.0,
        };
        Proofs::Sample
            .fork_decision(
                DecisionSite::MitreTwoPointTrace,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between(
                            lic,
                            &floor,
                            &fe,
                            &wall,
                            &we,
                            from,
                            Point3::new(9.0, 0.0, 0.0),
                            end,
                            1e-6,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
    }

    /// The pin's trace steps through surfaces meeting as nearly tangent as a crease's
    /// chamfers (`6e-5` rad), where a march that takes a thousandth of a radian as touching
    /// declines: the curve and its pcurves lie on the axis from end to end.
    #[test]
    fn two_planes_meeting_nearly_tangent_are_traced_between_two_points() {
        for ang in [0.5, 1e-3, 6e-5] {
            let got = traced(ang).unwrap();
            let dom = got.curve.domain();
            for i in 0..=20 {
                let t = dom.min() + dom.length() * f64::from(i) / 20.0;
                let p = got.curve.point(t, Approach::Above).unwrap();
                assert!(p[1].abs() <= 1e-6 && p[2].abs() <= 1e-6, "{ang}: {p:?}");
                for pc in &got.pcurves {
                    let q = pc.point(t, Approach::Above).unwrap();
                    assert!(
                        (q[0] - p[0]).abs() <= 1e-6 && q[1].abs() <= 1e-6,
                        "{ang}: {q:?}"
                    );
                }
            }
            let a = got.curve.point(dom.min(), Approach::Above).unwrap();
            let b = got.curve.point(dom.max(), Approach::Below).unwrap();
            assert!(
                (a[0] - 1.0).abs() <= 1e-9 && (b[0] - 9.0).abs() <= 1e-9,
                "{a:?} {b:?}"
            );
            assert!(got.gap <= 1e-6, "{}", got.gap);
        }
    }

    /// The pin's two-point trace with an end point (row PF4526): a floor and a wall leaning
    /// `0.02` rad off it, the given ends each a point `w` off the axis across it, on the
    /// floor and a little off the wall (`w sin 0.02`, what a sampled rail stands off a wall
    /// it meets at a grazing angle). Solved onto both surfaces such an end moves `w` across
    /// the axis, more than it stands off either; the trace keeps each end as given (its
    /// feet's middle) and runs on the axis between, within the tolerance of both surfaces.
    #[test]
    fn a_trace_between_two_given_points_keeps_both_ends_as_given() {
        let ang: f64 = 0.02;
        let (s, c) = fmath::sin_cos(ang);
        let (floor, fe) = quad(|u, v| [u, v, 0.0]);
        let (wall, we) = quad(|u, v| [u, v * c, v * s]);
        let w = 5e-5;
        let from = [Point2::new(1.0, w), Point2::new(1.0, w)];
        let to = [Point2::new(9.0, -w), Point2::new(9.0, -w)];
        let got = Proofs::Sample
            .fork_decision(
                DecisionSite::SideCutTwoPoint,
                &mut (),
                (),
                |(), ()| Ok(Err(BetweenMiss::Miss)),
                |(), lic, ()| {
                    Ok::<_, core::convert::Infallible>(
                        match between_points(
                            lic,
                            &floor,
                            &fe,
                            &wall,
                            &we,
                            from,
                            to,
                            1e-5,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        ) {
                            Ok(u) => u.map(Ok),
                            Err(e) => lic.unproved(Err(e)),
                        },
                    )
                },
            )
            .unwrap_or_else(|never| match never {})
            .settle_with(|_| ())
            .unwrap();
        let dom = got.curve.domain();
        let a = got.curve.point(dom.min(), Approach::Above).unwrap();
        let b = got.curve.point(dom.max(), Approach::Below).unwrap();
        let given = |uv: Point2| floor.point(uv).midpoint(wall.point(uv));
        for (end, g) in [(a, given(from[0])), (b, given(to[0]))] {
            let d = Point3::new(end[0], end[1], end[2]).distance(g);
            assert!(d <= 1e-12, "{end:?} {g:?}");
        }
        for i in 0..=20 {
            let t = dom.min() + dom.length() * f64::from(i) / 20.0;
            let p = got.curve.point(t, Approach::Above).unwrap();
            let p = Point3::new(p[0], p[1], p[2]);
            assert!(p.z.abs() <= 1e-5, "{p:?}");
            assert!((p.y * s - p.z * c).abs() <= 1e-5, "{p:?}");
        }
        assert!(got.gap <= 1e-5, "{}", got.gap);
    }
}
