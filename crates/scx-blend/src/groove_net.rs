// Written for solidcorex. Apache-2.0.
//! The ball rolling on a sphere and on a groove's kept rim (row `PF6362`, D98): the piece of
//! [`crate::groove_ring`]'s round over a flat face past which the wall has run out.
//!
//! **Geometry.** The rim there is the wall's torus cut by a flat face along the groove's axis,
//! at distance `d` from it. With `n` the face's outward normal, `a` the axis and `m = a x n`,
//! the rim's point at offset `t` along `m` is, from the tube circle's centre,
//! `q(t) = d n + t m + z(t) a`, `z^2 = minor^2 - (sqrt(d^2 + t^2) - major)^2`. The ball of
//! radius `r` touches the rim at `q` (its centre `C = q + r u`, `u` square to `q'`) and the
//! sphere (centre `s`, radius `R`) from outside, `|C - s| = R + r`: so
//! `u . (q - s) = (R^2 + 2 R r - |q - s|^2) / (2 r)`, and `u` is one of two directions in the
//! plane square to `q'`, the one between the wall's normal and the face's. Its foot on the
//! sphere is `F = s + (C - s) R / (R + r)`, and the section is the arc about `C` from `F` to
//! `q`. Nothing is solved: square roots only.
//!
//! **Net.** `u` is `t`, `v` the arc's own rational quadratic from `F` (`v = 0`) to `q`
//! (`v = 1`). Along `u` each homogeneous control point `Q_j = (w_j P_j, w_j)` is its cubic
//! Hermite interpolant between the span ends, as [`scx_surface::blend`]'s nets are.
//!
//! **Certified.** The same formulas in interval series ([`Ser`]) enclose each `Q_j`'s fourth
//! Taylor coefficient over a span, so the interpolant's gap (`h^4 / 16 |q_4|`), the end data's
//! rounding, that the ball stays on its branch and between the two normals, and that the round
//! does not fold (the centre line's radius of curvature above `r`), hold at every `t`. A span
//! over the allowance, or with one of these undecided, is halved.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::series::{GnScalar, Ser, Trunc, VSer};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use crate::InsertError;
use crate::groove_rim::Groove;

/// The narrowest span, as a share of the run: past it the net is refused.
const NARROWEST: f64 = 1.0 / 4096.0;

/// A flat face along the groove's axis, cutting its wall.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Flat {
    /// Its distance from the axis, above 0.
    pub(crate) off: f64,
    /// Its outward unit normal, square to the axis.
    pub(crate) out: Vec3,
    /// The axis crossed with `out`: offsets along it grow with the azimuth.
    pub(crate) along: Vec3,
}

impl Flat {
    /// The offset either way at which the circle of radius `rho` about the axis meets it;
    /// `None` where it does not reach it.
    pub(crate) fn reach(&self, rho: f64) -> Option<f64> {
        let s = (rho - self.off) * (rho + self.off);
        (s > 0.0).then(|| s.sqrt())
    }
}

/// The rolling ball's formulas on one flat's rim.
#[derive(Clone, Copy, Debug)]
pub(crate) struct OnRim {
    flat: Flat,
    axis: Vec3,
    major: f64,
    minor: f64,
    /// The sphere's centre along the axis from the tube circle's, and its radius.
    sphere: (f64, f64),
    r: f64,
    /// The rim's side of the tube circle along the axis, and the ball's branch: 1 or -1.
    up: f64,
    branch: f64,
}

/// One station: the section's homogeneous control points, the ball's centre and direction and
/// the rim's tangent, as series in the offset.
struct Station<T: GnScalar> {
    points: [VSer<T>; 3],
    weight: Ser<T>,
    centre: VSer<T>,
    to_ball: VSer<T>,
    tangent: VSer<T>,
}

/// The net over a run.
#[derive(Clone, Debug)]
pub(crate) struct RimNet {
    pub(crate) surface: Arc<NurbsSurface<3>>,
    /// Its side `v = 0`, on the sphere.
    pub(crate) rail: Arc<NurbsCurve<3>>,
    /// Its sections at the run's two ends, from the sphere (0) to the rim (1).
    pub(crate) ends: [Arc<NurbsCurve<3>>; 2],
    /// How far a point of it is at most from the exact round's of the same parameters.
    pub(crate) gap: f64,
    /// The most the rim runs along itself per unit offset.
    pub(crate) speed: f64,
}

/// The coefficients of a span's four homogeneous control points along `u`, of each section
/// point.
type Bezier = [[[f64; 4]; 4]; 3];

struct Span {
    a: f64,
    b: f64,
    rows: Bezier,
    gap: f64,
    speed: f64,
}

fn scalar<T: GnScalar>(x: f64) -> Ser<T> {
    Ser::constant(T::of(x))
}

fn vector<T: GnScalar>(v: Vec3) -> VSer<T> {
    VSer::constant(v.map(T::of))
}

/// `x` to the one half, and its inverse; `None` where `x` is not proved positive.
fn root<T: GnScalar>(x: &Ser<T>, tr: Trunc) -> Option<(Ser<T>, Ser<T>)> {
    let i = x.inv_sqrt(tr).ok()?;
    Some((x.mul(&i, tr), i))
}

/// The derivative's series, one order shorter.
fn rate<T: GnScalar>(x: &Ser<T>, tr: Trunc) -> Ser<T> {
    let mut d = Ser::constant(T::of(0.0));
    let mut k = 1.0;
    for i in 0..=tr.s() {
        d.set(i, 0, x.at(i + 1, 0) * T::of(k));
        k += 1.0;
    }
    d
}

impl OnRim {
    /// The formulas for the ball of radius `r` on `g`'s rim over `flat`, on the side of the
    /// tube circle `up` along the axis, over offsets `run`; `None` where not exactly one of the
    /// two balls lies between the wall's normal and the face's at the run's middle.
    pub(crate) fn new(g: &Groove, flat: Flat, r: f64, up: f64, run: Extent1d) -> Option<Self> {
        let mut out = None;
        for branch in [1.0, -1.0] {
            let c = Self {
                flat,
                axis: g.axis,
                major: g.major,
                minor: g.minor,
                sphere: ((g.ball.0 - g.centre).dot(g.axis), g.ball.1),
                r,
                up,
                branch,
            };
            let t = run.mid();
            let s = c.station::<f64>(t)?;
            let at = |v: &VSer<f64>| value(v, 0);
            let (u, q) = (at(&s.to_ball), at(&s.points[2]));
            let radial = q - g.axis * q.dot(g.axis);
            let wall = crate::crease::unit(radial)? * g.major - q;
            if crate::on_edge::in_fan(u, wall * (1.0 / g.minor), flat.out, BETWEEN)
                && out.replace(c).is_some()
            {
                return None;
            }
        }
        out
    }

    /// The station at offset `t`: exact to rounding in `f64`, an enclosure over `t` in [`Ivl`].
    fn station<T: GnScalar>(&self, t: T) -> Option<Station<T>> {
        let (long, tr) = (Trunc::new(5, 0).ok()?, Trunc::new(4, 0).ok()?);
        let (r, (sh, big)) = (self.r, self.sphere);
        let mut x = Ser::constant(t);
        x.set(1, 0, T::of(1.0));
        // the rim's point
        let rho2 = x
            .mul(&x, long)
            .add(&scalar(self.flat.off * self.flat.off), long);
        let (rho, _) = root(&rho2, long)?;
        let h = rho.sub(&scalar(self.major), long);
        let z2 = scalar(self.minor * self.minor).sub(&h.mul(&h, long), long);
        let (z, _) = root(&z2, long)?;
        let q = vector(self.flat.out * self.flat.off)
            .add(&vector(self.flat.along).times(&x, long), long)
            .add(&vector(self.axis * self.up).times(&z, long), long);
        let [qx, qy, qz] = &q.a;
        let dq = VSer {
            a: [rate(qx, tr), rate(qy, tr), rate(qz, tr)],
        };
        // the ball's direction from it, square to the rim
        let along = dq.times(&dq.dot(&dq, tr).inv_sqrt(tr).ok()?, tr);
        let s = vector(self.axis * sh);
        let w = q.sub(&s, tr);
        let k = scalar(big * big + 2.0 * big * r)
            .sub(&w.dot(&w, tr), tr)
            .scale(T::of(0.5 / r), tr);
        let across = w.sub(&along.times(&w.dot(&along, tr), tr), tr);
        let il = across.dot(&across, tr).inv_sqrt(tr).ok()?;
        let e1 = across.times(&il, tr);
        let e2 = along.cross(&e1, tr);
        let cos = k.mul(&il, tr);
        let (sin, _) = root(&scalar(1.0).sub(&cos.mul(&cos, tr), tr), tr)?;
        let u = e1
            .times(&cos, tr)
            .add(&e2.times(&sin.scale(T::of(self.branch), tr), tr), tr);
        let c = q.add(&u.times(&scalar(r), tr), tr);
        // its foot on the sphere, and the arc between
        let from = c.sub(&s, tr);
        let foot = s.add(&from.times(&scalar(big / (big + r)), tr), tr);
        // the unit directions from the centre to the foot and to the rim, added
        let sum = from.times(&scalar(-1.0 / (big + r)), tr).sub(&u, tr);
        // |a + b|^2 = 2 (1 + a.b) = 4 w^2
        let (twice, inverse) = root(&sum.dot(&sum, tr), tr)?;
        let weight = twice.scale(T::of(0.5), tr);
        let mid = c
            .times(&weight, tr)
            .add(&sum.times(&inverse.scale(T::of(r), tr), tr), tr);
        Some(Station {
            points: [foot, mid, q],
            weight,
            centre: c,
            to_ball: u,
            tangent: along,
        })
    }

    /// The span `[a, b]`; `None` where a condition is not proved over it.
    fn span(&self, a: f64, b: f64) -> Option<Span> {
        let over = self.station::<Ivl>(Ivl::checked(a, b))?;
        let coefficient = |v: &VSer<Ivl>, k: usize| {
            let [x, y, z] = &v.a;
            Vec3::new(x.at(k, 0), y.at(k, 0), z.at(k, 0))
        };
        // between the two normals: the ball never turns past the face's
        let n = self.flat.out.map(Ivl::from);
        let turned = |s: &Station<Ivl>| {
            coefficient(&s.to_ball, 0)
                .cross(n)
                .dot(coefficient(&s.tangent, 0))
        };
        let middle = Ivl::from(0.5 * (a + b));
        let at_middle = turned(&self.station::<Ivl>(middle)?);
        let now = turned(&over);
        let clear = (now.is_positive() && at_middle.is_positive())
            || ((Ivl::from(0.0) - now).is_positive() && (Ivl::from(0.0) - at_middle).is_positive());
        // no fold: |C''| r < |C'|^2
        let (c1, c2) = (coefficient(&over.centre, 1), coefficient(&over.centre, 2));
        let r = Ivl::from(self.r);
        let bend = c2.dot(c2) * Ivl::from(4.0) * r * r;
        let run = c1.dot(c1);
        if !clear || !(run * run - bend).is_positive() {
            return None;
        }
        let h = Ivl::from(b) - Ivl::from(a);
        let h4 = (h * h * h * h * Ivl::from(1.0 / 16.0)).mag();
        let third = h / Ivl::from(3.0);
        let ends = [
            self.station::<Ivl>(Ivl::from(a))?,
            self.station::<Ivl>(Ivl::from(b))?,
        ];
        let one = Ser::constant(Ivl::from(1.0));
        let pick = |s: &Station<Ivl>, j: usize, k: usize| -> Option<[Ivl; 4]> {
            let v = coefficient(s.points.get(j)?, k);
            let w = if j == 1 { &s.weight } else { &one };
            Some([v.x, v.y, v.z, w.at(k, 0)])
        };
        let mut rows: Bezier = [[[0.0; 4]; 4]; 3];
        let (mut far, mut off, mut least, mut reach) = (0.0_f64, 0.0_f64, f64::INFINITY, 0.0_f64);
        for (j, row) in rows.iter_mut().enumerate() {
            let [lo, hi] = &ends;
            let (q0, d0) = (pick(lo, j, 0)?, pick(lo, j, 1)?);
            let (q1, d1) = (pick(hi, j, 0)?, pick(hi, j, 1)?);
            let q4 = pick(&over, j, 4)?;
            // the Hermite data's own error: each stored value against its enclosure
            let mut error = [0.0_f64; 4];
            let [p0, p1, p2, p3] = row;
            for (i, e) in error.iter_mut().enumerate() {
                let (&x0, &v0, &x1, &v1) = (q0.get(i)?, d0.get(i)?, q1.get(i)?, d1.get(i)?);
                for (p, exact) in [
                    (&mut *p0, x0),
                    (&mut *p1, x0 + third * v0),
                    (&mut *p2, x1 - third * v1),
                    (&mut *p3, x1),
                ] {
                    let m = exact.mid();
                    *p.get_mut(i)? = m;
                    // and the rounding of its division by the weight and back
                    let kept = (exact - Ivl::from(m)).mag() + 8.0 * f64::EPSILON * m.abs();
                    *e = e.max(kept);
                }
                *e += h4 * q4.get(i)?.mag();
            }
            let [ex, ey, ez, ew] = error;
            far = far.max(scx_num::interval::norm3_upper([ex, ey, ez]));
            off = off.max(ew);
            for p in row.iter() {
                let [x, y, z, w] = *p;
                least = least.min(w);
                reach = reach.max((x * x + y * y + z * z).sqrt() / w);
            }
        }
        // the exact round's points lie within the ball's reach of its centre
        let c = coefficient(&over.centre, 0);
        let reach =
            reach.max(scx_num::interval::norm3_upper([c.x.mag(), c.y.mag(), c.z.mag()]) + self.r);
        let gap = (far + reach * off) / least * (1.0 + 16.0 * f64::EPSILON);
        let q1 = coefficient(over.points.last()?, 1);
        let speed = scx_num::interval::norm3_upper([q1.x.mag(), q1.y.mag(), q1.z.mag()]);
        (least > 0.0 && gap.is_finite() && speed.is_finite()).then_some(Span {
            a,
            b,
            rows,
            gap,
            speed,
        })
    }

    /// The net over offsets `run` about `origin` (the tube circle's centre), within `within` of
    /// the exact round; `None` where a span's conditions are not proved down to the narrowest.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`], [`InsertError::Stopped`].
    pub(crate) fn net(
        &self,
        origin: Point3,
        run: Extent1d,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<RimNet>, InsertError> {
        let narrowest = (run.max() - run.min()) * NARROWEST;
        let mut spans: Vec<Span> = Vec::new();
        let mut left = vec![[run.min(), run.max()]];
        while let Some([a, b]) = left.pop() {
            if stop.is_set() {
                return Err(InsertError::Stopped);
            }
            budget.charge(1)?;
            if let Some(s) = self.span(a, b).filter(|s| s.gap <= within) {
                spans.push(s);
            } else if b - a <= narrowest {
                return Ok(None);
            } else {
                let m = 0.5 * (a + b);
                left.push([m, b]);
                left.push([a, m]);
            }
        }
        Ok(assembled(&spans, origin))
    }
}

/// The angle the ball's direction must keep from each normal at a run's middle, where the
/// branch is chosen.
const BETWEEN: f64 = 1e-9;

fn value(v: &VSer<f64>, k: usize) -> Vec3 {
    let [x, y, z] = &v.a;
    Vec3::new(x.at(k, 0), y.at(k, 0), z.at(k, 0))
}

/// The spans' net, about `origin`.
fn assembled(spans: &[Span], origin: Point3) -> Option<RimNet> {
    let (first, last) = (spans.first()?, spans.last()?);
    let mut knots = vec![first.a; 4];
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    let mut push = |s: &Span, i: usize| -> Option<()> {
        for row in &s.rows {
            let [x, y, z, w] = *row.get(i)?;
            let p = origin + Vec3::new(x / w, y / w, z / w);
            points.push([p.x, p.y, p.z]);
            weights.push(w);
        }
        Some(())
    };
    push(first, 0)?;
    for s in spans {
        for i in 1..4 {
            push(s, i)?;
        }
        let times = if s.b < last.b { 3 } else { 4 };
        knots.extend(std::iter::repeat_n(s.b, times));
    }
    let rows = points.len() / 3;
    let arc = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    let along = KnotVector::new(3, knots).ok()?;
    let column =
        |j: usize| -> Vec<[f64; 3]> { points.iter().skip(j).step_by(3).copied().collect() };
    let rail = NurbsCurve::new(along.clone(), column(0), None).ok()?;
    let end = |row: usize| -> Option<Arc<NurbsCurve<3>>> {
        let p = points.get(3 * row..3 * row + 3)?.to_vec();
        let w = weights.get(3 * row..3 * row + 3)?.to_vec();
        NurbsCurve::new(arc.clone(), p, Some(w)).ok().map(Arc::new)
    };
    let ends = [end(0)?, end(rows - 1)?];
    let surface = NurbsSurface::new(
        along,
        arc.clone(),
        Net::new(rows, 3, points.clone()).ok()?,
        Some(Net::new(rows, 3, weights.clone()).ok()?),
    )
    .ok()?;
    let size = [origin.x, origin.y, origin.z]
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    Some(RimNet {
        surface: Arc::new(surface),
        rail: Arc::new(rail),
        ends,
        gap: spans.iter().fold(0.0_f64, |m, s| m.max(s.gap)) + 4.0 * f64::EPSILON * size,
        speed: spans.iter().fold(0.0_f64, |m, s| m.max(s.speed)),
    })
}
