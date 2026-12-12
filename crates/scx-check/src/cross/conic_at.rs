// Written for solidcorex. Apache-2.0.
//! A conic at a vertex, for [`Pair::tangent_hold`](super::Pair::tangent_hold) (rows `PF2062`,
//! `PF3366`, `PF3457`).
//!
//! The conic is `E(t) = o + A C(t) + B S(t)`, `A` and `B` along its frame's x and y: an
//! ellipse, `(C, S) = (cos, sin)`; a hyperbola's branch, `(cosh, sinh)`; a parabola,
//! `(t^2, 2 t)` with `A = F x` and `B = F y`, `F` the focal distance (the curves' own
//! parameters, [`scx_curve::Ellipse`], [`scx_curve::Hyperbola`], [`scx_curve::Parabola`]).
//! A plane's section of a cone's wall is any of the three (PF3457), a cylinder's an ellipse.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

/// Which conic, so which `(C, S)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Ellipse,
    Hyperbola,
    Parabola,
}

impl Kind {
    /// `(C, S)`, `(C', S')` and `(C'', S'')` at `t`.
    fn basis(self, t: f64) -> [(f64, f64); 3] {
        match self {
            Self::Ellipse => {
                let (s, c) = fmath::sin_cos(t);
                [(c, s), (-s, c), (-c, -s)]
            }
            Self::Hyperbola => {
                let (s, c) = fmath::sinh_cosh(t);
                [(c, s), (s, c), (c, s)]
            }
            Self::Parabola => [(t * t, 2.0 * t), (2.0 * t, 2.0), (2.0, 0.0)],
        }
    }
}

/// A conic at the parameter `t` of a vertex (its own parameter in the conic's axes).
pub(super) struct ConicAt {
    kind: Kind,
    o: Point3,
    a: Vec3,
    b: Vec3,
    t: f64,
    /// `E(t)`.
    pub(super) p: Point3,
    /// The unit tangent at `t`.
    pub(super) u: Vec3,
    /// The unit normal towards the centre of curvature at `t`.
    pub(super) normal: Vec3,
    /// The curvature at `t`.
    pub(super) kappa: f64,
    /// An upper bound on `|E(t) - q|`, `q` the vertex.
    off: f64,
}

impl ConicAt {
    /// The conic `curve` at the parameter of `q`; `None` for any other curve, or where the
    /// tangent or the normal is not defined.
    pub(super) fn of(curve: &Curve, q: Point3) -> Option<Self> {
        let (kind, f, sx, sy) = match curve {
            Curve::Ellipse(e) => (
                Kind::Ellipse,
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
            ),
            Curve::Hyperbola(h) => (
                Kind::Hyperbola,
                h.frame(),
                h.semi_x().mm(),
                h.semi_y().mm() * h.sense().sign(),
            ),
            Curve::Parabola(p) => {
                let focal = p.focal().mm();
                (Kind::Parabola, p.frame(), focal, focal * p.sense().sign())
            }
            _ => return None,
        };
        let (x, y) = (f.x().as_vec(), f.y().as_vec());
        let (a, b) = (x * sx, y * sy);
        let o = f.origin();
        let d = q - o;
        let t = match kind {
            Kind::Ellipse => fmath::atan2(d.dot(y) / sy, d.dot(x) / sx),
            // `sinh t`, and asinh without cancellation for either sign (as the sections').
            Kind::Hyperbola => {
                let sh = d.dot(y) / sy;
                fmath::ln(sh.abs() + fmath::hypot(sh, 1.0)).copysign(sh)
            }
            Kind::Parabola => d.dot(y) / (2.0 * sy),
        };
        let [c0, c1, c2] = kind.basis(t);
        let p = o + a * c0.0 + b * c0.1;
        let d1 = a * c1.0 + b * c1.1;
        let d2 = a * c2.0 + b * c2.1;
        let speed = d1.length();
        let u = d1.normalized()?.as_vec();
        // The part of `E''` across the tangent, over the speed squared.
        let across = d2 - u * d2.dot(u);
        let normal = across.normalized()?.as_vec();
        let kappa = across.length() / (speed * speed);
        if !kappa.is_finite() || !p.x.is_finite() || !p.y.is_finite() || !p.z.is_finite() {
            return None;
        }
        // Rounded up by a few ulps of the distance and of the coordinates.
        let off = (p - q).length() * (1.0 + 4.0 * f64::EPSILON)
            + 8.0 * f64::EPSILON * (p - o).length().max((q - o).length());
        Some(Self {
            kind,
            o,
            a,
            b,
            t,
            p,
            u,
            normal,
            kappa,
            off,
        })
    }

    /// `E(t)`.
    fn point(&self, t: f64) -> Point3 {
        let [(c, s), _, _] = self.kind.basis(t);
        self.o + self.a * c + self.b * s
    }

    /// `|E'(t)|` at the vertex's parameter.
    fn speed(&self) -> f64 {
        let [_, (c, s), _] = self.kind.basis(self.t);
        (self.a * c + self.b * s).length()
    }

    /// The point about `s` along the tangent's way: at the parameter `t + s / |E'(t)|`.
    pub(super) fn along(&self, s: f64) -> Point3 {
        self.point(self.t + s / self.speed())
    }

    /// Whether the conic lies in the plane through `centre` with unit normal `n` within
    /// `rv`: its centre's height and its semi-axes' heights out of the plane, summed.
    pub(super) fn in_plane(&self, centre: Point3, n: Vec3, rv: f64) -> bool {
        let off = (self.o - centre).dot(n).abs() + self.a.dot(n).abs() + self.b.dot(n).abs();
        off <= rv
    }

    /// Whether the conic's height over the plane through `c` with unit normal `n` moves
    /// away from its value at the vertex, on one side of that plane, at every point of the
    /// conic within `hold` of the vertex and at least `rv` from it (row PF3366: a wall's rim
    /// circle at the vertex, the conic on that wall, so a point of it on the far side of the
    /// rim's plane is outside the wall's face; PF3457 a cone's wall, whose plane section is
    /// any conic).
    ///
    /// The height is `h(t) = (o - c) . n + (A . n) C(t) + (B . n) S(t)`. On an ellipse it is
    /// a sinusoid `h_c + M cos(t - phi)`: monotone between its two extremes, `pi` apart. On
    /// a hyperbola's branch `h' = (A . n) sinh t + (B . n) cosh t` vanishes at one `t` at
    /// most, `tanh t = -(B . n) / (A . n)`, and on a parabola `h' = 2 (A . n) t + 2 (B . n)`
    /// at one, `t = -(B . n) / (A . n)`: one extreme, `h` monotone either side of it (no
    /// extreme, and the ends below cannot lie on one side). A point at least `rv` from the
    /// vertex `q` has `|tau|` at least the `lo` below (`|E''|` bounded by `m` over the
    /// asked parameters, so the chord over `tau` is at most `s0 tau + m tau^2 / 2`, `s0` the
    /// speed at `t`; such a point is `rv - off` or more from `E(t)`, `self.off` from `q`),
    /// and one within `hold` of `q` has `|tau|` at most `hi`: on an ellipse
    /// `pi (hold + off) / (2 b)` (a chord over `tau` is at least `2 b sin(|tau| / 2)`, `b`
    /// the lesser semi-axis), on a hyperbola `(hold + off) / |B|` (the chord's part along y
    /// is `|B| |sinh(t + tau) - sinh t|`, at least `|B| |tau|`), on a parabola
    /// `(hold + off) / (2 |B|)`. So where the vertex's parameter lies within `lo` of an
    /// extreme (and, on an ellipse, `hi` plus that offset is short of `pi`), `h` is
    /// monotone over the asked parameters on each side, and where it is on the same side of
    /// the plane, past the rounding, at both ends of both sides it is there over all of them.
    pub(super) fn rises_from(&self, c: Point3, n: Vec3, rv: f64, hold: f64) -> bool {
        let (la, lb) = (self.a.length(), self.b.length());
        let least = la.min(lb);
        if least.is_nan() || least <= 0.0 {
            return false;
        }
        let (an, bn) = (self.a.dot(n), self.b.dot(n));
        // The farthest parameter asked, from the vertex's.
        let span = hold + self.off;
        let hi = match self.kind {
            Kind::Ellipse => FRAC_PI_2 * span / least,
            Kind::Hyperbola => span / lb,
            Kind::Parabola => span / (2.0 * lb),
        };
        let far = self.t.abs() + hi;
        // `m` bounds `|E''|` and `size` bounds `|A C + B S|` over the asked parameters.
        let (m, size) = match self.kind {
            Kind::Ellipse => (la.max(lb), la.max(lb)),
            Kind::Hyperbola => {
                let ch = fmath::sinh_cosh(far).1 * (1.0 + 1e-12);
                let m = fmath::hypot(la, lb) * ch;
                (m, m)
            }
            Kind::Parabola => (2.0 * la, la * far * far + 2.0 * lb * far),
        };
        let reach = (self.o - c).length() + size;
        let slack = 64.0 * f64::EPSILON * reach;
        let big_m = fmath::hypot(an, bn);
        if !reach.is_finite() || big_m.is_nan() || big_m <= slack {
            return false;
        }
        // The vertex's offset from the nearer extreme, and the rounding of that extreme's
        // parameter.
        let (off, rounding) = match self.kind {
            Kind::Ellipse => {
                let phi = fmath::atan2(bn, an);
                let wrap = |x: f64| x - 2.0 * PI * (x / (2.0 * PI)).round();
                let d0 = wrap(self.t - phi);
                let off = if d0.abs() <= FRAC_PI_2 {
                    d0.abs()
                } else {
                    wrap(d0 - PI).abs()
                };
                (off, 0.0)
            }
            Kind::Hyperbola => {
                let x = -bn / an;
                if x.is_nan() || x.abs() >= 1.0 {
                    return false;
                }
                let star = 0.5 * fmath::ln((1.0 + x) / (1.0 - x));
                let rounding = 64.0 * f64::EPSILON * (star.abs() + 1.0 / (1.0 - x * x));
                ((self.t - star).abs(), rounding)
            }
            Kind::Parabola => {
                let star = -bn / an;
                ((self.t - star).abs(), 64.0 * f64::EPSILON * star.abs())
            }
        };
        // The least `|tau|` of a point `rv` or more from the vertex: the speed is at most
        // `s0 + m |tau|` there, so the chord at most `s0 tau + m tau^2 / 2`.
        let s0 = self.speed() * (1.0 + 1e-12);
        // The hold ball is about the vertex `q`, `self.off` from `E(t)`: a point `rv` or more
        // from `q` is `rv - off` or more from `E(t)`, one within `hold` of `q` is within
        // `hold + off` of it.
        let near = rv - self.off;
        let lo = 2.0 * near / (s0 + (s0 * s0 + 2.0 * m * near).sqrt()) * (1.0 - 1e-12);
        // The angles' own rounding, about the vertex's parameter.
        let turn = 64.0 * f64::EPSILON * (1.0 + self.t.abs()) + rounding;
        let wraps = self.kind == Kind::Ellipse && hi + off + turn >= PI;
        if lo.is_nan()
            || hi.is_nan()
            || !rounding.is_finite()
            || lo >= hi
            || off + turn >= lo
            || wraps
        {
            return false;
        }
        let h = |tau: f64| {
            let [(ct, st), _, _] = self.kind.basis(self.t + tau);
            (self.o - c).dot(n) + an * ct + bn * st
        };
        let ends = [h(lo), h(hi), h(-lo), h(-hi)];
        ends.iter().all(|&x| x > slack) || ends.iter().all(|&x| x < -slack)
    }

    /// Whether `|E - c|` grows away from the vertex at every point of an ellipse within
    /// `hold` of it and at least `rv` from it (row `PF2062`, widened 12-08); `false` for the
    /// open conics (a disc's rim is held beside an ellipse only).
    ///
    /// Let `g(tau) = (E - c) . E'` at `t + tau`, half the derivative of `|E - c|^2`: the
    /// distance grows away from the vertex where `g > 0` for `tau > 0` and `g < 0` for
    /// `tau < 0`. Each of `E'`, `E''`, `E'''` is at most `m = max(|A|, |B|)` long and
    /// `|E - c| <= |o - c| + m`, so `|g''| = |3 E' . E'' + (E - c) . E'''|` is at most
    /// `G = 3 m^2 + (|o - c| + m) m`, and `g(tau) >= g(0) + g1 tau - G tau^2 / 2` for
    /// `tau > 0`, `g1 = g'(0)` (and `-g(-tau)` likewise with `-g(0)`): a concave bound, least
    /// at an end of any interval. The hold ball is about the vertex `q`, `self.off` from `E(t)`:
    /// a point at least `rv` from `q` has `|tau| >= (rv - off) / m` (refused if that is not
    /// positive); one within `hold` of `q` has `|tau| <= pi (hold + off) / (2 b)`, `b` the lesser semi-axis (a chord
    /// over `tau` is at least `2 b sin(|tau| / 2)`, at least `2 b |tau| / pi` for
    /// `|tau| <= pi`). The bound is asked at both ends on both sides, less a slack for the
    /// rounding of `g(0)`, `g1` and `t`.
    pub(super) fn grows_from(&self, c: Point3, rv: f64, hold: f64) -> bool {
        if self.kind != Kind::Ellipse {
            return false;
        }
        let (la, lb) = (self.a.length(), self.b.length());
        let (m, least) = (la.max(lb), la.min(lb));
        if least.is_nan() || least <= 0.0 {
            return false;
        }
        let (st, ct) = fmath::sin_cos(self.t);
        let e = self.p - c;
        let d1 = self.b * ct - self.a * st;
        let d2 = (self.a * ct + self.b * st) * -1.0;
        let g0 = e.dot(d1);
        let g1 = d1.dot(d1) + e.dot(d2);
        let reach = (self.o - c).length() + m;
        let big_g = (3.0 * m * m + reach * m) * (1.0 + 1e-12);
        let slack = 64.0 * f64::EPSILON * (reach * m + m * m);
        // The hold ball is about the vertex, `self.off` from `E(t)` (see `rises_from`).
        let lo = (rv - self.off) / m;
        let hi = FRAC_PI_2 * (hold + self.off) / least;
        if lo.is_nan() || hi.is_nan() || lo <= 0.0 || lo >= hi || hi > PI {
            return false;
        }
        let bound = |sign: f64, tau: f64| sign * g0 + g1 * tau - 0.5 * big_g * tau * tau - slack;
        [1.0, -1.0]
            .iter()
            .all(|&sign| bound(sign, lo) > 0.0 && bound(sign, hi) > 0.0)
    }
}
