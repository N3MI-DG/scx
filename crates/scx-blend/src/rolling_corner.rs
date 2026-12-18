// Written for solidcorex. Apache-2.0.
//! The rolling-ball corner's exact geometry (row `PF5190`, Brett D62 12-17; beyond the pin,
//! which refuses the corner as `CornerUnsupported`): where three concave rounds of one radius
//! `r` meet at a square saddle vertex with the three convex edges between them left sharp
//! (the user case `three_square`), the corner a ball of radius `r` leaves when it rolls
//! everywhere it fits. This module is its geometry, evaluated in closed form and tested on its
//! own. No blend builds it: the closing carries the three sharp edges on into the corner as
//! creases, so [`crate::CornerChoice::RollingBall`] refuses the saddle by name (row `PF5508`,
//! Brett D65 12-18, [`RollingBallWhy::SharpEdge`]) and the setback corner fills it; the
//! evaluator stays as the truth for a creased option, should one be asked.
//!
//! **Frame.** `s_k = (p - at) · e_k`, the `e_k` unit and square, each along a convex edge into
//! the open side. The solid near the vertex is "at most one `s_k` positive": the three
//! wedges `{s_i <= 0, s_j <= 0}`. Round `k` runs along `-e_k` between the planes `s_i = 0`
//! and `s_j = 0` (`(i, j, k)` a rotation of `(0, 1, 2)`).
//!
//! **The centres.** A ball fits where its centre `c` keeps `c_i+^2 + c_j+^2 >= r^2` for every
//! pair (its distance to each wedge). The fitting set `C` has three ridges, one per round:
//! the line `(r, r, t)`, `t <= 0` (in `(i, j, k)`), the round's axis, and on from there the
//! quarter ellipse `R(tau) = (a, a, tau)`, `a = sqrt(r^2 - tau^2)`, `tau` in `[0, r/sqrt2]`,
//! where the two cylinders `c_i^2 + c_k^2 = r^2` and `c_j^2 + c_k^2 = r^2` meet. The three
//! ellipses end at `C`'s vertex `V = at + r/sqrt2 (e_0 + e_1 + e_2)`, the corner ball's centre.
//!
//! **The faces** (the closing's boundary: the points at distance `r` from `C`):
//! - each round's cylinder about its axis, cut where the later balls cover it ([`RollingCorner::trim`]);
//! - the sphere about `V`, which touches each convex edge at `r/sqrt2` from the vertex
//!   ([`RollingCorner::touch`]): each sharp edge ends there;
//! - two pipe sheets per round, the envelope of the balls along its ellipse
//!   ([`RollingCorner::pipe_point`]). Each is a curved triangle: along the convex edge from
//!   the round's rail end `e_j r` to the sphere's touch `e_j r/sqrt2` (a sharp edge with the
//!   next round's sheet), a crease with the cylinder, and the circle where the last ball,
//!   the corner ball, ends the pipe, along which the sheet runs tangent into the sphere.
//!
//! The ellipse's curvature at the round's end is `sqrt2 / r`, more than `1 / r`, so its pipe
//! folds back on the side facing the material: there the cylinder's own balls cover it,
//! and the pipe stays outermost only in the sheets beside the convex edges, which widen
//! towards the corner ball. The sheets and the cylinder meet in a crease, and so do the
//! cylinder and the sphere: on the round's mid-line at
//! `t = r (1/sqrt2 - sqrt(1 - 2 (sqrt2 - 1)^2)) = -0.10336 r`, the normals
//! `acos(2 - sqrt2)` = 54.14 degrees apart. The sheets run into the sphere smoothly.
//!
//! **The cylinder's cut** ([`RollingCorner::trim`]). On the ruling at angle `theta` (0 on the
//! plane `s_i = 0`, `pi/2` on `s_j = 0`) the ball at `R(tau)` covers the ruling between
//! `tau -+ sqrt(r^2 - h)`, `h` the ruling's squared distance from `R(tau)` across the axis.
//! The family is continuous and starts as the one point `t = 0` at `tau = 0`, so the covered
//! part is the interval from the least lower end, `g(tau) = tau - sqrt(r^2 - h(tau))`, up to
//! 0: the cylinder ends at `min g`. `g` falls from 0 (its slope at `tau = 0+` is
//! `1 - sqrt(cos theta + sin theta)`), so the least is either at `V` (`tau = r/sqrt2`: the
//! sphere cuts) or where `g' = 0` (the pipe's envelope cuts, its characteristic circle
//! through the ruling). The second is found by bisection on the sign of `g'` (one sign change
//! on `(0, r/sqrt2)`, the tests' dense scan agreeing to 1e-9 r at every ruling read). The
//! rulings the sphere cuts are those between the triple angle `theta*` and `pi/2 - theta*`
//! ([`RollingCorner::triple`], 0.58526 rad), where cylinder, pipe and sphere meet.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// Why a corner has no rolling-ball geometry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RollingCornerError {
    /// The three edge directions are not unit and square to each other.
    NotSquare,
    /// The radius is not positive and finite.
    Radius,
}

impl core::fmt::Display for RollingCornerError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotSquare => "the corner's convex edges are not square to each other",
            Self::Radius => "the rounds' radius is not positive",
        })
    }
}

impl core::error::Error for RollingCornerError {}

/// What cuts a round's cylinder on one ruling.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TrimBy {
    /// The corner ball's sphere about `V`.
    Sphere,
    /// The pipe sheet: the ball at `R(tau)` on the round's ellipse, its characteristic
    /// circle through the ruling.
    Pipe {
        /// The ball's place on the ellipse, its `e_k` component (`0 < tau < r/sqrt2`).
        tau: f64,
    },
}

/// Where a round's cylinder ends on one ruling ([`RollingCorner::trim`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Trim {
    /// The end's `e_k` component, `t <= 0`.
    pub t: f64,
    /// The end point.
    pub point: Point3,
    /// What cuts it there.
    pub by: TrimBy,
}

/// The rolling-ball corner at a square saddle vertex of three concave rounds (module doc).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RollingCorner {
    at: Point3,
    axes: [Vec3; 3],
    r: f64,
}

/// How far from unit and square the axes may be: a few units in the last place of a unit
/// vector's products.
const SQUARE: f64 = 1e-12;

fn sq(x: f64) -> f64 {
    x * x
}

/// The rulings' slope sign at `phi` (`tau = r sin phi`) for the unit radius:
/// `2 cos phi sqrt(1 - h) + h'`, the sign of `g'`. Positive where no ball reaches the ruling.
fn slope(cs: f64, sn: f64, phi: f64) -> f64 {
    let (s, c) = fmath::sin_cos(phi);
    let d = 1.0 - c;
    let room = 1.0 - sq(d - cs) - sq(d - sn);
    if !(room > 0.0) {
        return 1.0;
    }
    2.0 * c * room.sqrt() + s * (4.0 * d - 2.0 * (cs + sn))
}

/// The lower end `g` for the unit radius: `tau - sqrt(1 - h)`.
fn lower(cs: f64, sn: f64, phi: f64) -> f64 {
    let (s, c) = fmath::sin_cos(phi);
    let d = 1.0 - c;
    let room = (1.0 - sq(d - cs) - sq(d - sn)).max(0.0);
    s - room.sqrt()
}

/// The last `phi` in `(0, pi/4]`, by bisection, at which `neg` holds, `neg(0)` taken to hold
/// and `neg(pi/4)` not: halving until the interval stops shrinking.
fn crossing(mut neg: impl FnMut(f64) -> bool, top: f64) -> f64 {
    let (mut lo, mut hi) = (0.0_f64, top);
    loop {
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) {
            return lo;
        }
        if neg(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
}

const QUARTER: f64 = core::f64::consts::FRAC_PI_4;

impl RollingCorner {
    /// The corner at `at`, its convex edges along `axes` (unit, square, into the open side),
    /// its rounds of radius `r`.
    ///
    /// # Errors
    /// [`RollingCornerError::NotSquare`] or [`RollingCornerError::Radius`].
    pub fn new(at: Point3, axes: [Vec3; 3], r: Length) -> Result<Self, RollingCornerError> {
        let r = r.mm();
        if !(r > 0.0 && r.is_finite()) {
            return Err(RollingCornerError::Radius);
        }
        let [a, b, c] = axes;
        let unit = |v: Vec3| (v.dot(v) - 1.0).abs() <= SQUARE;
        let square = |u: Vec3, v: Vec3| u.dot(v).abs() <= SQUARE;
        if !(unit(a) && unit(b) && unit(c) && square(a, b) && square(b, c) && square(c, a)) {
            return Err(RollingCornerError::NotSquare);
        }
        Ok(Self { at, axes, r })
    }

    /// The rounds' radius.
    #[must_use]
    pub fn radius(&self) -> Length {
        Length::from_mm(self.r)
    }

    /// `(e_i, e_j, e_k)` for round `k` (taken mod 3).
    fn frame(&self, k: usize) -> (Vec3, Vec3, Vec3) {
        let [a, b, c] = self.axes;
        match k % 3 {
            0 => (b, c, a),
            1 => (c, a, b),
            _ => (a, b, c),
        }
    }

    /// The point `s_i e_i + s_j e_j + s_k e_k` from the vertex, in round `k`'s frame.
    fn point(&self, k: usize, s: [f64; 3]) -> Point3 {
        let (ei, ej, ek) = self.frame(k);
        let [x, y, z] = s;
        self.at + ei * x + ej * y + ek * z
    }

    /// `V`, the corner ball's centre: `r/sqrt2` along every edge direction.
    #[must_use]
    pub fn centre(&self) -> Point3 {
        let h = self.r * core::f64::consts::FRAC_1_SQRT_2;
        self.point(2, [h, h, h])
    }

    /// Where the corner sphere touches convex edge `k` (taken mod 3), `r/sqrt2` from the
    /// vertex: the sharp edge ends there.
    #[must_use]
    pub fn touch(&self, k: usize) -> Point3 {
        let (_, _, ek) = self.frame(k);
        self.at + ek * (self.r * core::f64::consts::FRAC_1_SQRT_2)
    }

    /// `R(tau)`, round `k`'s ridge ellipse, `tau` in `[0, r/sqrt2]`: `(a, a, tau)`,
    /// `a = sqrt(r^2 - tau^2)`.
    #[must_use]
    pub fn ridge(&self, k: usize, tau: f64) -> Point3 {
        let a = (self.r * self.r - tau * tau).max(0.0).sqrt();
        self.point(k, [a, a, tau])
    }

    /// The point of round `k`'s cylinder on the ruling at `theta` (0 on the plane `s_i = 0`,
    /// `pi/2` on `s_j = 0`), `t` along `e_k`.
    #[must_use]
    pub fn round_point(&self, k: usize, theta: f64, t: f64) -> Point3 {
        let (sn, cs) = fmath::sin_cos(theta);
        self.point(k, [self.r * (1.0 - cs), self.r * (1.0 - sn), t])
    }

    /// Where round `k`'s cylinder ends on the ruling at `theta` in `[0, pi/2]` (module doc).
    #[must_use]
    pub fn trim(&self, k: usize, theta: f64) -> Trim {
        let (sn, cs) = fmath::sin_cos(theta);
        let (t, by) = if !(slope(cs, sn, QUARTER) > 0.0) {
            (lower(cs, sn, QUARTER), TrimBy::Sphere)
        } else if !(cs > 0.0 && sn > 0.0) {
            // on a plane the ball family only touches the ruling at its end
            (0.0, TrimBy::Pipe { tau: 0.0 })
        } else {
            let phi = crossing(|p| slope(cs, sn, p) < 0.0, QUARTER);
            (
                lower(cs, sn, phi),
                TrimBy::Pipe {
                    tau: self.r * fmath::sin_cos(phi).0,
                },
            )
        };
        let t = t * self.r;
        Trim {
            t,
            point: self.round_point(k, theta, t),
            by,
        }
    }

    /// `theta*` in `(0, pi/4)`: the ruling where the cylinder's cut passes from the pipe to
    /// the sphere, the point where cylinder, pipe sheet and sphere meet (the same on every
    /// round and at `pi/2 - theta*`; it does not scale with `r`).
    #[must_use]
    pub fn triple(&self) -> f64 {
        crossing(
            |th| {
                let (sn, cs) = fmath::sin_cos(th);
                slope(cs, sn, QUARTER) > 0.0
            },
            QUARTER,
        )
    }

    /// The point of round `k`'s pipe at `tau` and angle `psi` about the ellipse: `R(tau) + r
    /// n`, `n = cos psi m + sin psi w` square to the ellipse, `m` from `R` towards the convex
    /// edges' plane bisector (`-(a, a, 2 tau)`, normalised), `w = (e_j - e_i)/sqrt2`. The sheet
    /// at the convex edge along `e_j` runs up to `psi = asin(a / (r sqrt2))`, where it lies on
    /// that edge; the other sheet is its mirror, `-psi`.
    #[must_use]
    pub fn pipe_point(&self, k: usize, tau: f64, psi: f64) -> Point3 {
        let r = self.r;
        let a = (r * r - tau * tau).max(0.0).sqrt();
        let (sp, cp) = fmath::sin_cos(psi);
        let m = (2.0 * a * a + 4.0 * tau * tau).sqrt();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let n = [
            -cp * a / m - sp * w,
            -cp * a / m + sp * w,
            -cp * 2.0 * tau / m,
        ];
        let [x, y, z] = n;
        self.point(k, [a + r * x, a + r * y, tau + r * z])
    }

    /// `asin(a / (r sqrt2))`: the pipe angle at `tau` where round `k`'s sheet lies on the
    /// convex edge along `e_j` (at `e_j a`, from the vertex).
    #[must_use]
    pub fn edge_angle(&self, tau: f64) -> f64 {
        let a = (self.r * self.r - tau * tau).max(0.0).sqrt();
        fmath::asin(a / (self.r * core::f64::consts::SQRT_2))
    }

    /// The pipe angle `psi` of `p` about round `k`'s ellipse at `tau` ([`Self::pipe_point`]'s
    /// inverse for a point of that ball's characteristic circle).
    #[must_use]
    pub fn pipe_angle(&self, k: usize, tau: f64, p: Point3) -> f64 {
        let (ei, ej, ek) = self.frame(k);
        let a = (self.r * self.r - tau * tau).max(0.0).sqrt();
        let n = p - self.ridge(k, tau);
        let m = (2.0 * a * a + 4.0 * tau * tau).sqrt();
        let along = -(n.dot(ei) * a + n.dot(ej) * a + n.dot(ek) * 2.0 * tau) / m;
        let across = (n.dot(ej) - n.dot(ei)) * core::f64::consts::FRAC_1_SQRT_2;
        fmath::atan2(across, along)
    }
}

/// Why the rolling ball's corner is not built at a vertex ([`crate::FillError::RollingBall`],
/// rows `PF5190`, `PF5508`; Brett D65, D66 12-18): decided before anything is built
/// (`classify`), each naming the setback corner ([`crate::CornerChoice::Setback`]), which
/// builds where the ball does not.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RollingBallWhy {
    /// The corner's construction is not the ball's: the ball's corners are the sphere of
    /// equal rounds, the suitcase's torus, the swept turn's horn torus and mixed rounds'
    /// passes ([`crate::CornerChoice::RollingBall`]); here the rounds of one radius meet
    /// where none of those builds (an apex the table sets back, a chord among them).
    /// `Unsupported`.
    Shape,
    /// A sharp edge of the rounds' convexity enters the corner (a turn about it, or rounds
    /// meeting beside it, the concave saddle among them): the ball cannot round it and would
    /// carry it on into the corner as a crease (row `PF5508`, Brett D65 12-18).
    /// `Unsupported`.
    SharpEdge,
    /// The rounds' radii differ where no single ball meets them all (not the suitcase: an
    /// equal pair beside a round at least twice their radius and square to both, or of the
    /// other convexity): row `PF5508`, Brett D66 12-18; a variable ball is row `PF5525`.
    /// `Unsupported`.
    UnequalRadii,
}

impl RollingBallWhy {
    /// The kind.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Shape | Self::SharpEdge | Self::UnequalRadii => ErrorKind::Unsupported,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Shape => "rolling_ball_shape",
            Self::SharpEdge => "rolling_ball_sharp_edge",
            Self::UnequalRadii => "rolling_ball_unequal_radii",
        }
    }
}

impl fmt::Display for RollingBallWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Shape => {
                "no rolling ball builds this corner (it builds the sphere of equal rounds, the \
                 suitcase, the swept turn and mixed rounds); choose the setback corner"
            }
            Self::SharpEdge => {
                "a sharp edge enters the corner, which the ball would carry on as a crease; \
                 choose the setback corner"
            }
            Self::UnequalRadii => {
                "the rounds' radii differ and no single ball meets them all; choose the setback \
                 corner"
            }
        })
    }
}

#[cfg(test)]
mod tests;
