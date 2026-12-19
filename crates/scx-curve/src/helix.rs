// Written for solidcorex. Apache-2.0.
//! [`helix`]: a helix, or a conical helix, as a cubic B-spline within a millionth of its size
//! of the exact helix (PF5832, the pin's #33821), and [`place`]: where a helix wound on a
//! cylinder or cone face lies.
//!
//! **The route is the pin's** (pin-shape): the spiral is interpolated at equal angles with its
//! exact end tangents (`nurbs::spiral::approx_spiral`, SMLib's `N_CrvApproxSpiral`): from
//! `8 turns` spans, grown while the largest radial deviation at the span midpoints is past
//! the tolerance, up to 994 spans; past that, re-interpolated at more equal-angle spans,
//! scaled by the fourth root of twice the deviation over the tolerance (a cubic's deviation
//! falls as `spans^-4`), up to [`SPAN_LIMIT`] (`BSplineCurve::create_helix_segment`). Both
//! loops refine by the fit's own measured error until it is within the tolerance: the pin's
//! adaptive refinement by a stated error, not a retry after a refusal. The fit's deviation
//! from the exact helix is then checked by sampling (`primitive::api_curves::create_helix`):
//! the result is [`Basis::Sampled`] owing [`Owed::HelixFit`], its Prove arm `pending` (scx's
//! certified fit, `scx_nurbs::fit::fit_within`, stops at 4096 control points; a helix of 124
//! turns needs about 7000 spans).
//!
//! | pin | here |
//! |---|---|
//! | `solidcore_ops::curve::helix`, `HELIX_MAX_TURNS` | [`helix`], [`MAX_TURNS`] (its map a [`Frame`]: the only maps it is given are a placement's) |
//! | `primitive::api_curves::create_helix`, `HelixParams` | [`helix`]: the domain checks and the sampled deviation check |
//! | `BSplineCurve::create_helix_segment` | `segment`: the spans^-4 rescale past the fitter's cap |
//! | `nurbs::spiral::approx_spiral`, `Spiral::{radius_at, point_at, deriv_at}` | `approx_spiral`, `Spiral` |
//! | `cad_geom::helix::helix_tolerance` | [`helix_tolerance`] |
//! | `kernel-solidcore` `helix_curve` | [`place::HelixPlacement::helix`] |

use std::sync::Arc;

use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_nurbs::fit::{End, FitError, interpolate_on};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

use crate::{Curve, CurveError};

pub mod place;

/// The most turns [`helix`] takes: the pin's `solidcore_ops::curve::HELIX_MAX_TURNS`, under
/// its kernel constructor's bound (994 spans of 8 per turn, 124.25).
pub const MAX_TURNS: f64 = 124.0;

/// The kernel's least height, radius and turns (the pin's `create_helix`: its model
/// tolerance, `1e-7`).
const LEAST: f64 = 1.0e-7;

/// The largest coordinate an input may reach (the pin's `solidcore_ops::sweep::MAX_COORD`).
const MAX_COORD: f64 = 1.0e9;

/// The fitter's tolerance floor (the pin's `10 * NL_MTOL`).
const LEAST_TOLERANCE: f64 = 1.0e-6;

/// The interpolation's span cap before the rescale (the pin's `NL_CCPLIM - 6`).
const FIT_SPANS: usize = 994;

/// The most spans the rescale gives (the pin's `HELIX_SPAN_LIMIT`).
pub const SPAN_LIMIT: usize = 1 << 16;

const TAU: f64 = core::f64::consts::TAU;

/// The chord tolerance a helix of `height` and radii `radius_start` and `radius_end` is made to:
/// a millionth of its largest size, at least 1e-6 (the pin's `cad_geom::helix::helix_tolerance`).
#[must_use]
pub fn helix_tolerance(height: f64, radius_start: f64, radius_end: f64) -> f64 {
    (height.max(radius_start).max(radius_end) * 1.0e-6).max(1.0e-6)
}

/// A helix about `+z` of its frame from `(radius_start, 0, 0)`, rising `height` over `turns`
/// turns, its radius going linearly to `radius_end`, anticlockwise about `+z` when
/// `right_handed`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixSpec {
    /// The rise along `+z`.
    pub height: f64,
    /// The radius at the start.
    pub radius_start: f64,
    /// The radius at the end.
    pub radius_end: f64,
    /// The turns.
    pub turns: f64,
    /// Anticlockwise about `+z` as it rises.
    pub right_handed: bool,
}

/// A helix made by [`helix`].
#[derive(Debug, Clone, PartialEq)]
pub struct Helix {
    /// The cubic B-spline, in the world.
    pub curve: Curve,
    /// The largest deviation from the exact helix the sampling found.
    pub deviation: f64,
    /// The tolerance it was made to ([`helix_tolerance`]).
    pub tolerance: f64,
    /// [`Basis::Sampled`] owing [`Owed::HelixFit`]: the deviation is sampled, not bounded.
    pub basis: Basis,
}

/// Why [`helix`] makes no helix.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum HelixError {
    /// A number is not finite or is past the coordinate bound, a height or radius not above
    /// the kernel's least (1e-7), or turns not above it or past [`MAX_TURNS`] (the pin's
    /// `Error::Argument`).
    Argument,
    /// Fewer turns than one span of the fit holds (an eighth of a turn, less a rounding): the
    /// fit has a single point (the pin's `NurbsFailure::Input`).
    TooFewTurns,
    /// The interpolation failed.
    Fit(FitError),
    /// The curve could not be built or evaluated.
    Nurbs(NurbsError),
    /// The frame's map could not carry the curve.
    Map(CurveError),
    /// The fit's sampled deviation from the exact helix is past its tolerance (the pin's
    /// `HelixDeviates`).
    Deviates {
        /// The deviation found.
        deviation: f64,
        /// The tolerance.
        tolerance: f64,
    },
}

impl core::fmt::Display for HelixError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Argument => f.write_str(
                "the helix: a height, radius or turn count out of range, or a number not finite",
            ),
            Self::TooFewTurns => f.write_str("the helix has too few turns for one span"),
            Self::Fit(e) => write!(f, "the helix's fit: {e}"),
            Self::Nurbs(e) => write!(f, "the helix's curve: {e}"),
            Self::Map(e) => write!(f, "the helix's frame: {e}"),
            Self::Deviates {
                deviation,
                tolerance,
            } => write!(
                f,
                "the helix's fit is {deviation:e} from the helix, past its tolerance {tolerance:e}"
            ),
        }
    }
}

impl std::error::Error for HelixError {}

impl HelixError {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Argument => "helix_argument",
            Self::TooFewTurns => "helix_too_few_turns",
            Self::Fit(_) => "helix_fit",
            Self::Nurbs(_) => "helix_nurbs",
            Self::Map(_) => "helix_map",
            Self::Deviates { .. } => "helix_deviates",
        }
    }
}

impl From<FitError> for HelixError {
    fn from(e: FitError) -> Self {
        Self::Fit(e)
    }
}

impl From<NurbsError> for HelixError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// The spiral being interpolated (the pin's `nurbs::spiral::Spiral`).
#[derive(Debug, Clone, Copy)]
struct Spiral {
    /// 1 right-handed, -1 left.
    rl: f64,
    h: f64,
    r0: f64,
    r1: f64,
    turns: f64,
}

impl Spiral {
    /// The whole angle swept.
    fn sweep(&self) -> f64 {
        TAU * self.turns
    }

    /// The radius at the angle `theta` (`ST_GetSpiralAngle`).
    fn radius_at(&self, theta: f64) -> f64 {
        (self.r0 * (self.sweep() - theta) + self.r1 * theta) / self.sweep()
    }

    /// The point at the angle `theta`, clamped to the end angle (`ST_GetPointAtAngle`).
    fn point_at(&self, theta: f64) -> [f64; 3] {
        let theta = theta.min(self.sweep());
        let (sin, cos) = (fmath::sin(theta), fmath::cos(theta));
        let r = self.radius_at(theta);
        [r * cos, self.rl * r * sin, self.h * theta / self.sweep()]
    }

    /// `dP/dtheta` at the angle `theta`, clamped to the end angle, scaled by the whole sweep
    /// into the fit's `[0, 1]` (`ST_GetPointAtAngleD`, then `N_CrvApproxSpiral`'s scaling).
    fn tangent_at(&self, theta: f64) -> [f64; 3] {
        let theta = theta.min(self.sweep());
        let (sin, cos) = (fmath::sin(theta), fmath::cos(theta));
        let r = self.radius_at(theta);
        let rdfun = (self.r1 - self.r0) / self.sweep();
        let d = [
            -r * sin + rdfun * cos,
            self.rl * (r * cos + rdfun * sin),
            self.h / self.sweep(),
        ];
        d.map(|v| v * self.sweep())
    }
}

/// An interpolation of the spiral and its largest radial deviation at the span midpoints.
struct Fit {
    curve: NurbsCurve<3>,
    spans: usize,
    deviation: f64,
}

/// The spiral interpolated at `spans + 1` equal angles with its exact end tangents, on the
/// uniform parameters, its knots the parameters (the pin's `cubic_spline_interp`), and the
/// largest radial deviation at the span midpoints (each paired with the spiral point at the
/// same height).
#[allow(clippy::cast_precision_loss)] // a span count
fn interpolated(sp: &Spiral, spans: usize) -> Result<Fit, HelixError> {
    if spans == 0 {
        return Err(HelixError::TooFewTurns);
    }
    let n = spans as f64;
    let d_theta = sp.sweep() / n;
    let mut points = Vec::with_capacity(spans + 1);
    points.push([sp.r0, 0.0, 0.0]);
    let mut angle = 0.0;
    for _ in 0..spans {
        angle += d_theta;
        points.push(sp.point_at(angle));
    }
    let t: Vec<f64> = (0..=spans).map(|i| i as f64 / n).collect();
    let mut knots = vec![0.0; 4];
    knots.extend(t.iter().skip(1).take(spans.saturating_sub(1)).copied());
    knots.extend([1.0; 4]);
    let knots = KnotVector::new(3, knots)?;
    let start = End::Tangent {
        d1: sp.tangent_at(0.0),
    };
    let end = End::Tangent {
        d1: sp.tangent_at(sp.sweep()),
    };
    let curve = interpolate_on(&knots, &points, &t, &start, &end)?.into_curve()?;
    // the goodness of fit: the radial deviation at each span's middle
    let mut deviation = 0.0_f64;
    for w in t.windows(2) {
        let [a, b] = w else { continue };
        let [cx, cy, cz] = curve.point(0.5 * (a + b), Approach::Below)?;
        let [dx, dy, _] = sp.point_at(cz * sp.sweep() / sp.h);
        let off = (fmath::hypot(cx, cy) - fmath::hypot(dx, dy)).abs();
        deviation = deviation.max(off);
    }
    Ok(Fit {
        curve,
        spans,
        deviation,
    })
}

/// The pin's `approx_spiral` fitting to `tolerance`: from `(8 turns + 0.99)` spans (truncated),
/// grown by `spans min(1, deviation / tolerance)` (at least one) while the deviation is not
/// below the tolerance, the growth capped at [`FIT_SPANS`]; at the cap the fit stands as it
/// is. Refinement by the fit's own measured error, as the pin's.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
fn approx_spiral(sp: &Spiral, tolerance: f64) -> Result<Fit, HelixError> {
    let tolerance = tolerance.max(LEAST_TOLERANCE);
    // `(int)(8 * NumTurns + 0.99)`: positive and below 1000 for the turns taken
    let mut spans = (8.0 * sp.turns + 0.99) as usize;
    loop {
        let fit = interpolated(sp, spans)?;
        if fit.deviation < tolerance || spans >= FIT_SPANS {
            return Ok(fit);
        }
        let factor = (fit.deviation / tolerance).min(1.0);
        let grow = ((spans as f64 * factor) as usize).max(1);
        spans = (spans + grow).min(FIT_SPANS);
    }
}

/// The pin's `create_helix_segment`: [`approx_spiral`], then, while its deviation is not below
/// the tolerance and its spans are under [`SPAN_LIMIT`], re-interpolated at the spans scaled
/// by `(2 deviation / tolerance)^(1/4)` (at least one more): the cubic's deviation falls as
/// `spans^-4`, and half the tolerance is the target since only the span midpoints are measured.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
fn segment(sp: &Spiral, tolerance: f64) -> Result<Fit, HelixError> {
    let tolerance = tolerance.max(LEAST_TOLERANCE);
    let mut fit = approx_spiral(sp, tolerance)?;
    while !fit.deviation.is_nan() && fit.deviation >= tolerance && fit.spans < SPAN_LIMIT {
        let scale = (2.0 * fit.deviation / tolerance).sqrt().sqrt();
        let next = ((fit.spans as f64 * scale).ceil() as usize)
            .max(fit.spans + 1)
            .min(SPAN_LIMIT);
        fit = interpolated(sp, next)?;
    }
    Ok(fit)
}

/// The helix `spec` describes about `+z` of `frame`, from its x axis, as a cubic B-spline
/// within [`helix_tolerance`] of the exact helix (the pin's `solidcore_ops::curve::helix` over
/// `create_helix`; the [module](self)'s route). The deviation is checked at
/// `max(1024, min(20000, 200 turns + 16)) + 1` parameters, each curve point paired with the
/// helix point at the same height: sampled, so the result owes [`Owed::HelixFit`].
///
/// # Errors
///
/// [`HelixError::Argument`] for a number not finite or past the coordinate bound (1e9), a
/// height or radius not above 1e-7, or turns not above 1e-7 or past [`MAX_TURNS`];
/// [`HelixError::TooFewTurns`] for under an eighth of a turn; [`HelixError::Deviates`] where
/// the sampled deviation is past the tolerance; the fit's and the curve's own.
#[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
pub fn helix(frame: &Frame, spec: &HelixSpec) -> Result<Helix, HelixError> {
    let HelixSpec {
        height,
        radius_start,
        radius_end,
        turns,
        right_handed,
    } = *spec;
    let numbers = [height, radius_start, radius_end, turns];
    if !numbers
        .iter()
        .all(|x| x.is_finite() && x.abs() <= MAX_COORD)
        || turns > MAX_TURNS
        || numbers.iter().any(|&x| x < LEAST)
    {
        return Err(HelixError::Argument);
    }
    let tolerance = helix_tolerance(height, radius_start, radius_end);
    let sp = Spiral {
        rl: if right_handed { 1.0 } else { -1.0 },
        h: height,
        r0: radius_start,
        r1: radius_end,
        turns,
    };
    let fit = segment(&sp, tolerance)?;

    // The tolerance as a hard contract, checked by sampling: the pin's `create_helix`.
    let samples = ((200.0 * turns) as i64 + 16).clamp(1024, 20_000);
    let domain = fit.curve.domain();
    let (lo, span) = (domain.min(), domain.max() - domain.min());
    let mut deviation = 0.0_f64;
    for i in 0..=samples {
        let u = lo + span * (i as f64 / samples as f64);
        let [cx, cy, cz] = fit.curve.point(u, Approach::Below)?;
        let theta = (cz * sp.sweep() / height).clamp(0.0, sp.sweep());
        let r = (radius_start * (sp.sweep() - theta) + radius_end * theta) / sp.sweep();
        let (ex, ey, ez) = (
            r * fmath::cos(theta),
            sp.rl * r * fmath::sin(theta),
            height * theta / sp.sweep(),
        );
        let (dx, dy, dz) = (cx - ex, cy - ey, cz - ez);
        deviation = deviation.max((dx * dx + dy * dy + dz * dz).sqrt());
    }
    if deviation > tolerance {
        return Err(HelixError::Deviates {
            deviation,
            tolerance,
        });
    }
    let local = Curve::Nurbs(Arc::new(fit.curve));
    let (curve, _) = local
        .transformed(&frame.to_affine())
        .map_err(HelixError::Map)?;
    Ok(Helix {
        curve,
        deviation,
        tolerance,
        basis: Basis::Sampled {
            owed: Owed::HelixFit,
        },
    })
}

#[cfg(test)]
mod tests;
