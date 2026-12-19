// Written for solidcorex. Apache-2.0.
//! The app's input checks on loose profile pieces, and the chord that may stand for a stray
//! cubic (PF5068, research 107 slice S1): SolidCraft's `cad_geom::profile` at 22d4cd3e4c.
//!
//! These are policy on loose values, before the kernel sees them: coordinates no larger than
//! the caller's `max_abs`, no collapsed curve, an arc's radius, start and sweep in range, a
//! conic weight in range. scx-planar's `Segment::from_loose` decides what the kernel builds;
//! these checks are the app's stricter limits, now in one place.
//!
//! | SolidCraft at 22d4cd3e4c (`cad_geom::profile`, `cad_geom::sketch`) | here |
//! |---|---|
//! | `bezier(pts) -> Option<Seg2>` | [`Seg2::bezier`] (typed [`ProfileError::BezierDegree`]) |
//! | `coordinates(values, max_abs) -> Result<(), &str>` | [`check_coordinates`] ([`ProfileError::Coordinate`]) |
//! | `controls`, `require` | private `controls`; `require` is `?` on a typed error |
//! | `Seg2Geom::check(max_abs)`, `sketch::check_arc` | [`Seg2::check`]: one typed cause per message |
//! | `sketch::MIN_POSITIVE`, `MAX_WEIGHT` | [`MIN_POSITIVE`], [`MAX_WEIGHT`] (the pin's constants) |
//! | `cubic_cleanup_chord`, `cubic_near_chord` | [`cubic_cleanup_chord`], private `cubic_near_chord` (whole) |

use core::f64::consts::TAU;

use scx_num::vector2d::Point2;

use crate::seg::{Bezier, MAX_BEZIER_DEGREE, ProfileError, Seg2};

/// Smallest radius, conic weight or absolute sweep [`Seg2::check`] accepts (the pin's
/// `sketch::MIN_POSITIVE`).
pub const MIN_POSITIVE: f64 = 1e-12;

/// Largest conic weight [`Seg2::check`] accepts (the pin's `MAX_WEIGHT`).
pub const MAX_WEIGHT: f64 = 1e12;

/// Largest absolute start angle of an arc [`Seg2::check`] accepts, in radians (the pin's
/// `check_arc` limit).
const MAX_START: f64 = 1e6;

/// Every value finite and at most `max_abs` in size: [`Seg2::check`]'s rule for coordinates,
/// which a section applies to its planes and contacts too.
///
/// # Errors
///
/// [`ProfileError::Coordinate`] for a value that is not finite or is larger than `max_abs`.
pub fn check_coordinates(
    values: impl IntoIterator<Item = f64>,
    max_abs: f64,
) -> Result<(), ProfileError> {
    if values
        .into_iter()
        .all(|v| v.is_finite() && v.abs() <= max_abs)
    {
        Ok(())
    } else {
        Err(ProfileError::Coordinate)
    }
}

/// The controls' coordinates in range, and not all one point.
fn controls(points: &[Point2], max_abs: f64) -> Result<(), ProfileError> {
    check_coordinates(points.iter().flat_map(|p| [p.x, p.y]), max_abs)?;
    let Some((first, rest)) = points.split_first() else {
        return Err(ProfileError::Collapsed);
    };
    if rest.iter().any(|p| p != first) {
        Ok(())
    } else {
        Err(ProfileError::Collapsed)
    }
}

impl Seg2 {
    /// The Bézier over `pts`, 2 to [`MAX_BEZIER_CTRL`](crate::MAX_BEZIER_CTRL) points: a line, a conic of weight 1
    /// (a quadratic), a cubic, or a [`Bezier`] of degree 4 and up.
    ///
    /// # Errors
    ///
    /// [`ProfileError::BezierDegree`] for fewer than 2 or more than [`MAX_BEZIER_CTRL`](crate::MAX_BEZIER_CTRL)
    /// points.
    pub fn bezier(pts: &[Point2]) -> Result<Self, ProfileError> {
        Ok(match *pts {
            [a, b] => Self::Line { a, b },
            [a, apex, b] => Self::Conic { a, apex, b, w: 1.0 },
            [p0, p1, p2, p3] => Self::Cubic { p0, p1, p2, p3 },
            _ => Self::Bezier(Bezier::new(pts)?),
        })
    }

    /// Whether it is fit to use as sketch geometry with coordinates up to `max_abs`: its
    /// points finite and in range and not all one point; an arc's centre in range, radius
    /// [`MIN_POSITIVE`] to `max_abs`, start within 1e6 radians and absolute sweep
    /// [`MIN_POSITIVE`] to a full turn; a conic's weight [`MIN_POSITIVE`] to [`MAX_WEIGHT`];
    /// a [`Seg2::Bezier`] of degree 4 to [`MAX_BEZIER_DEGREE`] (lower degrees have their own
    /// variants); and both ends finite.
    ///
    /// # Errors
    ///
    /// The first rule broken, in that order: [`ProfileError::Coordinate`],
    /// [`ProfileError::Collapsed`], [`ProfileError::ArcRadius`], [`ProfileError::ArcStart`],
    /// [`ProfileError::ArcSweep`], [`ProfileError::ConicWeight`],
    /// [`ProfileError::BezierDegree`], [`ProfileError::Endpoint`].
    pub fn check(&self, max_abs: f64) -> Result<(), ProfileError> {
        match *self {
            Self::Line { a, b } => controls(&[a, b], max_abs)?,
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                check_coordinates([centre.x, centre.y], max_abs)?;
                if !(radius.is_finite() && (MIN_POSITIVE..=max_abs).contains(&radius)) {
                    return Err(ProfileError::ArcRadius);
                }
                if !(start.is_finite() && start.abs() <= MAX_START) {
                    return Err(ProfileError::ArcStart);
                }
                // The pin's full turn, with its 1e-12 allowance for a turn written as 2 pi.
                if !(sweep.is_finite() && (MIN_POSITIVE..=TAU + 1e-12).contains(&sweep.abs())) {
                    return Err(ProfileError::ArcSweep);
                }
            }
            Self::Cubic { p0, p1, p2, p3 } => controls(&[p0, p1, p2, p3], max_abs)?,
            Self::Conic { a, apex, b, w } => {
                controls(&[a, apex, b], max_abs)?;
                if !(w.is_finite() && (MIN_POSITIVE..=MAX_WEIGHT).contains(&w)) {
                    return Err(ProfileError::ConicWeight);
                }
            }
            Self::Bezier(ref b) => {
                let degree = b.degree();
                if !(4..=MAX_BEZIER_DEGREE).contains(&degree) {
                    return Err(ProfileError::BezierDegree { degree });
                }
                controls(b.controls(), max_abs)?;
            }
        }
        let finite = |p: Option<Point2>| p.is_some_and(|p| p.x.is_finite() && p.y.is_finite());
        if finite(self.start()) && finite(self.end()) {
            Ok(())
        } else {
            Err(ProfileError::Endpoint)
        }
    }
}

/// Whether the cubic over `points` lies within `tolerance` of its chord: each control
/// within it (distance across the chord plus any distance past either end, an L1 bound on the
/// Euclidean distance), or else each half by de Casteljau, to `depth` halvings. The set of
/// points near a segment is convex, so a control hull inside it holds the whole curve.
fn cubic_near_chord(points: [Point2; 4], a: Point2, b: Point2, tolerance: f64, depth: u8) -> bool {
    let chord = b - a;
    let length = chord.length();
    if length <= 1e-12 || tolerance <= 0.0 {
        return false;
    }
    let near = |p: Point2| {
        let along = (p - a).dot(chord) / length;
        let across = (p - a).cross(chord).abs() / length;
        across + (-along).max(0.0) + (along - length).max(0.0) <= tolerance
    };
    if points.iter().all(|p| near(*p)) {
        return true;
    }
    if depth == 0 {
        return false;
    }
    let [p0, p1, p2, p3] = points;
    let q0 = p0.midpoint(p1);
    let q1 = p1.midpoint(p2);
    let q2 = p2.midpoint(p3);
    let r0 = q0.midpoint(q1);
    let r1 = q1.midpoint(q2);
    let mid = r0.midpoint(r1);
    cubic_near_chord([p0, q0, r0, mid], a, b, tolerance, depth - 1)
        && cubic_near_chord([mid, r1, q2, p3], a, b, tolerance, depth - 1)
}

/// Whether a short or reversing cubic over `points` may be replaced by its chord: it is
/// suspect (a handle pointing back along the chord or the middle leg, or a handle shorter
/// than `tolerance`), its control hulls are proved within `tolerance` of the chord (10
/// halvings), and every segment of `others` is proved clear of the chord's box grown by
/// `tolerance` by its control box. Lines, cubics and conics of positive weight have control
/// boxes that hold them; any other segment keeps the cubic (no proof).
#[must_use]
pub fn cubic_cleanup_chord(points: [Point2; 4], tolerance: f64, others: &[Vec<Seg2>]) -> bool {
    if !tolerance.is_finite() || !points.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
        return false;
    }
    let [a, c1, c2, b] = points;
    let chord = b - a;
    let start = c1 - a;
    let end = b - c2;
    let middle = c2 - c1;
    let suspect = start.dot(chord) < 0.0
        || end.dot(chord) < 0.0
        || start.dot(middle) < 0.0
        || end.dot(middle) < 0.0
        || (start.length() > 0.0 && start.length() < tolerance)
        || (end.length() > 0.0 && end.length() < tolerance);
    if !suspect || !cubic_near_chord(points, a, b, tolerance, 10) {
        return false;
    }
    others.iter().flatten().all(|seg| {
        let controls = match *seg {
            Seg2::Line { a, b } => vec![a, b],
            Seg2::Cubic { p0, p1, p2, p3 } => vec![p0, p1, p2, p3],
            Seg2::Conic { a, apex, b, w } if w > 0.0 => vec![a, apex, b],
            _ => return false,
        };
        if !controls.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
            return false;
        }
        let min_x = controls.iter().fold(f64::INFINITY, |v, p| v.min(p.x));
        let max_x = controls.iter().fold(f64::NEG_INFINITY, |v, p| v.max(p.x));
        let min_y = controls.iter().fold(f64::INFINITY, |v, p| v.min(p.y));
        let max_y = controls.iter().fold(f64::NEG_INFINITY, |v, p| v.max(p.y));
        max_x < a.x.min(b.x) - tolerance
            || min_x > a.x.max(b.x) + tolerance
            || max_y < a.y.min(b.y) - tolerance
            || min_y > a.y.max(b.y) + tolerance
    })
}
