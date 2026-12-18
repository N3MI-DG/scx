// Written for solidcorex. Apache-2.0.
//! The bead's section in closed form: the triangle of the edge's point and the two toes,
//! and the crown's circular arc over the chord between the toes.
//!
//! The wedge `α` is the angle between the two faces' directions away from the edge, on the
//! air's side; the legs `d1`, `d2` are how far each toe lies from the edge along its face.
//!
//! - chord `c = sqrt(d1² + d2² - 2 d1 d2 cos α)` (the law of cosines);
//! - toe angles `β1 = atan2(d2 sin α, d1 - d2 cos α)`, `β2` with the legs swapped, the
//!   triangle's angles at the toes;
//! - an arc of sagitta `h` over a chord `c` has radius `R = (c²/4 + h²) / (2h)` and turns
//!   through `Θ = 4 atan(2h / c)`; it meets the chord at `Θ / 2` at each end;
//! - a concave crown (bulging toward the edge) cuts a face once `Θ / 2` reaches that toe's
//!   angle, so `h < (c / 2) tan(min β / 2)`; a convex one cuts the face past the toe once
//!   `Θ / 2` reaches `π - β`, so `h < (c / 2) tan((π - max β) / 2)`. Both bounds are open;
//! - the area is the triangle's `½ d1 d2 sin α`, plus the segment `½ R² (Θ - sin Θ)` for a
//!   convex crown or minus it for a concave one.
//!
//! A crown of two halves ([`Crown::Halves`], the pin's `BeadFace::Halves`, #29353) is two
//! arcs meeting on the chord's middle, each over its half-chord `l = c / 2` at its own
//! sagitta (0 a straight half). Each half's open bound is the least of (the pin's
//! `planar_half_bound`): its own toe's law on the half-chord, `(l / 2) tan(β / 2)` concave or
//! `(l / 2) tan((π - β) / 2)` convex; the other face's, `(1 + √2)² (l / 2) tan(γ / 2)` with
//! `γ` the other toe's angle (concave) or `π` less it (convex), where the circle through the
//! half's ends first reaches the line from the root to the other foot; and its one piece's,
//! `(l / 2) sqrt(0.95 / 1.05)`, a little under the half circle (the pin's
//! `MIN_HALF_WEIGHT` 0.05). The throat is the triangle's height less how far a concave half
//! comes nearer the root; the area the triangle plus or minus each half's segment.

use scx_num::fmath;
use scx_num::units::Length;

use crate::error::{BeadError, BeadRefusal, BeadUnsupported};

/// The bead's legs: how far each toe lies from the edge along its face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Legs {
    /// The leg on the first face and the leg on the second.
    Distances([Length; 2]),
    /// The leg on the first face, and the angle at its toe between the face and the chord
    /// (radians, `0 < angle < π - wedge`): the second leg is
    /// `distance · sin(angle) / sin(wedge + angle)` (the law of sines).
    DistanceAngle {
        /// The leg on the first face.
        distance: Length,
        /// The angle at the first toe, radians.
        angle: f64,
    },
    /// Equal legs with the chord between the toes: each leg is `chord / (2 sin(wedge / 2))`.
    Chord(Length),
}

impl Legs {
    /// The equal legs that give a bead the throat `throat` in a corner of `wedge` radians
    /// under `crown`: `throat / cos(wedge / 2)` for a flat or a convex crown (at 90 degrees
    /// `throat · sqrt 2`), `(throat + h) / cos(wedge / 2)` for a concave crown of sagitta `h`
    /// (its face dips `h` toward the edge along the bisector). The inverse of
    /// [`Section::throat`] for equal legs. The pin's `equal_legs_for_throat`, which ops'
    /// `bead::Size::Throat` calls at the angle `pair_angle` reads at the middle of the edge
    /// ([`pair_angle`](crate::pair_angle), [`between_angle`](crate::between_angle),
    /// [`meet_angle`](crate::meet_angle)): an application sizing a bead by its throat reads
    /// the angle there and passes the legs this gives.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::Size`] for a throat not finite and positive, a wedge not inside
    /// `(0, π)`, or legs not finite.
    pub fn for_throat(throat: Length, wedge: f64, crown: Crown) -> Result<Self, BeadRefusal> {
        let a = throat.mm();
        if !(a.is_finite() && a > 0.0) {
            return Err(BeadRefusal::Size { value: a });
        }
        if !(wedge.is_finite() && wedge > 0.0 && wedge < core::f64::consts::PI) {
            return Err(BeadRefusal::Size { value: wedge });
        }
        let dip = match crown {
            Crown::Concave(h) => h.mm(),
            Crown::Flat | Crown::Convex(_) => 0.0,
            Crown::Halves(halves) => {
                let leg = halves_legs_for_throat(a, wedge, halves.map(Length::mm))?;
                return Ok(Self::Distances([Length::from_mm(leg); 2]));
            }
        };
        let leg = (a + dip) / fmath::cos(0.5 * wedge);
        if !(leg.is_finite() && leg > 0.0) {
            return Err(BeadRefusal::Size { value: leg });
        }
        Ok(Self::Distances([Length::from_mm(leg); 2]))
    }
}

/// The bead's crown: the face between the two toes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Crown {
    /// A plane through both toe lines.
    Flat,
    /// A cylinder through both toe lines bulging away from the edge by the sagitta.
    Convex(Length),
    /// A cylinder through both toe lines bulging toward the edge by the sagitta.
    Concave(Length),
    /// Two cylinders meeting on the chord's middle line, the first from the first toe line,
    /// each over its half-chord at its own signed sagitta: positive bulging away from the
    /// edge, negative toward it, 0 a plane (the pin's `BeadFace::Halves`, #29353). Both 0 is
    /// [`Crown::Flat`].
    Halves([Length; 2]),
}

/// The pin's `MIN_HALF_WEIGHT`: the least weight of a half's rational quadratic piece,
/// `cos(turn / 2)`, which keeps its sagitta at most `sqrt(0.95 / 1.05)` of the half circle's
/// (a numeric limit of the pin's net, ported so the same halves build).
const MIN_HALF_WEIGHT: f64 = 0.05;

/// `(1 + √2)²`, the factor of the other face's bound on a half ([`half_bound`]).
const OTHER_FACE: f64 = 5.828_427_124_746_19;

/// The open bound on half `i`'s signed sagitta `h` over the half-chord `l`, its own toe at
/// `own` and the other foot's at `other` (radians): the least of its own toe's law, the other
/// face's and its one piece's (the module docs; the pin's `half_bound` with
/// `half_sagitta_bound`, `other_face_bound` and `half_circle_bound`).
fn half_bound(l: f64, own: f64, other: f64, h: f64) -> f64 {
    let pi = core::f64::consts::PI;
    let (own, other) = if h < 0.0 {
        (own, other)
    } else {
        (pi - own, pi - other)
    };
    let own = 0.5 * l * fmath::tan(0.5 * own);
    let other = OTHER_FACE * 0.5 * l * fmath::tan(0.5 * other);
    let piece = 0.5 * l * ((1.0 - MIN_HALF_WEIGHT) / (1.0 + MIN_HALF_WEIGHT)).sqrt();
    own.min(other).min(piece)
}

/// The radius and turn of the arc of sagitta `h` (either sign) over `chord`; `None` for 0.
pub(crate) fn radius_and_turn(chord: f64, h: f64) -> Option<(f64, f64)> {
    if h == 0.0 {
        return None;
    }
    let h = h.abs();
    Some((
        (0.25 * chord * chord + h * h) / (2.0 * h),
        4.0 * fmath::atan(2.0 * h / chord),
    ))
}

/// The area of the segment of the arc of sagitta `h` over `chord` (0 for none).
fn segment(chord: f64, h: f64) -> f64 {
    radius_and_turn(chord, h).map_or(0.0, |(r, turn)| 0.5 * r * r * (turn - fmath::sin(turn)))
}

/// The root's distance to the concave arc of sagitta `h` over `chord`, the chord along x with
/// its middle at 0 and the root over it at `(p, height)` (the pin's `concave_reach`); `None`
/// for no arc.
fn concave_reach(chord: f64, h: f64, p: f64, height: f64) -> Option<f64> {
    let (radius, _) = radius_and_turn(chord, h)?;
    let h = h.abs();
    // the circle's centre below the chord, `radius - h` from it
    let below = radius - h;
    let up = height + below;
    let reach = fmath::hypot(p, up);
    // the circle's nearest point to the root, `radius` from the centre toward it, lies on
    // the arc (over the chord) unless the root lies past an end; then the arc's nearest
    // point is the nearer end
    if reach > 0.0 && -below + radius * up / reach < 0.0 {
        let end = |x: f64| fmath::hypot(p - x, height);
        return Some(end(-0.5 * chord).min(end(0.5 * chord)));
    }
    // `reach - radius` without taking two near-equal lengths apart (a shallow sagitta):
    // `reach² - radius² = p² + (height - h) (height - h + 2 radius)`
    Some((p * p + (height - h) * (height - h + 2.0 * radius)) / (reach + radius))
}

/// The chord, the triangle's height over it and the root's offset `p` along it from the
/// chord's middle, for `legs` in a corner of `wedge`.
fn triangle(legs: [f64; 2], wedge: f64) -> (f64, f64, f64) {
    let [d1, d2] = legs;
    let (sin, cos) = fmath::sin_cos(wedge);
    let c = (d1 * d1 + d2 * d2 - 2.0 * d1 * d2 * cos).max(0.0).sqrt();
    let height = d1 * d2 * sin / c;
    let b1 = fmath::atan2(d2 * sin, d1 - d2 * cos);
    (c, height, -0.5 * c + d1 * fmath::cos(b1))
}

/// The throat of the section of `legs` at `wedge` with two halves `halves` (signed mm): the
/// triangle's height, less how far a concave half comes nearer the root (the pin's
/// `throat_of`). A convex half counts as its chord.
fn halves_throat(legs: [f64; 2], wedge: f64, halves: [f64; 2]) -> f64 {
    let (c, height, p) = triangle(legs, wedge);
    let mut throat = height;
    for (h, middle) in [(halves[0], -0.25 * c), (halves[1], 0.25 * c)] {
        if h < 0.0
            && let Some(reach) = concave_reach(0.5 * c, h, p - middle, height)
        {
            throat = throat.min(reach);
        }
    }
    throat
}

/// The equal legs that give two halves `halves` the throat `throat` at `wedge` (the pin's
/// `legs_for_throat`): by bisection (at most 100 steps) between the throat (a throat is at
/// most its legs) and twice the legs whose triangle alone would be the throat plus the
/// deepest concave half's dip.
fn halves_legs_for_throat(throat: f64, wedge: f64, halves: [f64; 2]) -> Result<f64, BeadRefusal> {
    if !halves.iter().all(|h| h.is_finite()) {
        return Err(BeadRefusal::Crown {
            sagitta: Length::from_mm(halves[0].min(halves[1])),
        });
    }
    let at = |z: f64| halves_throat([z; 2], wedge, halves);
    let dip = -halves[0].min(halves[1]).min(0.0);
    let mut lo = throat;
    let mut hi = 2.0 * (throat + dip) / fmath::cos(0.5 * wedge);
    if !(at(lo) <= throat && at(hi) >= throat) {
        return Err(BeadRefusal::Size { value: throat });
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if at(mid) < throat {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let leg = 0.5 * (lo + hi);
    if leg.is_finite() && leg > 0.0 {
        Ok(leg)
    } else {
        Err(BeadRefusal::Size { value: leg })
    }
}

/// A checked section: its legs, wedge and signed sagitta (positive convex).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Section {
    legs: [f64; 2],
    wedge: f64,
    sagitta: f64,
    /// Two halves' signed sagittas ([`Crown::Halves`]); `sagitta` is then 0.
    halves: Option<[f64; 2]>,
}

impl Section {
    /// The section of `legs` and `crown` in a corner of `wedge` radians, checked against the
    /// resolution's zone `floor`.
    ///
    /// # Errors
    ///
    /// - [`BeadRefusal::Size`] for a size not finite or a leg angle out of its range;
    /// - [`BeadRefusal::BelowResolution`] for a leg or the chord not above `floor`;
    /// - [`BeadRefusal::Crown`] for a sagitta not finite and above `floor`;
    /// - [`BeadUnsupported::ObtuseToe`] for a toe angle not acute;
    /// - [`BeadRefusal::BeadCutsFace`] for a sagitta at or past its bound;
    ///   [`BeadRefusal::HalfCutsFace`] for a half's.
    pub fn new(legs: Legs, wedge: f64, crown: Crown, floor: Length) -> Result<Self, BeadError> {
        let refused = |r| Err(BeadError::Refused(r));
        let size = |value: f64| BeadError::Refused(BeadRefusal::Size { value });
        let [d1, d2] = match legs {
            Legs::Distances([a, b]) => [a.mm(), b.mm()],
            Legs::DistanceAngle { distance, angle } => {
                if !(angle.is_finite() && angle > 0.0 && wedge + angle < core::f64::consts::PI) {
                    return Err(size(angle));
                }
                let d = distance.mm();
                [d, d * fmath::sin(angle) / fmath::sin(wedge + angle)]
            }
            Legs::Chord(c) => {
                let d = c.mm() / (2.0 * fmath::sin(0.5 * wedge));
                [d, d]
            }
        };
        for d in [d1, d2] {
            if !d.is_finite() {
                return Err(size(d));
            }
            if d <= floor.mm() {
                return refused(BeadRefusal::BelowResolution {
                    length: Length::from_mm(d),
                    floor,
                });
            }
        }
        let mut halves = None;
        let sagitta = match crown {
            Crown::Flat => 0.0,
            Crown::Convex(h) | Crown::Concave(h) => {
                if !(h.mm().is_finite() && h.mm() > floor.mm()) {
                    return refused(BeadRefusal::Crown { sagitta: h });
                }
                if matches!(crown, Crown::Convex(_)) {
                    h.mm()
                } else {
                    -h.mm()
                }
            }
            Crown::Halves(hs) => {
                // each half straight (0) or a sagitta above the zone
                for h in hs {
                    if !(h.mm() == 0.0 || (h.mm().is_finite() && h.mm().abs() > floor.mm())) {
                        return refused(BeadRefusal::Crown { sagitta: h });
                    }
                }
                if hs.iter().any(|h| h.mm() != 0.0) {
                    halves = Some(hs.map(Length::mm));
                }
                0.0
            }
        };
        let s = Self {
            legs: [d1, d2],
            wedge,
            sagitta,
            halves,
        };
        let c = s.chord();
        if c <= floor.mm() {
            return refused(BeadRefusal::BelowResolution {
                length: Length::from_mm(c),
                floor,
            });
        }
        // The toe angle at each toe is acute exactly when the other leg's projection on its
        // face falls short of it: `d1 > d2 cos α` and `d2 > d1 cos α`.
        let cos = fmath::cos(wedge);
        if d1 - d2 * cos <= 0.0 || d2 - d1 * cos <= 0.0 {
            return Err(BeadError::Unsupported(BeadUnsupported::ObtuseToe {
                toe_angles: s.toe_angles(),
            }));
        }
        if let Some(hs) = halves {
            let l = 0.5 * c;
            let [b1, b2] = s.toe_angles();
            for (i, (h, own, other)) in [(hs[0], b1, b2), (hs[1], b2, b1)].into_iter().enumerate() {
                let bound = half_bound(l, own, other, h);
                if h != 0.0 && h.abs() >= bound {
                    return refused(BeadRefusal::HalfCutsFace {
                        half: if i == 0 { 1 } else { 2 },
                        asked: Length::from_mm(h.abs()),
                        fit: Length::from_mm(bound.next_down()),
                    });
                }
            }
        }
        if sagitta != 0.0 {
            let bound = s.bound();
            if sagitta.abs() >= bound {
                return refused(BeadRefusal::BeadCutsFace {
                    asked: Length::from_mm(sagitta.abs()),
                    fit: Length::from_mm(bound.next_down()),
                });
            }
        }
        Ok(s)
    }

    /// The legs on the first and the second face.
    #[must_use]
    pub fn legs(&self) -> [Length; 2] {
        self.legs.map(Length::from_mm)
    }

    /// The wedge, radians.
    #[must_use]
    pub const fn wedge(&self) -> f64 {
        self.wedge
    }

    /// The signed sagitta, mm: positive convex, negative concave, 0 flat (and for two
    /// halves, [`Self::halves`]).
    #[must_use]
    pub const fn sagitta(&self) -> f64 {
        self.sagitta
    }

    /// Two halves' signed sagittas, mm, the first from the first toe ([`Crown::Halves`]);
    /// `None` for one crown.
    #[must_use]
    pub const fn halves(&self) -> Option<[f64; 2]> {
        self.halves
    }

    /// The chord between the toes, mm.
    #[must_use]
    pub fn chord(&self) -> f64 {
        let [d1, d2] = self.legs;
        (d1 * d1 + d2 * d2 - 2.0 * d1 * d2 * fmath::cos(self.wedge))
            .max(0.0)
            .sqrt()
    }

    /// The triangle's angles at the first and the second toe, radians.
    #[must_use]
    pub fn toe_angles(&self) -> [f64; 2] {
        let [d1, d2] = self.legs;
        let (sin, cos) = fmath::sin_cos(self.wedge);
        [
            fmath::atan2(d2 * sin, d1 - d2 * cos),
            fmath::atan2(d1 * sin, d2 - d1 * cos),
        ]
    }

    /// The open bound on `|sagitta|` on the sagitta's side (the convex side for a flat
    /// crown), mm.
    #[must_use]
    pub fn bound(&self) -> f64 {
        let [b1, b2] = self.toe_angles();
        let half = 0.5 * self.chord();
        if self.sagitta < 0.0 {
            half * fmath::tan(0.5 * b1.min(b2))
        } else {
            half * fmath::tan(0.5 * (core::f64::consts::PI - b1.max(b2)))
        }
    }

    /// The crown's radius (mm) and turn (radians); `None` for a flat crown.
    #[must_use]
    pub fn arc(&self) -> Option<(f64, f64)> {
        radius_and_turn(self.chord(), self.sagitta)
    }

    /// The throat (ISO 2553's nominal throat, EN 1993-1-8's effective throat of a fillet
    /// weld), mm: the distance from the root (the edge) to the bead's face, convexity left
    /// out. For a flat or a convex crown it is the height of the triangle of the root and the
    /// toes over the chord, `d1 d2 sin(α) / c`, whatever the legs. For a concave crown the face
    /// dips toward the root and the throat is the root's distance to the arc,
    /// `|root - centre| - R`, where the circle's nearest point to the root lies on the arc (both toe angles
    /// acute, as [`Section::new`] asks), else the distance to the nearer toe. The pin's
    /// `BeadDefinition::throat`; [`Legs::for_throat`] is its inverse for equal legs.
    #[must_use]
    pub fn throat(&self) -> f64 {
        let [d1, d2] = self.legs;
        let c = self.chord();
        let height = d1 * d2 * fmath::sin(self.wedge) / c;
        if let Some(halves) = self.halves {
            return halves_throat(self.legs, self.wedge, halves);
        }
        if self.sagitta >= 0.0 {
            return height;
        }
        // the chord along x with its middle at 0, the root above it at (p, height)
        let [b1, _] = self.toe_angles();
        let p = -0.5 * c + d1 * fmath::cos(b1);
        concave_reach(c, self.sagitta, p, height).unwrap_or(height)
    }

    /// The section's area, mm².
    #[must_use]
    pub fn area(&self) -> f64 {
        let [d1, d2] = self.legs;
        let triangle = 0.5 * d1 * d2 * fmath::sin(self.wedge);
        if let Some(halves) = self.halves {
            let l = 0.5 * self.chord();
            return halves
                .iter()
                .fold(triangle, |area, &h| area + h.signum() * segment(l, h));
        }
        match self.arc() {
            None => triangle,
            Some((r, turn)) => {
                triangle + self.sagitta.signum() * 0.5 * r * r * (turn - fmath::sin(turn))
            }
        }
    }
}
