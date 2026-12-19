// Written for solidcorex. Apache-2.0.
//! The pin's turn test for its coincidence split (row PF5853): `approximate_polar_box`
//! (`curve/curve/p4.rs`) over the box of `PolarBox::add_vector` (`geom/polar_box.rs`), read
//! as `is_split_needed` (`curve/curve/p6.rs`) reads it. The polar axis is the tangent at the
//! middle of the interval; the tangents at its ends and at its quarters are added in order. A
//! tangent at 90 degrees or more from the axis leaves the box unbounded; otherwise the box's
//! angle domain spanning half a turn asks for the split.
//!
//! Only the state and the domain's size are read, so the pin's box is carried as far as they
//! need: its first basis vector is the axis; the other two are set by the first tangent off
//! the axis (the pin's arbitrary first frame is replaced before any angle is taken).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `approximate_polar_box(k, curve, ivl, 5)` | [`turns_half`] (five points, the pin's odd count) |
//! | `PolarBox::add_vector(v, None)` | [`Polar::add`] |
//! | `PolarBox::compute_polar_coord` | [`Polar::angles`] |
//! | `projected_angle` | [`projected_angle`] |

use core::f64::consts::PI;

use scx_num::extent1d::Extent1d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, EFF_ZERO_SQRT, UnitVec3};
use scx_num::vector3d::{Vec3, acos};
use scx_nurbs::Approach;

use crate::Curve;

/// The pin's `SmPolarBoxState`, as far as the split reads it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    /// No vector yet.
    Empty,
    /// Every vector along the axis.
    Point,
    /// Every vector in the plane of the axis and `basis[2]`.
    Arc,
    /// Vectors off that plane.
    Region,
    /// A vector at 90 degrees or more from the axis.
    Unbounded,
}

/// The pin's `PolarBox` without its preset-basis case (`approximate_polar_box` passes none).
#[derive(Debug, Clone, Copy)]
struct Polar {
    basis: [Vec3; 3],
    lo: [f64; 2],
    hi: [f64; 2],
    state: State,
}

impl Polar {
    const fn new() -> Self {
        Self {
            basis: [Vec3::new(0.0, 0.0, 0.0); 3],
            lo: [0.0; 2],
            hi: [0.0; 2],
            state: State::Empty,
        }
    }

    fn reset_domain(&mut self) {
        (self.lo, self.hi) = ([0.0; 2], [0.0; 2]);
    }

    fn add_point(&mut self, [x, y]: [f64; 2]) {
        self.lo = [self.lo[0].min(x), self.lo[1].min(y)];
        self.hi = [self.hi[0].max(x), self.hi[1].max(y)];
    }

    /// The pin's `ComputePolarCoord`: the signed angles from the axis of `v`'s projections
    /// on the axis/`basis[2]` plane (about `basis[1]`) and the axis/`basis[1]` plane (about
    /// `basis[2]`).
    fn angles(&self, v: Vec3) -> [f64; 2] {
        let [b0, b1, b2] = self.basis;
        let along = |axis: Vec3| {
            let proj = axis.cross(v).cross(axis);
            if proj.length_squared() < EFF_ZERO_SQ {
                0.0
            } else {
                proj.normalized()
                    .map_or(0.0, |u| projected_angle(b0, axis, u.as_vec()))
            }
        };
        [along(b1), along(b2)]
    }

    /// The pin's `PolarBox::add_vector(v, None)`.
    fn add(&mut self, v: Vec3) {
        if v.length_squared() < EFF_ZERO_SQ {
            return;
        }
        match self.state {
            State::Empty => {
                self.state = State::Point;
                self.reset_domain();
                self.basis[0] = v.normalized().map_or(v, UnitVec3::as_vec);
            }
            State::Point => {
                let cross = v.cross(self.basis[0]);
                let dot = self.basis[0].dot(v);
                if cross.length() < EFF_ZERO {
                    if dot < EFF_ZERO {
                        self.state = State::Unbounded;
                    }
                    return;
                }
                self.reset_domain();
                self.basis[1] = cross
                    .normalized()
                    .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
                self.basis[2] = self.basis[0]
                    .cross(self.basis[1])
                    .normalized()
                    .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
                if dot < EFF_ZERO {
                    self.state = State::Unbounded;
                } else {
                    self.state = State::Arc;
                    let a = self.angles(v);
                    self.add_point(a);
                    if a[1].abs() > EFF_ZERO_SQRT {
                        self.state = State::Region;
                    }
                }
            }
            State::Arc => {
                if self.basis[0].dot(v) < EFF_ZERO {
                    self.state = State::Unbounded;
                } else {
                    let a = self.angles(v);
                    if a[1].abs() > EFF_ZERO_SQRT {
                        self.state = State::Region;
                    }
                    self.add_point(a);
                }
            }
            State::Region => {
                if self.basis[0].dot(v) < EFF_ZERO * (1.0 + v.max_dimension()) {
                    self.state = State::Unbounded;
                } else {
                    let a = self.angles(v);
                    self.add_point(a);
                    // a region whose first angle spans nothing is an arc in the turned basis
                    // `(b0, b2, -b1)`, where the angles `(u, v)` become `(v, -u)` (the pin's
                    // WR-9 transpose)
                    if (self.hi[0] - self.lo[0]).abs() < EFF_ZERO_SQRT {
                        let b1 = self.basis[1];
                        self.basis[1] = self.basis[2];
                        self.basis[2] = -b1;
                        let (lo, hi) = (self.lo, self.hi);
                        self.lo = [lo[1], -hi[0]];
                        self.hi = [hi[1], -lo[0]];
                        self.state = State::Arc;
                    }
                }
            }
            State::Unbounded => {}
        }
    }

    /// Whether the box asks for the pin's split: unbounded, or an arc or region whose domain
    /// spans half a turn (`max_dimension() >= PI - EFF_ZERO`).
    fn turns_half(&self) -> bool {
        match self.state {
            State::Unbounded => true,
            State::Arc | State::Region => {
                (self.hi[0] - self.lo[0]).max(self.hi[1] - self.lo[1]) >= PI - EFF_ZERO
            }
            State::Empty | State::Point => false,
        }
    }
}

/// The pin's signed angle from `b0` of the unit projection `proj` about `axis`
/// (`ComputePolarCoord`'s `CCWAngleBetween`).
fn projected_angle(b0: Vec3, axis: Vec3, proj: Vec3) -> f64 {
    let dot = proj.dot(b0);
    let angle = if dot > 1.0 - EFF_ZERO {
        0.0
    } else if dot < -1.0 + EFF_ZERO {
        PI
    } else {
        acos(dot)
    };
    if b0.cross(proj).dot(axis) < 0.0 {
        -angle
    } else {
        angle
    }
}

/// The pin's turn test of `is_split_needed`: the polar box of `curve`'s first derivatives
/// over `over` (`approximate_polar_box(.., 5)`: the axis at the middle, then the five points
/// `min + k (length / 4)`, stepped by adding as the pin steps) is unbounded or spans half a
/// turn. `over` lies in the curve's domain here (the pin clamps it to it).
pub(super) fn turns_half(curve: &Curve, over: Extent1d) -> bool {
    const POINTS: u32 = 5;
    let d = |t: f64| curve.jet::<1>(t, Approach::Above).d[0];
    let mut polar = Polar::new();
    polar.add(d(over.evaluate(0.5)));
    let step = over.length() / f64::from(POINTS - 1);
    let mut t = over.min();
    for _ in 0..POINTS {
        polar.add(d(t));
        t += step;
    }
    polar.turns_half()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    #[test]
    fn opposite_tangent_unbounds_and_a_quarter_turn_does_not_split() {
        let mut p = Polar::new();
        p.add(v(1.0, 0.0, 0.0));
        p.add(v(1.0, 1.0, 0.0));
        p.add(v(1.0, -1.0, 0.0));
        assert_eq!(p.state, State::Arc);
        assert!(!p.turns_half());
        assert!((p.hi[0] - p.lo[0] - PI / 2.0).abs() < 1e-12);
        p.add(v(0.0, 0.0, 1.0));
        assert_eq!(p.state, State::Unbounded);
        assert!(p.turns_half());
        let mut q = Polar::new();
        q.add(v(1.0, 0.0, 0.0));
        q.add(v(-2.0, 0.0, 0.0));
        assert_eq!(q.state, State::Unbounded);
    }

    #[test]
    fn a_tangent_off_the_plane_makes_a_region() {
        let mut p = Polar::new();
        p.add(v(1.0, 0.0, 0.0));
        p.add(v(1.0, 1.0, 0.0));
        p.add(v(1.0, 0.5, 0.5));
        assert_eq!(p.state, State::Region);
        assert!(!p.turns_half());
    }
}
