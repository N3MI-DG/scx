// Written for solidcorex. Apache-2.0.
//! Rigid motions of space compared and shown on the way: whether two placements differ by a
//! turn about a line, and the pose part of the way from one to another.
//!
//! SolidCraft's `cad_geom::affine` (`turned_about_axis`, `eased_pose`; pin 54472e42f5) on [`Affine`]:
//! its answers but for the last bits of sines, cosines and unit vectors.

use crate::fmath;
use crate::math::Affine;
use crate::vector3d::{Point3, Vec3};

/// Quaternions whose dot product is above this are mixed straight: their arc is too short to
/// divide by its sine.
const NEARLY_EQUAL: f64 = 0.9995;

impl Affine {
    /// Whether the rigid placement `to` places a body as this rigid placement does but for a turn
    /// about the line through `on` along `dir` (any length above zero), both in the body's own
    /// frame: two points of that line `reach` apart stay within `tol` of where this map put
    /// them, and a point `reach` off it stays as far from each of them, within `tol`. A solid of
    /// revolution about that line, no larger than `reach`, fills the same space under both, to
    /// that tolerance.
    ///
    /// Neither map is checked to be rigid; the answer means nothing for one that is not. `false`
    /// where the question cannot be put: a number not finite (`tol` included), a `dir` with no
    /// length, or a `reach` not above zero or too short to move `on` by its rounding.
    #[must_use]
    pub fn turned_about_line(
        &self,
        to: &Self,
        on: Point3,
        dir: Vec3,
        reach: f64,
        tol: f64,
    ) -> bool {
        let Some((_, dir)) = dir.length_and_unit() else {
            return false;
        };
        let Ok([along, side, _]) = dir.make_unit_ortho_vectors(None) else {
            return false;
        };
        let (far, off) = (on + *along * reach, on + *side * reach);
        if !(tol.is_finite() && reach > 0.0 && far.is_finite() && off.is_finite())
            || far == on
            || off == on
        {
            return false;
        }
        let still = |p: Point3| self.apply(p).distance(to.apply(p)) <= tol;
        let (off_from, off_to) = (self.apply(off), to.apply(off));
        let as_far = |p: Point3| {
            let p = self.apply(p);
            (off_from.distance(p) - off_to.distance(p)).abs() <= tol
        };
        still(on) && still(far) && as_far(on) && as_far(far)
    }

    /// The pose an eased move from this rigid map to the rigid map `to` shows at `t`, 0 to 1 of
    /// its time. It eases out: `1 - (1 - t)^3` of the way, the turn by the shortest arc and
    /// `centre` (the moved bodies' middle) along a straight line. `to` itself from `t = 1` on;
    /// this map, to rounding, up to 0.
    #[must_use]
    pub fn eased_towards(&self, to: &Self, centre: Point3, t: f64) -> Self {
        if t >= 1.0 {
            return *to;
        }
        let left = 1.0 - t.max(0.0);
        let part = 1.0 - left * left * left;
        let [x, y, z] = Turn::of(self).towards(Turn::of(to), part).axes();
        let (a, b) = (self.apply(centre), to.apply(centre));
        let at = a + (b - a) * part;
        let turned = x * centre.x + y * centre.y + z * centre.z;
        Self::from_axes(x, y, z, at - turned)
    }
}

/// A turn of space as a unit quaternion `[w, x, y, z]`.
#[derive(Clone, Copy)]
struct Turn([f64; 4]);

impl Turn {
    /// The turn of a rigid map, from the largest of its four squared components.
    fn of(m: &Affine) -> Self {
        let (a, b, c) = (m.x_axis(), m.y_axis(), m.z_axis());
        let trace = a.x + b.y + c.z;
        Self::unit(if trace > 0.0 {
            let s = (trace + 1.0).sqrt() * 2.0;
            [0.25 * s, (b.z - c.y) / s, (c.x - a.z) / s, (a.y - b.x) / s]
        } else if a.x > b.y && a.x > c.z {
            let s = (1.0 + a.x - b.y - c.z).sqrt() * 2.0;
            [(b.z - c.y) / s, 0.25 * s, (b.x + a.y) / s, (c.x + a.z) / s]
        } else if b.y > c.z {
            let s = (1.0 + b.y - a.x - c.z).sqrt() * 2.0;
            [(c.x - a.z) / s, (b.x + a.y) / s, 0.25 * s, (c.y + b.z) / s]
        } else {
            let s = (1.0 + c.z - a.x - b.y).sqrt() * 2.0;
            [(a.y - b.x) / s, (c.x + a.z) / s, (c.y + b.z) / s, 0.25 * s]
        })
    }

    fn unit(q: [f64; 4]) -> Self {
        let l = dot(q, q).sqrt();
        Self(if l > 0.0 {
            q.map(|v| v / l)
        } else {
            [1.0, 0.0, 0.0, 0.0]
        })
    }

    /// The turn `t` of the way to `to`, by the shortest arc.
    fn towards(self, to: Self, t: f64) -> Self {
        let d = dot(self.0, to.0);
        // `q` and `-q` are one turn: the one on this side is the nearer.
        let (d, to) = if d < 0.0 {
            (-d, to.0.map(|v| -v))
        } else {
            (d, to.0)
        };
        let mix = |ka: f64, kb: f64| {
            let ([aw, ax, ay, az], [bw, bx, by, bz]) = (self.0, to);
            Self::unit([
                aw * ka + bw * kb,
                ax * ka + bx * kb,
                ay * ka + by * kb,
                az * ka + bz * kb,
            ])
        };
        if d > NEARLY_EQUAL {
            return mix(1.0 - t, t);
        }
        let arc = fmath::acos(d.clamp(-1.0, 1.0));
        let s = fmath::sin(arc);
        mix(fmath::sin((1.0 - t) * arc) / s, fmath::sin(t * arc) / s)
    }

    /// The images of the X, Y and Z axes.
    fn axes(self) -> [Vec3; 3] {
        let [w, x, y, z] = self.0;
        [
            Vec3::new(
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y + w * z),
                2.0 * (x * z - w * y),
            ),
            Vec3::new(
                2.0 * (x * y - w * z),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z + w * x),
            ),
            Vec3::new(
                2.0 * (x * z + w * y),
                2.0 * (y * z - w * x),
                1.0 - 2.0 * (x * x + y * y),
            ),
        ]
    }
}

fn dot(a: [f64; 4], b: [f64; 4]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_PI_2, PI};

    fn near(a: &Affine, b: &Affine) -> bool {
        let close = |u: Vec3, v: Vec3| (u - v).length() < 1e-12;
        close(a.x_axis(), b.x_axis())
            && close(a.y_axis(), b.y_axis())
            && close(a.z_axis(), b.z_axis())
            && close(a.translation_part(), b.translation_part())
    }

    /// A quarter turn about Z, then 5 along X.
    fn quarter() -> Affine {
        Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(5.0, 0.0, 0.0))
    }

    #[test]
    fn the_ends_of_an_eased_move_are_the_two_poses() {
        let (to, c) = (quarter(), Point3::new(1.0, 2.0, 3.0));
        assert_eq!(Affine::IDENTITY.eased_towards(&to, c, 1.0), to);
        for t in [0.0, -1.0] {
            let start = Affine::IDENTITY.eased_towards(&to, c, t);
            assert!(near(&start, &Affine::IDENTITY), "{start:?}");
        }
    }

    #[test]
    fn halfway_is_the_eased_part_of_the_turn_with_the_centre_on_its_line() {
        let (from, to, c) = (Affine::IDENTITY, quarter(), Point3::new(1.0, 2.0, 3.0));
        let part = 1.0 - 0.5_f64 * 0.5 * 0.5;
        let m = from.eased_towards(&to, c, 0.5);
        let angle = part * FRAC_PI_2;
        let x = Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
        assert!((m.x_axis() - x).length() < 1e-12, "{m:?}");
        let at = c + (to.apply(c) - c) * part;
        assert!(m.apply(c).distance(at) < 1e-12, "{m:?}");
    }

    /// From each branch of the quaternion's reading (half turns about X, Y and Z have a trace
    /// of -1), the way starts at its start, and a further turn about the same axis goes on by
    /// the eased part of it.
    #[test]
    fn a_half_turn_about_any_axis_is_read_right() {
        for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
            let turn = |a: f64| Affine::rotation(Point3::ORIGIN, axis, a).unwrap();
            let m = turn(PI).eased_towards(&turn(PI + 1.0), Point3::ORIGIN, 0.5);
            assert!(near(&m, &turn(PI + 0.875)), "{axis:?}: {m:?}");
        }
    }

    /// A turn about the line through (5, 0, 0) along Z leaves that line where it was; the same
    /// turn about the origin moves it, and so does a shift along X.
    #[test]
    fn only_a_turn_about_the_line_keeps_it() {
        let (on, dir) = (Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 2.0));
        let kept = |m: &Affine, dir: Vec3, tol: f64| {
            Affine::IDENTITY.turned_about_line(m, on, dir, 50.0, tol)
        };
        assert!(kept(&Affine::rotation(on, dir, 1.0).unwrap(), dir, 1e-9));
        let origin = Affine::rotation(Point3::ORIGIN, dir, 1.0).unwrap();
        assert!(!kept(&origin, dir, 1e-6));
        let shifted = Affine::translation(Vec3::new(0.01, 0.0, 0.0));
        assert!(!kept(&shifted, dir, 1e-3));
        assert!(!kept(&Affine::IDENTITY, Vec3::ZERO, 1e-3));
    }

    /// A direction of any length above zero names the line; a question that cannot be put is not
    /// answered yes, even of a map against itself.
    #[test]
    fn a_line_and_reach_that_name_no_turn_are_refused() {
        let (id, on, z) = (Affine::IDENTITY, Point3::new(5.0, 0.0, 0.0), Vec3::Z);
        let kept = |m: &Affine, on, dir, reach, tol| id.turned_about_line(m, on, dir, reach, tol);
        for length in [1e-300, 1e-14, 1.0, 1e300] {
            let dir = z * length;
            assert!(kept(&id, on, dir, 50.0, 0.0), "{length}");
            let turn = Affine::rotation(on, z, 1.0).unwrap();
            assert!(kept(&turn, on, dir, 50.0, 1e-9), "{length}");
        }
        for bad in [f64::NAN, f64::INFINITY] {
            assert!(!kept(&id, on, z, 50.0, bad), "tolerance {bad}");
            assert!(!kept(&id, on, z, bad, 1e-9), "reach {bad}");
            assert!(!kept(&id, on, z * bad, 50.0, 1e-9), "direction {bad}");
            let off = Point3::new(bad, 0.0, 0.0);
            assert!(!kept(&id, off, z, 50.0, 1e-9), "point {bad}");
        }
        for reach in [0.0, -50.0] {
            assert!(!kept(&id, on, z, reach, 1e-9), "reach {reach}");
        }
        // At 2^53 along the line a tenth is lost in rounding.
        let far = Point3::new(0.0, 0.0, 9_007_199_254_740_992.0);
        assert!(!kept(&id, far, z, 0.1, 1e-9));
    }

    /// Both placements may move the body: only how the second differs from the first counts.
    #[test]
    fn a_common_placement_cancels() {
        let (on, dir) = (Point3::new(0.0, 3.0, 0.0), Vec3::X);
        let at = Point3::new(1.0, 2.0, 3.0);
        let place = Affine::rotation(at, Vec3::new(0.0, 1.0, 1.0), 0.7).unwrap();
        let turned = place * Affine::rotation(on, dir, 2.5).unwrap();
        assert!(place.turned_about_line(&turned, on, dir, 20.0, 1e-9));
    }
}
