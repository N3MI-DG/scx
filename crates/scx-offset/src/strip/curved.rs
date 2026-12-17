// Written for solidcorex. Apache-2.0.
//! Bands beside a coaxial sphere (the pin's #32485, solidcraft#32442; row `PF4329`): the
//! pin's `MeridianCurve`, `closed_curved_section` and their helpers in
//! `offset_executive/eliminated_strip.rs`.
//!
//! A sphere centred on the axis at `(0, z_c)` is the revolution of a circle of the half-plane
//! `(r, z)`, and inset by `d` it is the revolution of the circle whose radius moves by `d`
//! (`R - d` for a solid ball, `R + d` for a spherical cavity). A band (a plane, cylinder or
//! cone: one meridian line) between two coaxial neighbours of which one at least is such a
//! sphere closes as a strip does, but the neighbours' meridians are no longer two lines with
//! one crossing: a line and a circle (or two circles) cross twice. The branch that is the
//! band's unchamfered ridge is the crossing before the inset that lies outside the band, with
//! the band's normal strictly between the neighbours' normals there, nearest the band's
//! middle; that same branch is followed to the inset by `d`. The band is empty once that
//! ridge is on its inset or inside it, still off the axis, with the band's normal still
//! between the neighbours'; beside a sphere and a line, the band's inset must also have left
//! the sphere's inset where it meets the line's.

use scx_num::fmath::hypot;
use scx_num::vector3d::{Point3, Vec3};

use crate::extinct::Halfspace;

/// A face's meridian in the half-plane `(r, z)` (`r` the distance from the axis, `z` the
/// height along it; stored with `y = 0`), its normal out of the material. The pin's
/// `MeridianCurve`.
#[derive(Clone, Copy)]
pub(super) enum MeridianCurve {
    /// A plane, cylinder or cone: a straight line.
    Line(Halfspace),
    /// A sphere centred on the axis at `(0, z_c)`; `outward` is `1` for a solid ball (its
    /// inset shrinks the radius) and `-1` for a spherical cavity (its inset grows it).
    Circle { z_c: f64, radius: f64, outward: f64 },
}

/// A line's `n · x = c`, `c` with the line moved `d` into the material.
fn level(line: Halfspace, d: f64) -> f64 {
    line.outward.dot(line.origin - Point3::ORIGIN) - d
}

impl MeridianCurve {
    /// The signed distance of `(r, z)` from the curve's inset by `d`, negative on the material
    /// side; `None` where the inset circle has no radius left or the value is not finite.
    pub(super) fn signed_distance(self, (r, z): (f64, f64), d: f64) -> Option<f64> {
        let value = match self {
            Self::Line(p) => p.outward.x * r + p.outward.z * z - level(p, d),
            Self::Circle {
                z_c,
                radius,
                outward,
            } => {
                let r_d = radius - outward * d;
                if !r_d.is_finite() || r_d <= 0.0 {
                    return None;
                }
                outward * (hypot(r, z - z_c) - r_d)
            }
        };
        value.is_finite().then_some(value)
    }

    /// The unit normal out of the material at `(r, z)`; `None` at a circle's centre.
    pub(super) fn normal_at(self, (r, z): (f64, f64)) -> Option<Vec3> {
        match self {
            Self::Line(p) => Some(p.outward),
            Self::Circle { z_c, outward, .. } => {
                let dz = z - z_c;
                let len = hypot(r, dz);
                if !len.is_finite() || len <= 0.0 {
                    return None;
                }
                Some(Vec3::new(outward * r / len, 0.0, outward * dz / len))
            }
        }
    }
}

/// Whether `strip` lies strictly inside the convex wedge of the unit meridian normals `n1` and
/// `n2`, which are apart by more than `parallel` (a sine). The pin's `wedge_contains`.
fn wedge_contains(strip: Vec3, n1: Vec3, n2: Vec3, parallel: f64) -> bool {
    let sine = n1.cross(n2).length();
    if !sine.is_finite() || sine <= parallel {
        return false;
    }
    let g = n1.dot(n2);
    let across = 1.0 - g * g;
    if !across.is_finite() || across <= 0.0 {
        return false;
    }
    let (c1, c2) = (strip.dot(n1), strip.dot(n2));
    let a = (c1 - g * c2) / across;
    let b = (c2 - g * c1) / across;
    a.is_finite() && b.is_finite() && a > 0.0 && b > 0.0
}

/// Where the insets by `d` of meridian line `line` and the circle `(z_c, radius, outward)`
/// cross, on the branch `branch` (`-1` or `1` along the line's tangent `(-n_z, n_x)`); `None`
/// where they do not cross or the circle has no radius above `tol` left. The pin's
/// `line_circle_branch`.
fn line_circle_branch(
    line: Halfspace,
    (z_c, radius, outward): (f64, f64, f64),
    d: f64,
    branch: f64,
    tol: f64,
) -> Option<(f64, f64)> {
    let r_d = radius - outward * d;
    if !r_d.is_finite() || r_d <= tol {
        return None;
    }
    let n = line.outward;
    let signed = n.z * z_c - level(line, d);
    let disc = r_d * r_d - signed * signed;
    if !disc.is_finite() || disc <= 0.0 {
        return None;
    }
    let half_chord = disc.sqrt();
    let r = -signed * n.x + branch * half_chord * (-n.z);
    let z = z_c - signed * n.z + branch * half_chord * n.x;
    (r.is_finite() && z.is_finite()).then_some((r, z))
}

/// Where the insets by `d` of two coaxial meridian circles cross at `r > 0`; `None` where
/// their centres are within `tol` of each other, either has no radius above `tol` left, or
/// they do not cross. The pin's `circle_circle_meet`.
fn circle_circle_meet(
    (z1, r1, out1): (f64, f64, f64),
    (z2, r2, out2): (f64, f64, f64),
    d: f64,
    tol: f64,
) -> Option<(f64, f64)> {
    let dz = z2 - z1;
    let (r1_d, r2_d) = (r1 - out1 * d, r2 - out2 * d);
    if !dz.is_finite()
        || dz.abs() <= tol
        || !r1_d.is_finite()
        || !r2_d.is_finite()
        || r1_d <= tol
        || r2_d <= tol
    {
        return None;
    }
    let z = 0.5 * (z1 + z2) + (r1_d * r1_d - r2_d * r2_d) / (2.0 * dz);
    let r_sq = r1_d * r1_d - (z - z1) * (z - z1);
    if !r_sq.is_finite() || r_sq <= 0.0 {
        return None;
    }
    let r = r_sq.sqrt();
    (r.is_finite() && z.is_finite()).then_some((r, z))
}

/// Where the insets by `d` of meridian lines `a` and `b` cross. The pin's `line_line_meet`.
fn line_line_meet(a: Halfspace, b: Halfspace, d: f64) -> Option<(f64, f64)> {
    let (n, m) = (a.outward, b.outward);
    let det = n.x * m.z - n.z * m.x;
    let (ca, cb) = (level(a, d), level(b, d));
    let r = (ca * m.z - cb * n.z) / det;
    let z = (n.x * cb - m.x * ca) / det;
    (r.is_finite() && z.is_finite()).then_some((r, z))
}

/// The neighbours' insets by `d` crossed on `branch` (module docs); `None` for two lines,
/// which [`super::closed_section`] decides.
fn ridge_on(
    n1: MeridianCurve,
    n2: MeridianCurve,
    d: f64,
    branch: f64,
    tol: f64,
) -> Option<(f64, f64)> {
    use MeridianCurve::{Circle, Line};
    match (n1, n2) {
        (
            Line(l),
            Circle {
                z_c,
                radius,
                outward,
            },
        )
        | (
            Circle {
                z_c,
                radius,
                outward,
            },
            Line(l),
        ) => line_circle_branch(l, (z_c, radius, outward), d, branch, tol),
        (
            Circle {
                z_c: z1,
                radius: r1,
                outward: o1,
            },
            Circle {
                z_c: z2,
                radius: r2,
                outward: o2,
            },
        ) => (branch > 0.0)
            .then(|| circle_circle_meet((z1, r1, o1), (z2, r2, o2), d, tol))
            .flatten(),
        (Line(_), Line(_)) => None,
    }
}

/// Where the band on meridian line `strip` between the coaxial meridians `n1` and `n2` (one
/// at least a circle), with its rails at `q1` (on `n1`) and `q2` (on `n2`), is empty once
/// inset by `d` (module docs): the distance from the axis of the neighbours' inset ridge.
/// `None` where a rail is on the axis, off its curves by more than `tol`, not convex or
/// tangent within `parallel` (a sine), where no branch of the crossing is the band's ridge,
/// or where the band's inset is not yet empty. The pin's `closed_curved_section`.
pub(super) fn closed_curved_section(
    strip: Halfspace,
    [n1, n2]: [MeridianCurve; 2],
    [q1, q2]: [(f64, f64); 2],
    d: f64,
    parallel: f64,
    tol: f64,
) -> Option<f64> {
    if q1.0 <= tol || q2.0 <= tol {
        return None;
    }
    // each rail on the band and its neighbour, strictly inside the other neighbour's material
    let band = MeridianCurve::Line(strip);
    if band.signed_distance(q1, 0.0)?.abs() > tol
        || n1.signed_distance(q1, 0.0)?.abs() > tol
        || band.signed_distance(q2, 0.0)?.abs() > tol
        || n2.signed_distance(q2, 0.0)?.abs() > tol
    {
        return None;
    }
    if n2.signed_distance(q1, 0.0)? >= -tol || n1.signed_distance(q2, 0.0)? >= -tol {
        return None;
    }
    // from each rail the band heads into that neighbour's material (a convex rail, not a
    // concave undercut whose far rail happens to lie inside a curved neighbour), and is no
    // tangent to it
    let (m1, m2) = (n1.normal_at(q1)?, n2.normal_at(q2)?);
    let step = Vec3::new(q2.0 - q1.0, 0.0, q2.1 - q1.1);
    if step.dot(m1) >= -tol || (-step).dot(m2) >= -tol {
        return None;
    }
    if strip.outward.cross(m1).length() <= parallel || strip.outward.cross(m2).length() <= parallel
    {
        return None;
    }
    let mid = (0.5 * (q1.0 + q2.0), 0.5 * (q1.1 + q2.1));
    // the unchamfered ridge: off the axis, outside the band, the band's normal between the
    // neighbours' there; of two, the one nearer the band's middle
    let mut best: Option<(f64, f64)> = None;
    for branch in [-1.0_f64, 1.0] {
        let Some(q0) = ridge_on(n1, n2, 0.0, branch, tol) else {
            continue;
        };
        if q0.0 <= tol || band.signed_distance(q0, 0.0).is_none_or(|s| s <= tol) {
            continue;
        }
        let (Some(a), Some(b)) = (n1.normal_at(q0), n2.normal_at(q0)) else {
            continue;
        };
        if !wedge_contains(strip.outward, a, b, parallel) {
            continue;
        }
        let from_mid = hypot(q0.0 - mid.0, q0.1 - mid.1);
        if best.is_none_or(|(near, _)| from_mid < near) {
            best = Some((from_mid, branch));
        }
    }
    let (_, branch) = best?;
    // that ridge inset by d: off the axis, the wedge still about the band, on or inside its inset
    let qd = ridge_on(n1, n2, d, branch, tol)?;
    if qd.0 <= tol {
        return None;
    }
    if !wedge_contains(
        strip.outward,
        n1.normal_at(qd)?,
        n2.normal_at(qd)?,
        parallel,
    ) {
        return None;
    }
    if band.signed_distance(qd, d)? > tol {
        return None;
    }
    // beside a line and a sphere, the band's inset has left the sphere's where it meets the line's
    if let (MeridianCurve::Line(l), c @ MeridianCurve::Circle { .. })
    | (c @ MeridianCurve::Circle { .. }, MeridianCurve::Line(l)) = (n1, n2)
    {
        let meet = line_line_meet(strip, l, d)?;
        if c.signed_distance(meet, d)? < -tol {
            return None;
        }
    }
    Some(qd.0)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::{MeridianCurve, closed_curved_section};
    use crate::extinct::Halfspace;
    use scx_num::fmath::hypot;
    use scx_num::vector3d::{Point3, Vec3};

    fn hs(o: (f64, f64), n: (f64, f64)) -> Halfspace {
        Halfspace {
            origin: Point3::new(o.0, 0.0, o.1),
            outward: Vec3::new(n.0, 0.0, n.1),
        }
    }

    /// The band's line through `from` and `to`, its normal `(-dz, dr) / len` with `(dr, dz)`
    /// the step from `to` to `from` (the pin's tests' convention).
    fn chord(from: (f64, f64), to: (f64, f64)) -> Halfspace {
        let (dr, dz) = (from.0 - to.0, from.1 - to.1);
        let len = hypot(dr, dz);
        hs(from, (-dz / len, dr / len))
    }

    fn parallel() -> f64 {
        scx_num::fmath::sin(0.5_f64.to_radians())
    }

    /// The pin's `closed_curved_section_eliminates_ball_pocket_rim_chamfer_past_collapse`
    /// (solidcraft#32442): a 0.5 chamfer between the top `z = 0` and a hemispherical pocket of
    /// radius 6 about the origin (a cavity, `outward = -1`); rails at `(6.5, 0)` and on the
    /// sphere at `r = 71.75 / 12`. The top's inset `z = -d` meets the pocket's `r² + z² =
    /// (6 + d)²` at `r = √(36 + 12 d)`: still outside the chamfer's inset at 0.9, closed at 1
    /// to 3, in either order of the neighbours.
    #[test]
    fn a_ball_pockets_rim_chamfer_closes_where_the_tops_and_the_balls_insets_meet() {
        let r = 6.0_f64;
        let q1 = (6.5, 0.0);
        let q2r = 71.75 / 12.0;
        let q2 = (q2r, -(r * r - q2r * q2r).sqrt());
        let strip = chord(q1, q2);
        let top = MeridianCurve::Line(hs((0.0, 0.0), (0.0, 1.0)));
        let pocket = MeridianCurve::Circle {
            z_c: 0.0,
            radius: r,
            outward: -1.0,
        };
        let tol = 1e-6;
        let at = |d| closed_curved_section(strip, [top, pocket], [q1, q2], d, parallel(), tol);
        assert!(at(0.9).is_none());
        for d in [1.0, 1.5, 2.0, 3.0] {
            let want = (r * r + 2.0 * r * d).sqrt();
            let got = at(d).unwrap_or_else(|| panic!("{d}"));
            assert!((got - want).abs() < 1e-12, "{d}: {got} {want}");
            let back =
                closed_curved_section(strip, [pocket, top], [q2, q1], d, parallel(), tol).unwrap();
            assert!((back - want).abs() < 1e-12, "{d}: {back}");
        }
    }

    /// The pin's `closed_curved_section_handles_convex_ball_cap_and_rejects_invalid_cases`: a
    /// ball of radius 10 about `z = -6` capped by `z = 0`, its rim `(8, 0)` chamfered with
    /// rails at `(7.5, 0)` and on the ball at `z = -0.5`. Open at 0.2; at 2 the ball's inset of
    /// radius 8 meets `z = -2` at `r = √48`; at 10 the ball is gone. The same chamfer against
    /// a cavity sphere has concave rails, and a band from `(9, 0)` to `(6, -14)` that enters
    /// the cavity at its far rail is no band of their wedge.
    #[test]
    fn a_ball_caps_rim_chamfer_closes_and_concave_rails_do_not() {
        let (z_c, r) = (-6.0_f64, 10.0_f64);
        let q1 = (7.5, 0.0);
        let q2 = ((r * r - 5.5 * 5.5_f64).sqrt(), -0.5);
        let strip = chord(q2, q1);
        let strip = Halfspace {
            origin: Point3::new(q1.0, 0.0, q1.1),
            outward: strip.outward,
        };
        let top = MeridianCurve::Line(hs((0.0, 0.0), (0.0, 1.0)));
        let ball = MeridianCurve::Circle {
            z_c,
            radius: r,
            outward: 1.0,
        };
        let tol = 1e-6;
        let at = |n2, q: [(f64, f64); 2], s, d| {
            closed_curved_section(s, [top, n2], q, d, parallel(), tol)
        };
        assert!(at(ball, [q1, q2], strip, 0.2).is_none());
        let got = at(ball, [q1, q2], strip, 2.0).unwrap();
        assert!((got - 48f64.sqrt()).abs() < 1e-12, "{got}");
        assert!(at(ball, [q1, q2], strip, 10.0).is_none());
        let cavity = MeridianCurve::Circle {
            z_c,
            radius: r,
            outward: -1.0,
        };
        assert!(at(cavity, [q1, q2], strip, 2.0).is_none());
        let (c1, c2) = ((9.0, 0.0), (6.0, -14.0));
        assert!(at(cavity, [c1, c2], chord(c1, c2), 2.0).is_none());
    }

    /// The pin's `closed_curved_section_handles_two_coaxial_spheres`: balls of radius 10 about
    /// `z = 0` and `z = 12` (the solid their common part) meet at `(8, 6)`; a cylinder band
    /// between `z = 5.5` and `6.5` at `r = √57.75`. Open at 0.1 (the ridge at √(9.9² - 36) =
    /// 7.874 outside 7.499); at 2 the ridge √28 is inside 5.599.
    #[test]
    fn a_waist_band_between_two_coaxial_balls_closes() {
        let s1 = MeridianCurve::Circle {
            z_c: 0.0,
            radius: 10.0,
            outward: 1.0,
        };
        let s2 = MeridianCurve::Circle {
            z_c: 12.0,
            radius: 10.0,
            outward: 1.0,
        };
        let q1 = ((100.0 - 6.5 * 6.5_f64).sqrt(), 5.5);
        let q2 = ((100.0 - 6.5 * 6.5_f64).sqrt(), 6.5);
        let strip = hs((q1.0, 6.0), (1.0, 0.0));
        let tol = 1e-6;
        let at = |d| closed_curved_section(strip, [s2, s1], [q1, q2], d, parallel(), tol);
        assert!(at(0.1).is_none());
        let got = at(2.0).unwrap();
        assert!((got - 28f64.sqrt()).abs() < 1e-12, "{got}");
    }
}
