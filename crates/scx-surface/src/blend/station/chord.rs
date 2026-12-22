// Written for solidcorex. Apache-2.0.
//! Whether the chord of a chamfer held from the edge stays inside its faces' sections (row
//! `PF6641`).

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{ABOVE, GAUSS8, heading, seam_point, walk_section};
use crate::Surface;
use crate::blend::{Blend, Size, StationError};

/// How often a cubic is halved to settle its sign: past 2^-20 of a node's interval it touches
/// zero.
const HALVED: usize = 20;

/// A piece of a support's section: along `surface` from `from` to its point at `uv`.
struct Leg<'a> {
    surface: &'a Surface,
    from: Vec3,
    uv: Point2,
}

/// A section from the spine's point to its foot: one leg, or two across the seam a foot rolled
/// over.
struct Path<'a> {
    first: Leg<'a>,
    then: Option<Leg<'a>>,
    foot: Vec3,
}

impl Blend {
    /// The support whose section the chord crosses short of its foot, of the station at `t` with
    /// its feet at `uv`; `None` where the chord stays inside both, and for every size but
    /// [`Size::Chords`]. `tol` is how far apart two points are one.
    ///
    /// Such a chamfer holds each foot its distance along its face's section from the spine's
    /// point `c`, however the face bends on the way. What it cuts off is the region between the
    /// two sections and the chord, so both sections run on `c`'s side of the chord from `c` to
    /// their feet. Where a face falls away and rises again, a foot past the valley sees the
    /// other one only through the face: the chord leaves the body and comes back, and no chamfer
    /// of that size is there.
    ///
    /// Read in the station's plane by the signed distance from the chord's line, at the points
    /// and slopes of the section at the nodes its length is read at and at both its ends, by the
    /// cubic between each two: sampled, as the length is (`Owed::ChamferAlong`). At the foot the
    /// distance is zero and its slope decides. A plane's section is a straight line from `c`,
    /// which meets the chord at the foot alone.
    ///
    /// # Errors
    ///
    /// [`StationError::NoSection`] where a section does not read.
    pub fn chord_crosses(
        &self,
        t: f64,
        uv: [Point2; 2],
        tol: f64,
    ) -> Result<Option<usize>, StationError> {
        if !matches!(self.size(), Size::Chords(_)) {
            return Ok(None);
        }
        let (c, d) = heading(self, t);
        let unread = |support| StationError::NoSection { t, support };
        let [uv0, uv1] = uv;
        let p0 = self.path(0, t, (c, d), uv0, tol).ok_or_else(|| unread(0))?;
        let p1 = self.path(1, t, (c, d), uv1, tol).ok_or_else(|| unread(1))?;
        // the chord's normal in the plane, toward the spine's point
        let across = d.cross(p1.foot - p0.foot);
        let from = (c - p0.foot).dot(across);
        let across = if from < 0.0 { -across } else { across };
        for (k, path) in [p0, p1].iter().enumerate() {
            if !path.stays((c, d), across).ok_or_else(|| unread(k))? {
                return Ok(Some(k));
            }
        }
        Ok(None)
    }

    /// The section of support `k` to its foot at `uv`.
    fn path(
        &self,
        k: usize,
        t: f64,
        (c, d): (Vec3, Vec3),
        uv: Point2,
        tol: f64,
    ) -> Option<Path<'_>> {
        let support = self.supports().get(k)?;
        let surface = support.surface();
        let foot = surface.jet::<0>(uv, ABOVE).get(0, 0)?;
        let whole = |from| Path {
            first: Leg { surface, from, uv },
            then: None,
            foot,
        };
        let Some(lead) = support.lead_at(t) else {
            return Some(whole(c));
        };
        let Some(seam) = seam_point(lead, c, d, foot) else {
            // as the length: at a joint the section is the support's own
            return lead.past.is_some().then(|| whole(c));
        };
        let x = seam - Point3::ORIGIN;
        if (x - c).length() <= tol {
            return Some(whole(x));
        }
        let stop = scx_num::budget::Stop::new();
        let first = Leg {
            surface: &lead.surface,
            from: c,
            uv: lead
                .surface
                .point_near(
                    seam,
                    lead.seed,
                    &mut scx_num::budget::Budget::unlimited(),
                    &stop,
                )
                .ok()??,
        };
        // a foot on the seam, or short of it by the faces' tolerance, ends the first leg
        if (foot - x).length() <= tol || (foot - x).dot(x - c) < 0.0 {
            return Some(Path {
                first,
                then: None,
                foot: x,
            });
        }
        Some(Path {
            first,
            then: Some(Leg {
                surface,
                from: x,
                uv,
            }),
            foot,
        })
    }
}

impl Path<'_> {
    /// Whether the section stays on the side `across` points to of the line through its foot
    /// square to `across`, up to the foot. `None` where it does not read.
    fn stays(&self, (c, d): (Vec3, Vec3), across: Vec3) -> Option<bool> {
        let last = self.then.as_ref().unwrap_or(&self.first);
        if self.then.is_some() && !self.first.stays((c, d), across, self.foot, false)? {
            return Some(false);
        }
        last.stays((c, d), across, self.foot, true)
    }
}

impl Leg<'_> {
    /// [`Path::stays`] of one leg, the line through `on`; `ends` where the leg ends there.
    fn stays(&self, (c, d): (Vec3, Vec3), across: Vec3, on: Vec3, ends: bool) -> Option<bool> {
        let side = |p: Vec3| (p - on).dot(across);
        if matches!(self.surface, Surface::Plane(_)) {
            let end = self.surface.jet::<0>(self.uv, ABOVE).get(0, 0)?;
            return Some(side(self.from) > 0.0 && (ends || side(end) > 0.0));
        }
        let nodes = || {
            let inner = GAUSS8.iter().rev().map(|&(node, _)| node);
            core::iter::once(1.0).chain(inner).chain([0.0])
        };
        let mut read = Vec::with_capacity(GAUSS8.len() + 2);
        walk_section(self.surface, (c, d), self.from, self.uv, nodes(), |p, v| {
            read.push((side(p), v.dot(across)));
        })?;
        let taus: Vec<f64> = nodes().collect();
        // from the foot back: each cubic from the point nearer the start
        for (k, (tau, at)) in taus.windows(2).zip(read.windows(2)).enumerate() {
            let (&[far, near], &[(q1, v1), (q0, v0)]) = (tau, at) else {
                return None;
            };
            let third = (far - near) / 3.0;
            let foot = ends && k == 0;
            let q1 = if foot { 0.0 } else { q1 };
            let cubic = [q0, q0 + v0 * third, q1 - v1 * third, q1];
            if !cubic.iter().all(|b| b.is_finite()) {
                return None;
            }
            if !positive(cubic, foot, HALVED) {
                return Some(false);
            }
        }
        Some(true)
    }
}

/// Whether the cubic of the Bernstein coefficients `b` stays above zero, but for its end where
/// that is zero (`foot`).
fn positive(b: [f64; 4], foot: bool, halved: usize) -> bool {
    let [b0, b1, b2, b3] = b;
    // before a zero end the cubic has the sign of the coefficient next to it
    if b0 <= 0.0 || if foot { b2 <= 0.0 } else { b3 <= 0.0 } {
        return false;
    }
    if b1 > 0.0 && b2 > 0.0 {
        return true;
    }
    if halved == 0 {
        return false;
    }
    let mid = |a: f64, b: f64| 0.5 * (a + b);
    let (ab, bc, cd) = (mid(b0, b1), mid(b1, b2), mid(b2, b3));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    let m = mid(abc, bcd);
    positive([b0, ab, abc, m], false, halved - 1) && positive([m, bcd, cd, b3], foot, halved - 1)
}

#[cfg(test)]
mod tests {
    use super::positive;

    /// Cubics by their Bernstein coefficients: above zero throughout, dipping below it between
    /// its ends, touching it, and ending at zero from above and from below.
    #[test]
    fn a_cubic_is_read_between_its_ends() {
        assert!(positive([1.0, 1.0, 1.0, 1.0], false, 20));
        // its middle is (1 - 3 + 3 (-1) + 1) / 8 < 0
        assert!(!positive([1.0, -1.0, -1.0, 1.0], false, 20));
        // its middle is (1 - 0.3 - 0.3 + 1) / 8 > 0, its inner coefficients below zero
        assert!(positive([1.0, -0.1, -0.1, 1.0], false, 20));
        // 3 (1 - 2 t)^2: a double zero at the middle
        assert!(!positive([3.0, -1.0, -1.0, 3.0], false, 20));
        assert!(positive([1.0, 1.0, 0.1, 0.0], true, 20));
        assert!(!positive([1.0, 1.0, -0.1, 0.0], true, 20));
        assert!(!positive([1.0, 1.0, 0.0, 0.0], true, 20));
        // dips and comes back above zero before the zero end
        assert!(!positive([1.0, -2.0, 0.5, 0.0], true, 20));
    }
}
