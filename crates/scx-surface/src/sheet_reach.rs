// Written for solidcorex. Apache-2.0.
//! How far a piece of one surface strays from another, certified (row PF3987): the largest
//! distance from any point of `s` over a uv box to the surface `g`, enclosed from above, for
//! any pair of kinds whose partials enclose over a box ([`Patch::jet`]), procedural ones
//! included, which no kind's closed form bounds.
//!
//! **The bound.** Over a box `B` of `s`'s with middle `m`, take any map `phi` from `B` into
//! `g`'s parameters: every `s(u)` lies within `|D(u)|` of the point `g(phi(u))` of `g`,
//! `D(u) = s(u) - g(phi(u))`, so within it of `g`. With `phi` affine, `phi(u) = w + A (u - m)`
//! (`w` near the foot of `s(m)` on `g`, `A` the least-squares fit of `g`'s partials at `w` to
//! `s`'s at `m`), the mean value theorem along the segment from `m` gives
//! `|D(u)| <= |D(m)| + |D_u| h_u + |D_v| h_v` over the box, `h` its half widths and `D_u`,
//! `D_v` enclosed by `s`'s partials over `B` less `g`'s over the box `phi(B)` times `A`'s
//! columns. Taylor's theorem to second order gives
//! `|D(m)| + |D_u(m)| h_u + |D_v(m)| h_v + (|D_uu| h_u^2 + 2 |D_uv| h_u h_v + |D_vv| h_v^2) / 2`,
//! the second partials over the box ([`Patch::jet`]); the smaller of the two is the box's.
//! A map that is no foot loosens the bound but never breaks it, so `w` and `A` are plain
//! floating point; every enclosure is in intervals.
//!
//! **The pieces.** The partials' widths shrink with the box, so the bound tends to `|D(m)|`;
//! a box whose bound is over the aim is halved across the side that adds more to it, each half
//! with its own map (one Gauss-Newton step of `w` from the parent's map), up to
//! [`MAX_PIECES`]. Where `g` is procedural the image box must lie in its domain (a point
//! past it is no point of `g`'s); an analytic kind's formula holds everywhere. A NURBS
//! surface on either side is not read here: a box over a knot would read one span's
//! polynomial past its end.

use crate::Surface;
use crate::patch::{Jet1, Patch};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

/// The most boxes the piece is cut into: past it the largest bound found is returned as it
/// stands.
const MAX_PIECES: usize = 256;

/// The largest distance from any point of `s` over `uv` to the surface `g`, enclosed from
/// above (the module's bound), where it is proved at most `aim`: the box cut until every
/// piece's bound is, within [`MAX_PIECES`] reads. `holds` tells of a box (a point's for the
/// point) whether the piece's trim proves it holds no point of the piece (`Some(false)`) or
/// only points of it (`Some(true)`); `None` where it may hold both. A box holding none is
/// passed over: the piece's own points are bounded, not its uv box's. `near` is a point of `g`'s parameters near the foot of `uv`'s middle on `g`
/// (the caller's foot; any point gives a bound, a far one a loose one). `None` where it is
/// not so proved (a middle in the piece stands past `aim` from its map's point, or the
/// reads ran out), where a surface is NURBS, a jet is not finite, the least-squares fit is singular,
/// or an image box is wider than a procedural `g`'s domain.
// perf: up to `MAX_PIECES` pairs of second-order jets over boxes and three point jets each; asked only
// where no kind's closed form bounds the pair.
#[must_use]
pub fn sheet_reach(
    s: &Surface,
    uv: Extent2d,
    g: &Surface,
    near: Point2,
    aim: f64,
    mut holds: impl FnMut(&Extent2d) -> Option<bool>,
) -> Option<f64> {
    if matches!(s, Surface::Nurbs(_)) || matches!(g, Surface::Nurbs(_)) {
        return None;
    }
    let mut todo = vec![(uv, near)];
    let mut worst: f64 = 0.0;
    let mut read = 0;
    while let Some((b, w)) = todo.pop() {
        if holds(&b) == Some(false) {
            continue;
        }
        read += 1;
        let piece = Piece::read(s, b, g, w)?;
        // A middle of the piece's past the aim from its map's point (its foot to a
        // Gauss-Newton step): the piece stands past the aim there, and no cut proves it
        // within.
        let at_middle = Extent2d::from_corners(b.mid(), b.mid());
        if piece.middle > aim && at_middle.is_some_and(|c| holds(&c) == Some(true)) {
            return None;
        }
        if piece.bound <= aim {
            worst = worst.max(piece.bound);
            continue;
        }
        if read + todo.len() >= MAX_PIECES {
            return None;
        }
        let (lo, hi) = piece.halves(b)?;
        for h in [lo, hi] {
            let m = h.mid();
            let w = piece.step(s, g, m)?;
            todo.push((h, w));
        }
    }
    Some(worst)
}

/// One box's read: its map's `w` and `A` (`a[i][j]`: the `i`th parameter of `g`'s along the
/// `j`th of `s`'s), its bound, and what each side adds to it.
struct Piece {
    w: Point2,
    a: [[f64; 2]; 2],
    m: Point2,
    /// `|D(m)|`, rounded up.
    middle: f64,
    bound: f64,
    adds: [f64; 2],
}

impl Piece {
    fn read(s: &Surface, b: Extent2d, g: &Surface, w: Point2) -> Option<Self> {
        let m = b.mid();
        let at = |x: f64| Ivl::from(x);
        let sm = Patch::at(s, m)?.jet1(at(m.x), at(m.y))?;
        let gw = Patch::at(g, w)?.jet1(at(w.x), at(w.y))?;
        let a = fit(&gw, &sm)?;
        let (hu, hv) = (0.5 * b.x_length(), 0.5 * b.y_length());
        // The image box `w + A (B - m)`, each row's half width the magnitudes' sum.
        let half = [
            a[0][0].abs() * hu + a[0][1].abs() * hv,
            a[1][0].abs() * hu + a[1][1].abs() * hv,
        ];
        let wide = |c: f64, h: f64| Ivl::checked(c - h, c + h);
        // A procedural `g`'s image box kept in its domain: `w` moved in by what the box
        // passes an end by (any `w` gives a bound; a point past the domain is no point of
        // `g`'s, so a piece standing past it is read as far as it is from the edge).
        let (w, gw) = match g {
            Surface::Procedural(p) => {
                let d = p.domain();
                let at_w = Point2::new(inside(d.u, w.x, half[0])?, inside(d.v, w.y, half[1])?);
                if at_w == w {
                    (w, gw)
                } else {
                    (at_w, Patch::at(g, at_w)?.jet1(at(at_w.x), at(at_w.y))?)
                }
            }
            _ => (w, gw),
        };
        let (iu, iv) = (wide(w.x, half[0]), wide(w.y, half[1]));
        let sb = Patch::at(s, m)?.jet(wide(m.x, hu), wide(m.y, hv))?;
        let gb = Patch::at(g, w)?.jet(iu, iv)?;
        let [[a00, a01], [a10, a11]] = a.map(|r| r.map(Ivl::from));
        // `D`'s first partials: `s`'s less `g`'s through `A`'s columns.
        let first = |su: Vec3<Ivl>, sv: Vec3<Ivl>, gu: Vec3<Ivl>, gv: Vec3<Ivl>| {
            let d = |own: Vec3<Ivl>, x: Ivl, y: Ivl| {
                Vec3::new(
                    own.x - (gu.x * x + gv.x * y),
                    own.y - (gu.y * x + gv.y * y),
                    own.z - (gu.z * x + gv.z * y),
                )
            };
            (d(su, a00, a10), d(sv, a01, a11))
        };
        let d0 = Vec3::new(sm.p.x - gw.p.x, sm.p.y - gw.p.y, sm.p.z - gw.p.z);
        let middle = length(d0);
        // The mean value theorem: the first partials over the box.
        let (du, dv) = first(sb.su, sb.sv, gb.su, gb.sv);
        let mean = up_sum(&[middle, up_mul(length(du), hu), up_mul(length(dv), hv)]);
        // Taylor's to second order: the first partials at the middle, the second over the
        // box (`D_ij = s_ij - sum g_kl A_ki A_lj`), half `h^T |D''| h`. Its terms go as the
        // box's square and cube where the mean value's go as its size, so a wide box of two
        // close surfaces closes in fewer cuts.
        let (dum, dvm) = first(sm.su, sm.sv, gw.su, gw.sv);
        let second = |own: Vec3<Ivl>, (x0, x1): (Ivl, Ivl), (y0, y1): (Ivl, Ivl)| {
            let k =
                |uu: Ivl, uv: Ivl, vv: Ivl| uu * x0 * y0 + uv * (x0 * y1 + x1 * y0) + vv * x1 * y1;
            Vec3::new(
                own.x - k(gb.suu.x, gb.suv.x, gb.svv.x),
                own.y - k(gb.suu.y, gb.suv.y, gb.svv.y),
                own.z - k(gb.suu.z, gb.suv.z, gb.svv.z),
            )
        };
        let (cu, cv) = ((a00, a10), (a01, a11));
        let (duu, duv, dvv) = (
            second(sb.suu, cu, cu),
            second(sb.suv, cu, cv),
            second(sb.svv, cv, cv),
        );
        let taylor = up_sum(&[
            middle,
            up_mul(length(dum), hu),
            up_mul(length(dvm), hv),
            up_mul(0.5 * length(duu), up_mul(hu, hu)),
            up_mul(length(duv), up_mul(hu, hv)),
            up_mul(0.5 * length(dvv), up_mul(hv, hv)),
        ]);
        let bound = mean.min(taylor);
        // What each direction adds to the bound beyond the middle's (the mixed term shared):
        // the box is cut across the one that adds more.
        let mixed = 0.5 * length(duv) * hu * hv;
        let adds = [
            (length(du) * hu).min(length(dum) * hu + 0.5 * length(duu) * hu * hu + mixed),
            (length(dv) * hv).min(length(dvm) * hv + 0.5 * length(dvv) * hv * hv + mixed),
        ];
        bound.is_finite().then_some(Self {
            w,
            a,
            m,
            middle,
            bound,
            adds,
        })
    }

    /// The box halved across the side that adds more to its bound.
    fn halves(&self, b: Extent2d) -> Option<(Extent2d, Extent2d)> {
        let (lo, hi) = (b.min(), b.max());
        let m = self.m;
        if self.adds[0] >= self.adds[1] {
            Some((
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ))
        } else {
            Some((
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ))
        }
    }

    /// The map's `w` for a box about `m`: this one's affine image, then one Gauss-Newton step
    /// of `s(m)`'s foot on `g` from it. Plain floating point (any `w` gives a bound).
    fn step(&self, s: &Surface, g: &Surface, m: Point2) -> Option<Point2> {
        let (du, dv) = (m.x - self.m.x, m.y - self.m.y);
        let w = Point2::new(
            self.w.x + self.a[0][0] * du + self.a[0][1] * dv,
            self.w.y + self.a[1][0] * du + self.a[1][1] * dv,
        );
        let at = |x: f64| Ivl::from(x);
        let gw = Patch::at(g, w)?.jet1(at(w.x), at(w.y))?;
        let p = s.point(m);
        let r = [p.x - gw.p.x.mid(), p.y - gw.p.y.mid(), p.z - gw.p.z.mid()];
        let [x, y] = least_squares(&gw, [r])?[0];
        let next = Point2::new(w.x + x, w.y + y);
        (next.x.is_finite() && next.y.is_finite()).then_some(next)
    }
}

/// The middle `c` of a range `h` either side moved into the domain `d`'s range (a period's
/// for a periodic one) with a margin for the box's rounding; `None` where the range is wider
/// than the domain's.
fn inside(d: ParamDomain, c: f64, h: f64) -> Option<f64> {
    let (lo, hi) = match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
        ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
        ParamDomain::Unbounded => return Some(c),
    };
    let size = |x: f64| if x.is_finite() { x.abs() } else { 0.0 };
    let margin = h + 8.0 * f64::EPSILON * (size(lo) + size(hi) + c.abs() + h);
    if 2.0 * margin >= hi - lo {
        return None;
    }
    Some(c.clamp(lo + margin, hi - margin))
}

/// `A`: `g`'s partials at `w` fitted to `s`'s at `m` by least squares.
fn fit(g: &Jet1, s: &Jet1) -> Option<[[f64; 2]; 2]> {
    let mid = |v: Vec3<Ivl>| [v.x.mid(), v.y.mid(), v.z.mid()];
    let [cu, cv] = least_squares(g, [mid(s.su), mid(s.sv)])?;
    Some([[cu[0], cv[0]], [cu[1], cv[1]]])
}

/// For each right-hand side `r`, the `x` least `|G x - r|`, `G` the 3 by 2 of `g`'s partials'
/// middles. `None` where `G^T G` is singular.
fn least_squares<const N: usize>(g: &Jet1, rs: [[f64; 3]; N]) -> Option<[[f64; 2]; N]> {
    let mid = |v: Vec3<Ivl>| [v.x.mid(), v.y.mid(), v.z.mid()];
    let (gu, gv) = (mid(g.su), mid(g.sv));
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (uu, uv, vv) = (dot(gu, gu), dot(gu, gv), dot(gv, gv));
    let det = uu * vv - uv * uv;
    if !(det.is_finite() && det > f64::EPSILON * uu * vv) {
        return None;
    }
    Some(rs.map(|r| {
        let (bu, bv) = (dot(gu, r), dot(gv, r));
        [(vv * bu - uv * bv) / det, (uu * bv - uv * bu) / det]
    }))
}

/// The largest length of a vector of the enclosure, rounded up.
fn length(v: Vec3<Ivl>) -> f64 {
    let sq = |x: Ivl| {
        let m = Ivl::from(x.mag());
        m * m
    };
    (sq(v.x) + sq(v.y) + sq(v.z)).sqrt().hi
}

/// `a b` for non-negative `a`, `b`, rounded up.
fn up_mul(a: f64, b: f64) -> f64 {
    (Ivl::from(a) * Ivl::from(b)).hi
}

/// The sum of non-negative terms, rounded up.
fn up_sum(xs: &[f64]) -> f64 {
    xs.iter().fold(Ivl::from(0.0), |s, &x| s + Ivl::from(x)).hi
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Plane};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    fn frame(o: Point3, z: Vec3<f64>, x: Vec3<f64>) -> Frame {
        Frame::new(o, z, x).unwrap()
    }

    fn cylinder(r: f64) -> Surface {
        let f = frame(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Two coaxial cylinders `1e-6` apart in radius: the bound closes on the gap, and no
    /// aim under it is met.
    #[test]
    fn coaxial_cylinders_bound_their_radii_gap() {
        let (s, g) = (cylinder(1.0), cylinder(1.0 + 1e-6));
        let uv = Extent2d::from_bounds(0.1, 0.0, 0.15, 2.0).unwrap();
        let r = sheet_reach(&s, uv, &g, uv.mid(), 1.5e-6, |_| None).unwrap();
        assert!((1e-6..1.5e-6).contains(&r), "{r}");
        assert!(sheet_reach(&s, uv, &g, uv.mid(), 0.9e-6, |_| None).is_none());
    }

    /// A cylinder's strip against the plane tangent to it along its middle ruling: the
    /// bound holds the farthest point (read at 101 stations) and stays within half again of
    /// it; a box the trim proves empty is passed over.
    #[test]
    fn a_strip_against_its_tangent_plane_holds_the_sagitta() {
        let s = cylinder(2.0);
        // The plane x = 2, tangent along u = 0.
        let g = Surface::Plane(Plane::new(frame(
            Point3::new(2.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )));
        let t = 1e-3;
        let uv = Extent2d::from_bounds(-t, 0.0, t, 1.0).unwrap();
        let far = (0..=100)
            .map(|i| {
                let u = -t + 2.0 * t * f64::from(i) / 100.0;
                (s.point(Point2::new(u, 0.5)).x - 2.0).abs()
            })
            .fold(0.0, f64::max);
        let r = sheet_reach(&s, uv, &g, Point2::new(0.0, 0.5), 1.5 * far, |_| None).unwrap();
        assert!(r >= far && r <= 1.5 * far, "{r} {far}");
        // Only the half u < 0 holds the piece: its far side is the same by symmetry, and a
        // box the trim proves outside is never read.
        let half = sheet_reach(&s, uv, &g, Point2::new(0.0, 0.5), 1.5 * far, |b| {
            (b.min().x >= 0.0).then_some(false)
        })
        .unwrap();
        assert!(half >= far && half <= r, "{half} {r}");
    }
}
