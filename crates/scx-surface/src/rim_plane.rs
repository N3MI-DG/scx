// Written for solidcorex. Apache-2.0.
//! A NURBS net's rim row's plane, and how far another surface reaches past a plane (rows
//! PF2714, PF3608, PF3699): the readings two proofs share, scx-boolean's
//! `tangent_along::stands_clear` (a wall standing on its rim's plane meets the other face only
//! along the rim) and scx-check's sides proof (a net whose far rows clear its rim's plane, the
//! other face beyond it, meets that face only beside its rim).
//!
//! The plane is the rim row's own: through its first point, normal its Newell normal (the
//! row's polygon closed back to its first point). Any plane would do; the proofs check it.
//! The reach past it is the most `s h` (`h` the height over the plane along its unit normal,
//! `s` the side) over the other surface's certified piece boxes ([`past_boxes`], read at
//! their corners, `h` being linear) or over its Bézier patches' control points
//! ([`past_hulls`]: a patch with positive weights lies in its control hull). A box of an
//! oblique wall's piece reaches past the plane by the wall's slant where the hull reads only
//! rounding (PF3608: two lofted bands on one oblique section), so callers take the tighter.

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::hull::Hulls;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The plane of the net's rim row where `axis` (the index across) is at its least (`high`
/// false) or greatest: through its first point, normal the row's Newell normal (the
/// polygon closed back to its first point), of any length. `None` for a row with no area (a
/// pole, a straight row).
#[must_use]
pub fn rim_plane(net: &NurbsSurface<3>, axis: ParamAxis, high: bool) -> Option<(Point3, Vec3)> {
    let nu = net.knot_vector(ParamAxis::U).point_count();
    let nv = net.knot_vector(ParamAxis::V).point_count();
    let points = net.points().points();
    let row: Vec<Vec3> = match axis {
        ParamAxis::U => {
            let i = if high { nu.checked_sub(1)? } else { 0 };
            (0..nv)
                .map(|j| points.get(i * nv + j).copied())
                .collect::<Option<Vec<_>>>()?
        }
        ParamAxis::V => {
            let j = if high { nv.checked_sub(1)? } else { 0 };
            (0..nu)
                .map(|i| points.get(i * nv + j).copied())
                .collect::<Option<Vec<_>>>()?
        }
    }
    .into_iter()
    .map(|[x, y, z]| Vec3::new(x, y, z))
    .collect();
    let first = *row.first()?;
    let normal = row
        .iter()
        .zip(row.iter().cycle().skip(1))
        .fold(Vec3::ZERO, |n, (a, b)| n + (*a - first).cross(*b - first));
    // A row whose polygon has no area has no plane of its own; a nearly flat one's rounding
    // is held by the readers, which divide by the normal's enclosed length.
    let len = normal.length();
    (len > 0.0 && len.is_finite()).then(|| (Point3::new(first.x, first.y, first.z), normal))
}

/// The most `s h` over the corners of `boxes` (a box's points are within its corners'
/// range of the linear `h`), at least zero: how far past the plane through `o` with normal
/// `z` (any length) on the side `s` the boxes reach. `None` when not finite.
#[must_use]
pub fn past_boxes(boxes: &[Extent3d], o: Point3, z: Vec3, s: f64) -> Option<f64> {
    let len = length(z);
    let mut most = 0.0_f64;
    for b in boxes {
        for q in b.corners() {
            let h = ((Ivl::from(q.x) - Ivl::from(o.x)) * Ivl::from(z.x)
                + (Ivl::from(q.y) - Ivl::from(o.y)) * Ivl::from(z.y)
                + (Ivl::from(q.z) - Ivl::from(o.z)) * Ivl::from(z.z))
                / len;
            let v = if s > 0.0 { h.hi } else { -h.lo };
            if !v.is_finite() {
                return None;
            }
            most = most.max(v);
        }
    }
    Some(most)
}

/// [`past_boxes`] read from the convex hulls of a NURBS surface's Bézier patches: the most
/// `s h` over their control points (a patch with positive weights lies in their hull, so
/// `h`, linear, is at most its greatest over them), at least zero. `None` when not finite.
#[must_use]
pub fn past_hulls(hulls: &Hulls, o: Point3, z: Vec3, s: f64) -> Option<f64> {
    let len = length(z);
    let zo = Ivl::from(o.x) * Ivl::from(z.x)
        + Ivl::from(o.y) * Ivl::from(z.y)
        + Ivl::from(o.z) * Ivl::from(z.z);
    let mut most = 0.0_f64;
    for hull in (0..).map_while(|k| hulls.get(k)) {
        let h = (hull.range_along(z) - zo) / len;
        let v = if s > 0.0 { h.hi } else { -h.lo };
        if !v.is_finite() {
            return None;
        }
        most = most.max(v);
    }
    Some(most)
}

/// The hulls of `net`'s Bézier patches over `uv` ([`NurbsSurface::hulls_over`]) where `uv`
/// lies inside the net's domain; `None` past it, where a box reads the continuation (a wrapped
/// copy or an extension) that no patch holds, so the piece boxes alone bound it (as
/// scx-bodyq's `hull_reach`).
#[must_use]
pub fn hulls_in_domain(net: &NurbsSurface<3>, uv: &Extent2d) -> Option<Hulls> {
    let d = net.domain();
    let inside = d.min().x <= uv.min().x
        && uv.max().x <= d.max().x
        && d.min().y <= uv.min().y
        && uv.max().y <= d.max().y;
    if inside { net.hulls_over(uv) } else { None }
}

/// The enclosed length of `z`.
fn length(z: Vec3) -> Ivl {
    (Ivl::from(z.x) * Ivl::from(z.x)
        + Ivl::from(z.y) * Ivl::from(z.y)
        + Ivl::from(z.z) * Ivl::from(z.z))
    .sqrt()
}
