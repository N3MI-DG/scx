// Written for solidcorex. Apache-2.0.
//! A planar shared trim can separate a cylindrical round from a
//! spline corner, even at a pole where the spline collapses.

use scx_brep::{EdgeId, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    interval::Ivl,
    vector3d::{Point3, Vec3},
};
use scx_surface::{
    Surface,
    rim_plane::{hulls_in_domain, past_hulls},
};

/// Bound travel along a generator. For plane normal n and ruling
/// direction z the absolute rate per unit length is
/// |n.z| / (|n| |z|). A parallel ruling proves nothing.
fn travel(n: Vec3, z: Vec3, past: f64, reach: f64) -> Option<f64> {
    let n = n.map(Ivl::from);
    let z = z.map(Ivl::from);
    let dot = z.dot(n);
    let speed = dot.lo.max(-dot.hi);
    if !speed.is_finite() || speed <= 0. || !past.is_finite() || !reach.is_finite() {
        return None;
    }
    let along = (Ivl::from(past) + Ivl::from(reach)) * n.norm() * z.norm() / Ivl::from(speed);
    along.hi.is_finite().then_some(along.hi)
}

/// A cylinder and a spline patch meeting along an oblique planar
/// edge. Walk a cylinder ruling from a common point towards the
/// spline side. In that direction signed height increases strictly.
/// The finite face must end by its greatest boundary height. Thus
/// the overlap of the two height ranges divided by the ruling's
/// normal speed bounds the distance to the wall's boundary. The first
/// exit may be through a side edge instead of the shared trim.
pub(super) fn near_trim(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Option<()> {
    let &[id] = shared else { return None };
    let (wall, c, patch, net) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(c), Surface::Nurbs(n)) => (a, c, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(c)) => (b, c, a, n),
        _ => return None,
    };
    let edge = wall.uses().find(|u| u.edge().id() == id)?.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if !matches!(curve, Curve::Nurbs(_)) || edge.fins().len() != 2 {
        return None;
    }
    let plane = scx_curve::plane_of::plane_of(&[(curve, *interval)], allowed).ok()??;
    let o = plane.origin;
    let n = plane.normal.as_vec();
    wall.uv_box()?;
    let z = c.frame().z().as_vec();
    let mut low = plane.deviation;
    let mut high = low;
    let norm = n.map(Ivl::from).norm();
    let origin = o.map(Ivl::from);
    let signed = |p: Point3<Ivl>| (p - origin).dot(n.map(Ivl::from)) / norm;
    for u in wall.uses() {
        stop.check().ok()?;
        if u.edge().id() == id {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let (a, b) = (interval.min(), interval.max());
        let h = if matches!(curve, Curve::Line(_)) {
            let x = signed(curve.enclose_over(a, a));
            let y = signed(curve.enclose_over(b, b));
            Ivl::new(x.lo.min(y.lo), x.hi.max(y.hi))
        } else {
            signed(curve.enclose_over(a, b))
        };
        if !h.lo.is_finite() || !h.hi.is_finite() {
            return None;
        }
        low = low.max(-h.lo);
        high = high.max(h.hi);
        if low > allowed && high > allowed {
            return None;
        }
    }
    // A wall bounded below by -low meets the net only up to the
    // net's greatest height. Reverse both signs for the upper bound.
    let hulls = hulls_in_domain(net, &patch.uv_box()?)?;
    let mut gap = 0f64;
    // No recorded bound does not imply a zero gap. Measure every
    // use, including the shared trim. The gap enters twice, once
    // for the height range and once to reach the edge in space.
    for u in wall.uses() {
        stop.check().ok()?;
        let scx_brep::UseGeom::Pcurve {
            curve: q,
            interval: on,
        } = u.geom()
        else {
            return None;
        };
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        if on != interval {
            return None;
        }
        // Reserve half the allowance for travel. The gap enters
        // twice, so try to bound it by a quarter. The final test
        // uses the measured gap and accounts for the slope.
        let cap = allowed * 0.25;
        gap = gap.max(super::band::image_gap(
            wall.surface(),
            q,
            curve,
            (on.min(), on.max()),
            cap,
            cap,
            || {
                stop.check().ok()?;
                budget.charge(1).ok()
            },
        )?);
    }
    for (way, reach) in [(1., low), (-1., high)] {
        if reach > allowed {
            continue;
        }
        let past = past_hulls(&hulls, o, n, way)?;
        let dist = travel(n, z, past, (Ivl::from(reach) + Ivl::from(gap)).hi)?;
        if (Ivl::from(dist) + Ivl::from(gap)).hi <= allowed {
            return Some(());
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn travel_includes_both_sides_and_the_slope() {
        let n = Vec3::new(3., 0., 4.);
        let allowance = 1e-5;
        for z in [Vec3::Z, -Vec3::Z] {
            let d = travel(n, z, 3e-6, 4e-6);
            assert!(d.is_some_and(|x| (8.75e-6..allowance).contains(&x)));
            assert!(travel(n, z, 4.1e-6, 4e-6).is_some_and(|x| x > allowance));
        }
        assert!(travel(n, Vec3::Y, 0., 0.).is_none());
    }
}
