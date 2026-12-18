// Written for solidcorex. Apache-2.0.
//! repin-c15, the pin's #33630
//! (`deform_keeps_the_side_of_a_kept_tangent_and_reads_a_rational_tangent_from_its_points`):
//! a spline's start moved with the tangent it already has asked for keeps its side (the end
//! region is only moved, so its first and second derivatives stay); a rational start's
//! tangent is read from its points, and turned to the one asked; a tangent asked square to
//! the curve's plane turns the end onto it, at either end, and does not flatten it.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_curve::{Curve, EndTangent, EndTarget};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

const KNOTS: [f64; 10] = [0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0];

/// The cubic on [`KNOTS`] through `[x, y, w]` control points in the plane `z = 0`.
fn cubic(pts: &[[f64; 3]]) -> Curve {
    let points = pts.iter().map(|&[x, y, _]| [x, y, 0.0]).collect();
    let weights: Vec<f64> = pts.iter().map(|p| p[2]).collect();
    let rational = weights.iter().any(|&w| w != 1.0);
    let k = KnotVector::new(3, KNOTS.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, points, rational.then_some(weights)).unwrap(),
    ))
}

/// The point and first two derivatives at `t`.
fn jet(c: &Curve, t: f64) -> [Vec3; 3] {
    let side = if t < 0.5 {
        Approach::Above
    } else {
        Approach::Below
    };
    let j = c.jet::<2>(t, side);
    [j.point - Point3::ORIGIN, j.d[0], j.d[1]]
}

fn unit(v: Vec3) -> Vec3 {
    v.normalized().unwrap().as_vec()
}

fn deformed(c: &Curve, start: EndTarget, end: EndTarget) -> Curve {
    c.deformed_to_ends(Extent1d::new(0.0, 1.0).unwrap(), &start, &end)
        .unwrap()
        .curve
}

#[test]
fn deform_keeps_the_side_of_a_kept_tangent_and_reads_a_rational_tangent_from_its_points() {
    let c = cubic(&[
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [2.0, 1.5, 1.0],
        [3.0, 1.5, 1.0],
        [4.0, 1.0, 1.0],
        [5.0, 0.0, 1.0],
    ]);
    let before = jet(&c, 0.0);
    let bend = before[1].cross(before[2]).z;
    assert!((bend + 121.5).abs() < 1e-9, "{bend}");
    let along = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap();
    let start = EndTarget {
        point: Some(Point3::new(0.0, 0.1, 0.0)),
        tangent: EndTangent::Along(along),
    };
    let d = deformed(&c, start, EndTarget::KEEP);
    let after = jet(&d, 0.0);
    assert!((after[0] - Vec3::new(0.0, 0.1, 0.0)).length() < 1e-12);
    assert!((unit(after[1]) - unit(before[1])).length() < 1e-12);
    // the end region only moved: the same derivatives, so the same bend
    assert!((after[1] - before[1]).length() < 1e-9, "{:?}", after[1]);
    assert!((after[2] - before[2]).length() < 1e-9, "{:?}", after[2]);
    assert!((jet(&d, 1.0)[0] - jet(&c, 1.0)[0]).length() < 1e-12);

    let r = cubic(&[
        [5.0, 5.0, 1.0],
        [6.0, 5.0, 3.0],
        [7.0, 6.0, 1.0],
        [8.0, 6.0, 1.0],
        [9.0, 5.0, 1.0],
        [10.0, 5.0, 1.0],
    ]);
    assert!((unit(jet(&r, 0.0)[1]) - Vec3::X).length() < 1e-12);
    let start = EndTarget {
        point: None,
        tangent: EndTangent::Along(Vec3::Y.normalized().unwrap()),
    };
    let d = deformed(&r, start, EndTarget::KEEP);
    let s = jet(&d, 0.0);
    assert!((unit(s[1]) - Vec3::Y).length() < 1e-12, "{:?}", s[1]);
    assert!((s[0] - Vec3::new(5.0, 5.0, 0.0)).length() < 1e-12);

    // a tangent asked square to the curve's plane: the end turns onto it at either end, and
    // the curve is not flattened onto a line (scx's tangent is a unit vector, so the pin's
    // 1e-12-long target has no counterpart; its direction is asked here)
    let t = cubic(&[
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [2.0, 1.0, 1.0],
        [3.0, 1.0, 1.0],
        [4.0, 0.0, 1.0],
        [5.0, 0.0, 1.0],
    ]);
    let up = EndTarget {
        point: None,
        tangent: EndTangent::Along(Vec3::Z.normalized().unwrap()),
    };
    for at_start in [true, false] {
        let (a, b) = if at_start {
            (up, EndTarget::KEEP)
        } else {
            (EndTarget::KEEP, up)
        };
        let d = deformed(&t, a, b);
        let tangent = unit(jet(&d, if at_start { 0.0 } else { 1.0 })[1]);
        assert!(
            tangent.cross(Vec3::Z).length() < 1e-12,
            "{at_start}: {tangent:?}"
        );
        // still bent in its plane: its middle stands off the line through its ends
        let mid = jet(&d, 0.5)[0];
        assert!(mid.y > 0.1, "{at_start}: {mid:?}");
    }
}
