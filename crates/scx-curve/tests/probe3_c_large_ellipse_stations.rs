// Written for solidcorex. Apache-2.0.
//! Pin PR #30676 (solidcore#3684), pin test `solidcore-kernel/src/geom/datum/curve/tests.rs::
//! large_sketch_ellipse_has_certified_path_stations`: Plane Along Path on a sketch ellipse
//! (four rational quadratic quarter arcs, weight 1/sqrt 2 at the middle point) of 10000 x 5000,
//! 4000 x 4000 and 4000 x 2000 mm. The pin certifies each station: the half-length point is the
//! opposite vertex (-a, 0, 0) with tangent -Y; the circle's 0.125 point is (a w, a w, 0) with
//! tangent (-w, w, 0), `w = 1/sqrt 2`; the 4000 x 2000 ellipse's 0.9 point is
//! (2822.734355209418, -1417.0542297245076, 0) with tangent (0.8951445319035723,
//! 0.4457760278470955, 0) to the reference error 1e-9 (composite Simpson, 8192 panels).
//! Each point lies within the certified bound (plus the reference error) of the station, the
//! bound is within the linear tolerance, and the tangent within `a / b^2 * distance` plus the
//! unit vector's rounding `gamma_32`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal,
    clippy::float_cmp,
    clippy::excessive_precision
)]

use std::sync::Arc;

use scx_algo::geom::datum::Tolerances;
use scx_curve::Curve;
use scx_curve::datum::point_at_fraction_of_chain;
use scx_num::extent1d::Extent1d;
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{Length, Resolution};
use scx_nurbs::{KnotVector, NurbsCurve};

fn quarter(from: [f64; 2], to: [f64; 2], w: f64) -> Curve {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    // the pin's homogeneous middle point ((x0 + x1) w, (y0 + y1) w, 0, w) is the point
    // (x0 + x1, y0 + y1) of weight w
    let n = NurbsCurve::new(
        k,
        vec![
            [from[0], from[1], 0.0],
            [from[0] + to[0], from[1] + to[1], 0.0],
            [to[0], to[1], 0.0],
        ],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// Pin #30676: the three ellipses' stations.
#[test]
#[ignore = "PF5022 #30676 length floor"]
fn probe3_large_sketch_ellipse_has_certified_path_stations() {
    let tol = Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE));
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let u = f64::EPSILON / 2.0;
    let gamma32 = 32.0 * u / (1.0 - 32.0 * u);
    for (a, b) in [(10_000.0, 5_000.0), (4_000.0, 4_000.0), (4_000.0, 2_000.0)] {
        let axes = [[a, 0.0], [0.0, b], [-a, 0.0], [0.0, -b], [a, 0.0]];
        let arcs: Vec<Curve> = axes.windows(2).map(|e| quarter(e[0], e[1], w)).collect();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let path: Vec<(&Curve, Extent1d)> = arcs.iter().map(|arc| (arc, unit)).collect();
        // at half length the ellipse reaches its opposite vertex, travelling down
        let mut stations = vec![(0.5, Point3::new(-a, 0.0, 0.0), -Vec3::Y, 0.0)];
        if a == b {
            stations.push((
                0.125,
                Point3::new(a * w, a * w, 0.0),
                Vec3::new(-w, w, 0.0),
                0.0,
            ));
        } else if a == 4_000.0 {
            stations.push((
                0.9,
                Point3::new(2822.734355209418, -1417.0542297245076, 0.0),
                Vec3::new(0.8951445319035723, 0.4457760278470955, 0.0),
                1e-9,
            ));
        }
        for (fraction, point, tangent, reference_error) in stations {
            let along = point_at_fraction_of_chain(&path, fraction, &tol)
                .unwrap_or_else(|e| panic!("ellipse {a} x {b}, fraction {fraction}: {e:?}"));
            let distance = along.bound + reference_error;
            assert!((along.point - point).length() <= distance, "{along:?}");
            assert!(along.bound <= tol.linear.mm(), "{along:?}");
            let tangent_bound = a / (b * b) * distance + gamma32;
            assert!(
                (*along.tangent - tangent).length() <= tangent_bound,
                "{along:?}"
            );
        }
    }
}
