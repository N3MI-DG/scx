// Written for solidcorex. Apache-2.0.
//! A torus whose outer equator touches a cylinder's wall from inside (pin PR #30951, the
//! figure-eight of two closed loops meeting at one tangent point).
//!
//! Pin test: `solidcore-ops/tests/boolean.rs::cylinder_cut_by_internally_tangent_torus_satisfies_volume_identities`.
//! Cylinder A (r 5, h 20, axis z, base (0, 0, -10)), torus B (centre (5, 0, 0), major 7.5,
//! minor 2.5): the torus's outer equator touches A's wall at (-5, 0, 0). The pin's asserts,
//! with its fixes off and on: the cut, the intersection and the union are manifold solids,
//! Full-clean, their volumes the closed forms to 1e-3 (the intersection by a 20000-step
//! midpoint sum in polar coordinates about (5, 0)), `V(A-B) + V(A*B) = V(A)` and
//! `V(A+B) + V(A*B) = V(A) + V(B)`. The pin refused the cut before the fix (`ClosedEdge`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::BooleanOp;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{cylinder, torus};

use crate::probe3_b2_support::{frame, full_clean, mm, run, volume};

#[test]
#[ignore = "PF5041 #30951 VertexNotManifold"]
fn probe3_torus_internally_tangent_to_a_cylinder_satisfies_the_volume_identities() {
    let doc = Document::default();
    let v_a = PI * 25.0 * 20.0;
    let v_b = 2.0 * PI * PI * 7.5 * 6.25;
    let n = 20_000usize;
    let dtheta = PI / n as f64;
    let v_inter_exact: f64 = (0..n)
        .map(|i| {
            let theta = -FRAC_PI_2 + (i as f64 + 0.5) * dtheta;
            let rho = 7.5 + 2.5 * theta.sin();
            let c = 2.5 * theta.cos();
            4.0 * c * c * (rho / 10.0).acos() * rho * dtheta
        })
        .sum();
    let v_cut_exact = v_a - v_inter_exact;
    let v_union_exact = v_a + v_b - v_inter_exact;

    let a = cylinder(
        &frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(5.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = torus(
        &frame([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(7.5),
        mm(2.5),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;

    let cut = run(&a, &b, BooleanOp::Subtract, "cut");
    let inter = run(&a, &b, BooleanOp::Intersect, "intersect");
    let uni = run(&a, &b, BooleanOp::Union, "union");
    for (label, body) in [("cut", &cut), ("intersect", &inter), ("union", &uni)] {
        full_clean(body, label);
        assert_eq!(body.lumps().count(), 1, "{label}: one solid");
    }
    let (v_cut, v_inter, v_uni) = (volume(&cut), volume(&inter), volume(&uni));
    assert!(
        (v_cut - v_cut_exact).abs() < 1e-3,
        "V(A-B)={v_cut} vs {v_cut_exact}"
    );
    assert!(
        (v_inter - v_inter_exact).abs() < 1e-3,
        "V(A*B)={v_inter} vs {v_inter_exact}"
    );
    assert!(
        (v_uni - v_union_exact).abs() < 1e-3,
        "V(A+B)={v_uni} vs {v_union_exact}"
    );
    assert!(
        ((v_cut + v_inter) - v_a).abs() < 1e-3,
        "V(A-B)+V(A*B) != V(A)"
    );
    assert!(
        ((v_uni + v_inter) - (v_a + v_b)).abs() < 1e-3,
        "V(A+B)+V(A*B) != V(A)+V(B)"
    );
}
