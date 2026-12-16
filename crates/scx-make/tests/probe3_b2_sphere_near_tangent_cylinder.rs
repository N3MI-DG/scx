// Written for solidcorex. Apache-2.0.
//! A cylinder of radius `R/2` centred at `(R/2 + g, 0, 0)` cutting or intersecting a sphere of
//! radius `R` at the origin, across the near-tangent band either side of `g = 0` (Viviani's
//! curve at `g = 0`; pin PR #30436).
//!
//! Pin test: `solidcore-ops/tests/boolean.rs::near_tangent_cylinder_through_sphere_builds_across_tolerance_band`.
//! The pin builds, as valid manifold solids (zero check failures), the sphere less the cylinder
//! and the sphere's common part with it:
//! 1. `R = 10`, the cylinder's seam at angle 0 and at 0.6131 rad, `g` in {-1e-3, -1e-4, -2e-5,
//!    -1e-5, 0, 1e-6, 1e-5, 2e-5, 5e-5, 1e-4, 1e-3}: `V(sub) + V(int) = V(ball)` to 1e-2, and
//!    `V(sub) = R^3 (2 pi / 3 + 8 / 9) + 4/3 R^2 g`, `V(int) = R^3 (2 pi / 3 - 8 / 9) - 4/3 R^2 g`
//!    (1205.506213504 and 2983.283991282 at `g = 0`) to 1e-4 at `g = 0` and 5e-3 elsewhere
//!    (first order in `g`, Reynolds transport).
//! 2. A rigid turn of both by 37 degrees about z, `g` in {-1e-5, 1e-6, 1e-5, 2e-5}: both
//!    operations valid.
//! 3. `R = 10000`, seam 0.6131 rad, `g` in {-2e-5, -1e-5, 0, 1e-6, 1e-5, 2e-5}: both valid and
//!    `(V(sub) + V(int) - V(ball)) / V(ball)` within 1e-4.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{cylinder, sphere};

use crate::probe3_b2_support::{frame, full_clean, mm, run, volume};

/// The ball of radius `r` at the origin and the cylinder of radius `r / 2` about the line
/// through `(r / 2 + g, 0)` along z, from `-1.5 r` to `1.5 r`, its seam turned `seam` about its
/// axis; both turned by `turn` about z through the origin.
fn pair(r: f64, g: f64, seam: f64, turn: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let (st, ct) = (turn.sin(), turn.cos());
    let at = |x: f64, y: f64, z: f64| [x * ct - y * st, x * st + y * ct, z];
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0], at(1.0, 0.0, 0.0)),
        mm(r),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cyl = cylinder(
        &frame(
            at(0.5 * r + g, 0.0, -1.5 * r),
            [0.0, 0.0, 1.0],
            at(seam.cos(), seam.sin(), 0.0),
        ),
        mm(0.5 * r),
        mm(3.0 * r),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    (ball, cyl)
}

#[test]
#[ignore = "PF5037 #30436 SSI Unresolved"]
fn probe3_near_tangent_cylinder_through_a_sphere_builds_across_the_tolerance_band() {
    let r = 10.0_f64;
    let v_ball = 4.0 / 3.0 * PI * r * r * r;
    let v_sub_0 = r * r * r * (2.0 * PI / 3.0 + 8.0 / 9.0);
    let v_int_0 = r * r * r * (2.0 * PI / 3.0 - 8.0 / 9.0);
    let dv_dg = 4.0 / 3.0 * r * r;
    let offsets = [
        -1e-3, -1e-4, -2e-5, -1e-5, 0.0, 1e-6, 1e-5, 2e-5, 5e-5, 1e-4, 1e-3,
    ];
    for seam in [0.0_f64, 0.6131] {
        for &g in &offsets {
            let tag = format!("R=10 seam={seam} g={g:+.1e}");
            let (b, c) = pair(r, g, seam, 0.0);
            let sub = run(&b, &c, BooleanOp::Subtract, &format!("{tag} sub"));
            full_clean(&sub, &format!("{tag} sub"));
            let (b, c) = pair(r, g, seam, 0.0);
            let int = run(&b, &c, BooleanOp::Intersect, &format!("{tag} int"));
            full_clean(&int, &format!("{tag} int"));
            let (v_sub, v_int) = (volume(&sub), volume(&int));
            assert!(
                (v_sub + v_int - v_ball).abs() < 1e-2,
                "{tag}: V(sub)+V(int)={} != V(ball)={v_ball}",
                v_sub + v_int
            );
            let tol = if g == 0.0 { 1e-4 } else { 5e-3 };
            let (exp_sub, exp_int) = (v_sub_0 + dv_dg * g, v_int_0 - dv_dg * g);
            assert!(
                (v_sub - exp_sub).abs() < tol,
                "{tag}: sub vol {v_sub} != {exp_sub} (tol {tol})"
            );
            assert!(
                (v_int - exp_int).abs() < tol,
                "{tag}: int vol {v_int} != {exp_int} (tol {tol})"
            );
        }
    }
}

#[test]
#[ignore = "PF5037 #30436 SSI Unresolved"]
fn probe3_near_tangent_cylinder_through_a_sphere_turned_rigidly_builds() {
    let turn = 37.0 * PI / 180.0;
    for g in [-1e-5, 1e-6, 1e-5, 2e-5] {
        for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
            let tag = format!("R=10 turned 37 g={g:+.1e} {op:?}");
            let (b, c) = pair(10.0, g, 0.0, turn);
            let res = run(&b, &c, op, &tag);
            full_clean(&res, &tag);
        }
    }
}

#[test]
#[ignore = "PF5038 #30436 SectionBesidePole"]
fn probe3_near_tangent_cylinder_through_a_large_sphere_builds() {
    let r = 10_000.0_f64;
    let v_ball = 4.0 / 3.0 * PI * r * r * r;
    for g in [-2e-5, -1e-5, 0.0, 1e-6, 1e-5, 2e-5] {
        let tag = format!("R=10000 g={g:+.1e}");
        let (b, c) = pair(r, g, 0.6131, 0.0);
        let sub = run(&b, &c, BooleanOp::Subtract, &format!("{tag} sub"));
        full_clean(&sub, &format!("{tag} sub"));
        let (b, c) = pair(r, g, 0.6131, 0.0);
        let int = run(&b, &c, BooleanOp::Intersect, &format!("{tag} int"));
        full_clean(&int, &format!("{tag} int"));
        let sum = volume(&sub) + volume(&int);
        assert!(
            ((sum - v_ball) / v_ball).abs() < 1e-4,
            "{tag}: V(sub)+V(int)={sum} vs V(ball)={v_ball}"
        );
    }
}
