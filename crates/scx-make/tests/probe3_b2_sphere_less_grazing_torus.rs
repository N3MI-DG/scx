// Written for solidcorex. Apache-2.0.
//! A sphere less a torus grazing it from inside, answered in bounded work (pin PR #30691).
//!
//! Pin test: `solidcore/tests/boolean_api.rs::a_sphere_less_a_torus_grazing_it_from_inside_answers_in_bounded_work`.
//! The sphere of radius 37999.99998 less the torus about z, radii 30000 and 8000, both at the
//! origin: the torus's outer equator at 38000 comes 2e-5 out through the sphere all round. The
//! pin's walk over the torus's seam dropped onto the sphere crept 4e-9 a span (hours; 4e5 polls
//! of the cancel token and still walking); since the PR it ends within about 1e5 polls and
//! gives up with the drop's own stop, so the difference is refused (`is_drop_work_limit`), never
//! built without the curve. At radius 37999.99995 (a gap of 5e-5) it builds: a closed manifold
//! solid whose volume is the sphere's `4/3 pi r^3` less the torus's `2 pi^2 30000 8000^2` to the
//! pin's `VOLUME_REL_TOL` of 1e-6 (the torus's sliver outside the sphere, about 14 mm^3, is
//! far under it). In scx the stop is the budget and the stop flag; a refusal is whatever
//! [`scx_boolean::BooleanError`] the walk ends with, and what the test holds is that the call
//! returns (the harness's timeout is the bound) and is not cancelled, and, where it builds,
//! the pin's volume and validity.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{sphere, torus};

use crate::probe3_b2_support::{frame, full_clean, mm, volume};

#[test]
fn probe3_a_sphere_less_a_torus_grazing_it_from_inside_answers_in_bounded_work() {
    let doc = Document::default();
    for (radius, builds) in [(37_999.999_98_f64, false), (37_999.999_95, true)] {
        let origin = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let a = sphere(&origin, mm(radius), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let b = torus(
            &origin,
            mm(30_000.0),
            mm(8_000.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let result = boolean(&a, &b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc));
        let body = match result {
            Ok(made) => made.body,
            Err(e) => {
                assert!(!builds, "radius {radius}: {e:?}");
                assert!(
                    !matches!(e, BooleanError::Cancelled | BooleanError::Defect(_)),
                    "radius {radius}: refused for another cause than a work limit: {e:?}"
                );
                continue;
            }
        };
        full_clean(&body, &format!("radius {radius}"));
        assert!(body.lumps().count() >= 1, "radius {radius}: a closed solid");
        let want = 4.0 / 3.0 * PI * radius.powi(3) - 2.0 * PI * PI * 30_000.0 * 8_000.0 * 8_000.0;
        let v = volume(&body);
        let rel = (v - want).abs() / want;
        assert!(
            rel <= 1e-6,
            "radius {radius}: volume {v} vs {want} (rel {rel:.2e})"
        );
    }
}
