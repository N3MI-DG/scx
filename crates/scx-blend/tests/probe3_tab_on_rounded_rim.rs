// Written for solidcorex. Apache-2.0.
//! The pin's #31411: a round at the root of a tab joined to a rounded disc, after the two inside
//! corners of the tab were rounded, ends past those rounds' curved seams.
//!
//! Pin test: solidcore-ops `tests/tangent_rollover.rs`,
//! `tab_on_rounded_rim_blends_to_both_tangent_side_rounds`. A disc of radius 30 and height 13
//! (z from -6.5) has both rim circles rounded R5; the box `[-6, 6] x [27, 39] x [-2.6, 2.6]` is
//! joined to it and the tab's two root edges (each with the tangent chain it continues into on
//! the rim's torus, joined within 2 degrees) are rounded R5. Then the tab's top root edge
//! `(0, root, 2.6)` is rounded R2, and on a copy its bottom one `(0, root, -2.6)` R0.2, with
//! `root = 25 + sqrt(25 - 1.1^2)`. The pin: each is valid, the volume grows past the
//! pre-round volume, and the R round has its two ends at `x = +-11 rho / (2 rho - 25)`,
//! `y = sqrt(rho^2 - x^2)`, `z = +-(1.5 + dz)` with `dz = 5 (1.1 + r) / (5 + r)` and
//! `rho = 25 + sqrt(25 - dz^2)`, as vertices within the body's tolerance.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::TurnChoice;
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;

use crate::probe3_a2_support::{
    block_at, cylinder_at, edge_through, full_valid, round_with, union, vol,
};

/// The picks and the edges the tangent chain joins to them, rounded `radius` as one request
/// (the pin's `round`; for one pick the chain is the pick alone).
fn round_chain(body: &Brep, points: &[[f64; 3]], radius: f64) -> Brep {
    let picks: Vec<_> = points.iter().map(|&p| edge_through(body, p)).collect();
    let chain = tangent_edge_chain(
        body,
        &picks,
        &[],
        ChainAngles::one(PI / 90.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    if points.len() == 1 {
        assert_eq!(chain.edges.len(), 1);
    }
    round_with(
        body,
        &chain.edges,
        radius,
        Proofs::Prove,
        TurnChoice::default(),
    )
    .unwrap()
}

#[test]
#[ignore = "PF5031 #31411 OverflowsSideEdge"]
fn probe3_tab_on_rounded_rim_blends_to_both_tangent_side_rounds() {
    let disc = cylinder_at([0.0, 0.0, -6.5], 30.0, 13.0);
    let disc = round_chain(&disc, &[[-30.0, 0.0, 6.5], [-30.0, 0.0, -6.5]], 5.0);
    let tab = block_at([-6.0, 27.0, -2.6], [12.0, 12.0, 5.2]);
    let b = union(&disc, &tab);
    let y = (::scx_num::fmath::powi(30.0, 2) - ::scx_num::fmath::powi(6.0, 2)).sqrt();
    let b = round_chain(&b, &[[6.0, y, 0.0], [-6.0, y, 0.0]], 5.0);
    let before = vol(&b);
    let root = 25.0 + (25.0_f64 - 1.1 * 1.1).sqrt();
    let back = b.clone();
    for (body, sign, r) in [(b, 1.0, 2.0), (back, -1.0, 0.2)] {
        let made = round_chain(&body, &[[0.0, root, sign * 2.6]], r);
        full_valid(&format!("R{r}"), &made);
        assert!(vol(&made) > before, "R{r}");
        let dz = 5.0 * (1.1 + r) / (5.0 + r);
        let rho = 25.0 + (25.0 - dz * dz).sqrt();
        let x = 11.0 * rho / (2.0 * rho - 25.0);
        let y = (rho * rho - x * x).sqrt();
        for end in [-x, x] {
            assert!(
                made.vertices().any(|v| {
                    let q = v.point();
                    ::scx_num::fmath::hypot(
                        ::scx_num::fmath::hypot(q.x - end, q.y - y),
                        q.z - sign * (1.5 + dz),
                    ) <= 1e-6
                }),
                "missing end of R{r} at x={end}"
            );
        }
    }
}
