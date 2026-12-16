// Written for solidcorex. Apache-2.0.
//! The pin's #31226 (#31120): a round on an edge of a box that meets a sphere cut at a corner,
//! the round and the sphere of the same radius 2.5, builds: valid, the volume falling with the
//! radius, and at R2.5 the closed form below.
//!
//! Pin test: solidcore-ops `tests/blend.rs`, `issue_31120_equal_radius_fillet_on_corner_sphere_cut`
//! with its helper `box_minus_corner_sphere_equal_round_volume`. The box `[0, 50] x [0, 50] x
//! [0, 22.5]` (the south-pole case from z = -22.5) less a sphere of radius 2.5 at the corner
//! `(50, 0, 0)`; one edge picked by a point on it. The pin runs it with every upstream fix on
//! and with none; scx has no fix switches, so each case runs once.

#![allow(
    clippy::items_after_statements,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::TurnChoice;
use scx_num::cert::Proofs;
use scx_num::fmath;

use crate::probe3_a2_support::{
    block_at, edge_through, full_valid, round_with, sphere_at, subtract, vol,
};

/// Exact volume of `box(lx, ly, lz) - sphere(corner, r)` rounded along an edge of length
/// `edge_len` meeting `corner` with the same radius `r` (the pin's helper: the octant sphere
/// outside the fillet spandrel integrated in polar coordinates by Simpson's rule on 64 steps).
fn box_minus_corner_sphere_equal_round_volume(
    lx: f64,
    ly: f64,
    lz: f64,
    edge_len: f64,
    r: f64,
) -> f64 {
    let steps = 64usize;
    let h = FRAC_PI_2 / (steps as f64);
    let integrand = |theta: f64| {
        let s = fmath::cos(theta) + fmath::sin(theta);
        let rho_over_r = s - (s * s - 1.0).max(0.0).sqrt();
        let u = (1.0 - rho_over_r * rho_over_r).max(0.0);
        u * u.sqrt()
    };
    let mut sum = integrand(0.0) + integrand(FRAC_PI_2);
    for i in 1..steps {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * integrand((i as f64) * h);
    }
    let sphere_outside_fillet = (r * r * r / 3.0) * (h / 3.0) * sum;
    let full_fillet = edge_len * (1.0 - FRAC_PI_4) * r * r;
    lx * ly * lz - full_fillet - sphere_outside_fillet
}

#[test]
#[ignore = "PF5032 #31226 refused Loop"]
fn probe3_equal_radius_round_on_a_corner_sphere_cut() {
    let r_sphere = 2.5_f64;
    type Case<'a> = (
        &'a str,
        [f64; 3],
        [f64; 3],
        [f64; 3],
        [f64; 3],
        f64,
        &'a [f64],
    );
    let cases: [Case<'_>; 4] = [
        // North pole meeting along the X edge and the Y edge (the #31120 repro).
        (
            "north-pole X-edge",
            [0.0, 0.0, 0.0],
            [50.0, 50.0, 22.5],
            [50.0, 0.0, 0.0],
            [25.0, 0.0, 0.0],
            50.0,
            &[2.4, 2.5, 2.6],
        ),
        (
            "north-pole Y-edge",
            [0.0, 0.0, 0.0],
            [50.0, 50.0, 22.5],
            [50.0, 0.0, 0.0],
            [50.0, 26.25, 0.0],
            50.0,
            &[2.4, 2.5, 2.6],
        ),
        // The equator, along the Z edge.
        (
            "equator Z-edge",
            [0.0, 0.0, 0.0],
            [50.0, 50.0, 22.5],
            [50.0, 0.0, 0.0],
            [50.0, 0.0, 12.5],
            22.5,
            &[2.5],
        ),
        // The south pole, along the X edge.
        (
            "south-pole X-edge",
            [0.0, 0.0, -22.5],
            [50.0, 50.0, 22.5],
            [50.0, 0.0, 0.0],
            [25.0, 0.0, 0.0],
            50.0,
            &[2.5],
        ),
    ];
    for (label, origin, extents, centre, pick, edge_len, radii) in cases {
        let mut previous: Option<f64> = None;
        for &r in radii {
            let body = subtract(&block_at(origin, extents), &sphere_at(centre, r_sphere));
            let edge = edge_through(&body, pick);
            let made = round_with(&body, &[edge], r, Proofs::Prove, TurnChoice::default())
                .unwrap_or_else(|e| panic!("{label} r={r}: round refused: {e:?}"));
            full_valid(&format!("{label} r={r}"), &made);
            let v = vol(&made);
            if let Some(prev) = previous {
                assert!(
                    v < prev,
                    "{label} r={r}: volume should decrease with radius ({v} vs {prev})"
                );
            }
            previous = Some(v);
            if (r - r_sphere).abs() < 1e-12 {
                let expected = box_minus_corner_sphere_equal_round_volume(
                    extents[0], extents[1], extents[2], edge_len, r,
                );
                assert!(
                    (v - expected).abs() < 1e-2,
                    "{label} r={r}: volume {v:.6} != expected {expected:.6}"
                );
            }
        }
    }
}
