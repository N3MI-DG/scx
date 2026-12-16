// Written for solidcorex. Apache-2.0.
//! Pin PR #30442, pin test `solidcore-kernel/src/nurbs/knots.rs::
//! the_basis_at_an_unclamped_domains_ends_is_the_splines_own`: a uniform cubic on the unclamped
//! knots 0, 1, ..., 7 (four functions, domain [3, 4]) has, at the domain's start (either
//! side), the non-zero functions 1/6, 4/6, 1/6 (N0, N1, N2) and, at its end from below, the
//! same moved one on (N1, N2, N3), each to 1e-15, in span 3; not a lone 1 as on clamped knots.
//! Clamped knots (0 0 0 0 1 1 1 1) keep their lone 1 at either end, in span 3: [1, 0, 0, 0] at
//! 0 and [0, 0, 0, 1] at 1. (The pin's per-function `basis_i_eval` twins have no scx
//! counterpart: scx reads the whole row.)

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used
)]

use scx_nurbs::{Approach, KnotVector};

#[test]
fn probe3_the_basis_at_an_unclamped_domains_ends_is_the_splines_own() {
    let unclamped: Vec<f64> = (0..8).map(f64::from).collect();
    let k = KnotVector::new(3, unclamped).unwrap();
    let s = [1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0];
    for (u, side, want) in [
        (3.0, Approach::Above, [s[0], s[1], s[2], 0.0]),
        (3.0, Approach::Below, [s[0], s[1], s[2], 0.0]),
        (4.0, Approach::Below, [0.0, s[0], s[1], s[2]]),
    ] {
        let basis = k.basis(u, side).unwrap();
        assert_eq!(basis.span(), 3, "u {u}");
        let got = basis.values();
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-15, "u {u}: {got:?}, want {want:?}");
        }
    }
    let clamped = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let start = clamped.basis(0.0, Approach::Below).unwrap();
    assert_eq!(start.span(), 3);
    assert_eq!(start.values(), &[1.0, 0.0, 0.0, 0.0]);
    let end = clamped.basis(1.0, Approach::Below).unwrap();
    assert_eq!(end.span(), 3);
    assert_eq!(end.values(), &[0.0, 0.0, 0.0, 1.0]);
}
