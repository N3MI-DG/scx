// Written for solidcorex. Apache-2.0.
//! The pin's #33412 (tangency-labs/solidcraft#33231): the round at a boss's foot that just
//! reaches the far side of a smaller boss sunk into it, so that its foot circle touches the
//! smaller one's. The circles meet in that point alone; the pin's trace of the round across the
//! smaller boss's wall took the touch for a boundary the two surfaces share and ended there.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use std::f64::consts::PI;

use crate::sc::{block, chain, edge_at, round, sound, union, vol};

/// A plate with a boss of radius `large` about (0, 0) and one of radius `small` about `at`, both
/// 10 high, their seams 35 degrees from +X.
fn two_bosses(large: f64, small: f64, at: [f64; 2]) -> scx_brep::Brep {
    let (s, c) = 35.0_f64.to_radians().sin_cos();
    let boss = |[x, y]: [f64; 2], r: f64| {
        crate::sc::with_cx(|cx| {
            let f = crate::sc::frame([x, y, 20.0], [0.0, 0.0, 1.0], [c, s, 0.0]);
            scx_make::cylinder(&f, crate::sc::mm(r), crate::sc::mm(10.0), cx)
                .unwrap_or_else(|e| panic!("{e:?}"))
                .body
        })
    };
    let plate = block([-40.0, -40.0, 0.0], [80.0, 80.0, 20.0]);
    union(&union(&plate, &boss([0.0; 2], large)), &boss(at, small))
}

/// What a round of radius `r` adds at the foot of the larger boss, the smaller one `apart` from
/// it: at each height the ring between the boss and the round less its part inside the smaller
/// boss, by Simpson's rule in `t`, the height being `r t^2` (the section starts level with the
/// plate).
fn foot_round_volume(large: f64, small: f64, apart: f64, r: f64) -> f64 {
    let half = |a: f64, b: f64| {
        let turn = ((apart * apart + a * a - b * b) / (2.0 * apart * a))
            .clamp(-1.0, 1.0)
            .acos();
        a * a * (turn - 0.5 * (2.0 * turn).sin())
    };
    let free = |a: f64| PI * a * a - half(a, small) - half(small, a);
    let n = 4000;
    let sum: f64 = (0..=n)
        .map(|i| {
            let t = f64::from(i) / f64::from(n);
            let z = r * t * t;
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let out = large + r - (z * (2.0 * r - z)).sqrt();
            weight * (free(out) - free(large)) * 2.0 * r * t
        })
        .sum();
    sum / (3.0 * f64::from(n))
}

/// The foot of the boss of radius `large` rounded until it just reaches the far side of the one of
/// radius `small`, `apart` from it in each of five directions from the seams.
fn reaches_the_far_side(large: f64, small: f64, apart: f64) {
    let r = apart + small - large;
    let want = foot_round_volume(large, small, apart, r);
    let mut failed = Vec::new();
    for [x, y] in [
        [0.0, 1.0],
        [-1.0, 0.0],
        [0.0, -1.0],
        [-0.8, 0.6],
        [0.8, -0.6],
    ] {
        let b = two_bosses(large, small, [x * apart, y * apart]);
        let foot = edge_at(&b, [-x * large, -y * large, 20.0]);
        let what = format!("{large} and {small} at {x}, {y}");
        match round(&b, &chain(&b, &[foot]), r) {
            Ok(made) => {
                let added = vol(&made) - vol(&b);
                if (added - want).abs() < 1e-3 {
                    sound(&what, &made);
                } else {
                    failed.push(format!("{what}: added {added} for {want}"));
                }
            }
            Err(e) => failed.push(format!("{what}: {e:?} for {want}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

// The pin's one test of three sizes (`a_foot_round_that_just_reaches_the_far_side_of_the_boss_
// beside_it_builds`), a test each so that they run side by side.

#[test]
fn a_foot_round_that_just_reaches_the_far_side_of_a_boss_of_3_builds() {
    reaches_the_far_side(8.0, 3.0, 6.0);
}

#[test]
fn a_foot_round_that_just_reaches_the_far_side_of_a_boss_of_4_builds() {
    reaches_the_far_side(10.0, 4.0, 7.0);
}

#[test]
fn a_foot_round_that_just_reaches_the_far_side_of_a_boss_farther_in_builds() {
    reaches_the_far_side(9.0, 4.0, 6.5);
}
