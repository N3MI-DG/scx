// Written for solidcorex. Apache-2.0.
//! A round of a disc's bottom rim where a boss stands on the bottom face near the rim (the
//! pin's `round_into_wall` tests in solidcore-ops tests/blend.rs, tangency-labs/solidcore#3466,
//! T-6921, row `PF5313`). Where the face between the rim and the boss's foot is narrower than
//! the round, the round's contact line on it would lie inside the boss's foot: refused as
//! running into the material, and where the foot touches the rim, as a face that narrows to a
//! point. The round is built on the disc as if the boss were not there and cut off by the
//! boss's wall carried on up into the disc: the boss stays whole.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{chamfer, cylinder, edge_at, rel, round, sound, union, vol};

/// The disc's radius (5 thick, z 0 to 5) and the boss's (3 tall, under the disc).
const DISC: f64 = 10.0;
const BOSS: f64 = 5.0;

/// A disc of radius [`DISC`] from z = 0 to 5 with a boss of radius [`BOSS`] from z = -3 to 0
/// under it, the boss's axis `off` along x from the disc's. At `off` = 5 the boss's foot
/// touches the rim at (10, 0, 0).
fn boss_under_disc(off: f64) -> Brep {
    let disc = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], DISC, 5.0);
    let boss = cylinder([off, 0.0, -3.0], [0.0, 0.0, 1.0], BOSS, 3.0);
    union(&disc, &boss)
}

/// The volume a blend of the disc's bottom rim takes off, less what lies within the boss's
/// cylinder carried on up. About the disc's axis the blend's section is `height` tall above
/// the bottom at the distance `rho` from it; its points lie outside the boss's cylinder over
/// the angles `phi` (from the side facing the boss) with
/// `rho^2 - 2 off rho cos(phi) + off^2 > BOSS^2`, exactly. `section(t)` gives, for `t` in
/// [0, 1], `(rho, d rho / d t, height)`; the integral in `t` is the midpoint rule on 400000
/// points (the angle has a square-root kink where the cut begins).
fn taken(off: f64, section: impl Fn(f64) -> (f64, f64, f64)) -> f64 {
    let angle = |rho: f64| {
        let c = (rho * rho + off * off - BOSS * BOSS) / (2.0 * off * rho);
        if c >= 1.0 {
            TAU
        } else if c <= -1.0 {
            0.0
        } else {
            TAU - 2.0 * fmath::acos(c)
        }
    };
    let n = 400_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        let (rho, drho, height) = section((f64::from(i) + 0.5) / f64::from(n));
        sum += rho * angle(rho) * height * drho.abs();
    }
    sum / f64::from(n)
}

/// A round's section at the rim: the square of side `r` in the corner less the ball's
/// quarter disc, through the ball's angle `theta = t pi / 2`: at
/// `rho = DISC - r (1 - sin theta)` it is `r (1 - cos theta)` tall.
fn round_section(r: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    move |t: f64| {
        let theta = t * FRAC_PI_2;
        (
            DISC - r * (1.0 - fmath::sin(theta)),
            r * fmath::cos(theta) * FRAC_PI_2,
            r * (1.0 - fmath::cos(theta)),
        )
    }
}

/// An equal chamfer's section at the rim: the right triangle of legs `d` in the corner.
fn chamfer_section(d: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    move |t: f64| (DISC - d * t, d, d * (1.0 - t))
}

/// The blend of the disc's bottom rim on [`boss_under_disc`] at `off` (a round, else an equal
/// chamfer, of `size`): built, one sound solid, and what it takes off within 1e-7 relative of
/// `expect`.
fn rim_blend_takes(off: f64, rounded: bool, size: f64, expect: f64) {
    let at = format!("off {off} round {rounded} {size}");
    let b = boss_under_disc(off);
    let before = vol(&b);
    let rim = edge_at(&b, [-DISC, 0.0, 0.0]);
    let made = if rounded {
        round(&b, &[rim], size)
    } else {
        chamfer(&b, &[rim], size)
    }
    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
    sound(&at, &made);
    let got = before - vol(&made);
    assert!(
        rel(got, expect) < 1e-7,
        "{at}: took {got}, the round cut by the boss's wall {expect}"
    );
}

#[test]
fn a_rim_round_into_a_boss_touching_the_rim_dies_out_at_the_touch() {
    for r in [1.0, 0.2] {
        rim_blend_takes(BOSS, true, r, taken(BOSS, round_section(r)));
    }
}

#[test]
fn a_rim_round_into_a_boss_short_of_the_rim_stops_on_its_wall() {
    rim_blend_takes(4.9, true, 1.0, taken(4.9, round_section(1.0)));
}

#[test]
fn a_rim_chamfer_into_a_boss_touching_the_rim_dies_out_at_the_touch() {
    rim_blend_takes(BOSS, false, 1.0, taken(BOSS, chamfer_section(1.0)));
}

/// Where the bottom face is wider than the round everywhere, the round is the whole ring's,
/// as before (the oracle there is Pappus's: the section `(1 - pi/4) r^2` about its centroid
/// `r (5/6 - pi/4) / (1 - pi/4)` in from the rim).
#[test]
fn a_rim_round_clear_of_the_boss_is_the_whole_ring() {
    let r = 1.0;
    let area = (1.0 - FRAC_PI_4) * r * r;
    let centroid = DISC - r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let ring = TAU * centroid * area;
    assert!(rel(taken(4.0, round_section(r)), ring) < 1e-9);
    rim_blend_takes(4.0, true, r, ring);
}
