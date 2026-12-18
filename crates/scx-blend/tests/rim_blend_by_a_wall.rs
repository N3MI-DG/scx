// Written for solidcorex. Apache-2.0.
//! A blend of a hole's rim on a plate's top face where a wall stands on that face 1 mm off the
//! rim (row `PF5377`, SolidCraft's `box_tangent_circle`): the blend's contact line on the top
//! face would lie under the wall's foot. The blend users draw is the hole's, kept at its size,
//! cut off by the wall carried on down into the plate (the rule of row `PF5313`, the pin's
//! `blend_into_walls`): the wall stays whole and nothing hangs over the blend. The same for a
//! wall that is one side of a step, the side of a pocket the hole is in, or the side of a boss.
//! That is the round's rule. A chamfer keeps the owner's ruling d7 (D69 A, row PF5564): built as
//! if the wall went on below the face, the whole ring taken, the wall's foot standing over it.
//!
//! The plate is (0, 0, -10)-(40, 30, 0); the hole of radius [`HOLE`] about (20, 14) is 5 deep;
//! the wall's foot is the line y = 20, [`GAP`] off the rim.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{block, chamfer, cut, cylinder, edge_at, rel, round, sound, union, vol};

const HOLE: f64 = 5.0;
const GAP: f64 = 1.0;
/// The hole's centre, x and y.
const CX: f64 = 20.0;
const CY: f64 = 14.0;

/// Where the wall stands on the plate.
#[derive(Debug, Clone, Copy)]
enum Wall {
    /// A step: the wall (0, 20, 0)-(40, 30, 10) spans the plate.
    Step,
    /// A pocket (2, 2, 0)-(38, 20, 10) in a block (0, 0, 0)-(40, 30, 10) on the plate.
    Pocket,
    /// A boss (10, 20, 0)-(30, 26, 10).
    Boss,
}

/// The plate with the wall and the hole, and the faces it has.
fn part(wall: Wall) -> (Brep, usize) {
    let plate = block([0.0, 0.0, -10.0], [40.0, 30.0, 10.0]);
    let (with_wall, faces) = match wall {
        Wall::Step => (
            union(&plate, &block([0.0, 20.0, 0.0], [40.0, 10.0, 10.0])),
            8,
        ),
        Wall::Pocket => {
            let rim = cut(
                &block([0.0, 0.0, 0.0], [40.0, 30.0, 10.0]),
                &block([2.0, 2.0, 0.0], [36.0, 18.0, 10.0]),
            );
            (union(&plate, &rim), 11)
        }
        Wall::Boss => (
            union(&plate, &block([10.0, 20.0, 0.0], [20.0, 6.0, 10.0])),
            11,
        ),
    };
    let hole = cylinder([CX, CY, -5.0], [0.0, 0.0, 1.0], HOLE, 5.0);
    (cut(&with_wall, &hole), faces + 2)
}

/// What a blend of the rim takes off outside the wall carried on down: about the hole's axis
/// the blend's section is `height(rho)` deep below the top face at the distance `rho` in
/// `[HOLE, HOLE + size]`; the wall's plane y = 20 lies `a = HOLE + GAP` from the axis, and a
/// point at `rho` is outside it over the angle `TAU - 2 acos(a / rho)` for `rho > a`. The
/// integral is the midpoint rule on 400000 points (the angle has a square-root kink at `a`).
fn taken(size: f64, height: impl Fn(f64) -> f64) -> f64 {
    let a = HOLE + GAP;
    let n = 400_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        let rho = HOLE + size * (f64::from(i) + 0.5) / f64::from(n);
        let angle = if rho > a {
            TAU - 2.0 * fmath::acos(a / rho)
        } else {
            TAU
        };
        sum += rho * angle * height(rho);
    }
    sum * size / f64::from(n)
}

/// The equal chamfer's taken volume in closed form: the ring's `2 pi int (R - rho) rho` less
/// twice `I = int_a^R (R - rho) rho acos(a / rho)`, by parts with `F = R rho^2 / 2 - rho^3 / 3`
/// and `s = sqrt(rho^2 - a^2)`: `I = F(R) acos(a / R) - a [R s / 2 - (rho s / 2 + a^2 / 2
/// ln(rho + s)) / 3]_a^R`.
fn chamfer_taken_closed(d: f64) -> f64 {
    let (r, a) = (HOLE, HOLE + GAP);
    let big = r + d;
    let f = |x: f64| big * x * x / 2.0 - x * x * x / 3.0;
    let g = |x: f64| {
        let s = (x * x - a * a).max(0.0).sqrt();
        big * s / 2.0 - (x * s / 2.0 + a * a / 2.0 * fmath::ln(x + s)) / 3.0
    };
    let ring = TAU * (f(big) - f(r));
    ring - 2.0 * (f(big) * fmath::acos(a / big) - a * (g(big) - g(a)))
}

/// The rim's blend on [`part`]: built, one sound solid with `faces + made` faces, and what it
/// takes off within 1e-7 relative of `expect`.
fn rim_blend_takes(wall: Wall, rounded: bool, size: f64, expect: f64, made: usize) {
    let at = format!("{wall:?} round {rounded} {size}");
    let (b, faces) = part(wall);
    assert_eq!(b.faces().count(), faces, "{at}: the part");
    let before = vol(&b);
    let rim = edge_at(&b, [CX - HOLE, CY, 0.0]);
    let made_faces = made;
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
        "{at}: took {got}, expected {expect}"
    );
    assert_eq!(made.faces().count(), faces + made_faces, "{at}: faces");
}

#[test]
fn the_closed_form_is_the_section_integral() {
    let d = 3.0;
    let closed = chamfer_taken_closed(d);
    assert!(rel(closed, 158.361_129_034) < 1e-10, "{closed}");
    assert!(rel(taken(d, |rho| HOLE + d - rho), closed) < 1e-8);
}

/// The chamfer of 3 runs 2 mm under the wall's foot. A chamfer is built as if the wall went on
/// below the face, what it takes cut from the plate (the owner's ruling d7, kept by D69 A; row
/// PF5564, as the pin's cliff overflow treats a chamfer, never judged into the material): the
/// whole ring by Pappus, `2 pi int_5^8 (8 - rho) rho drho = 54 pi` (169.646), the wall's foot
/// left standing over the chamfer, its face under the foot a new face (two made). Row PF5377
/// had cut it off by the wall (158.361); the pin refuses it (largest 1.004).
#[test]
fn a_rim_chamfer_under_a_wall_takes_the_whole_ring() {
    let d = 3.0;
    let ring = TAU * (HOLE + d) * d * d / 2.0 - TAU * d * d * d / 3.0;
    assert!(rel(ring, 54.0 * core::f64::consts::PI) < 1e-15, "{ring}");
    for wall in [Wall::Step, Wall::Pocket, Wall::Boss] {
        rim_blend_takes(wall, false, d, ring, 2);
    }
}

/// Row `PF5377`: the round of 3 at the same place, refused as too large; built stopped on the
/// wall carried down (rounds stop on a wall, PF5551; chamfers keep d7, above). Its section is the corner's square
/// less the ball's quarter disc about `(HOLE + r, -r)`.
#[test]
fn a_rim_round_under_a_wall_is_cut_off_by_the_wall() {
    let r = 3.0;
    let height = |rho: f64| {
        let u = HOLE + r - rho;
        r - (r * r - u * u).max(0.0).sqrt()
    };
    for wall in [Wall::Step, Wall::Pocket, Wall::Boss] {
        rim_blend_takes(wall, true, r, taken(r, height), 1);
    }
}
