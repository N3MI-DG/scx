// Written for solidcorex. Apache-2.0.
//! The step round of pin #30837's Delete Face tests (row `PF4890`): a block with a pocket and a
//! slot, the slot's floor edge rounded at 5 (its end a low step on the pocket's floor), the
//! pocket's floor edge at 8, the pocket's upright corner at 2, then a round of 0.37 along the
//! step's foot, up the R8 round and into the foot of the R2 upright: SolidCraft's `fillet`
//! (mitred), the picks walked as its `tangent_chain`. The step is lower than the round along
//! all of its foot but the first tenth of a millimetre from the join with the R8 round's
//! link: the pin traces the chain's smooth sequence as one spine from its end section, so the
//! foot's run starts at that join and leaves the step over its rim (`trace::on_beside`).
//! Each body against the pin's face count and volume (the pin's `volume_at(1e-8)`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use crate::sc::b4::base::{block, chain, close, cut, faces, full_clean, round_ask, vol};
use crate::sc::b4::{blend_turn, fillet_turn, pick};
use scx_blend::TurnChoice;
use scx_brep::Brep;
use scx_num::vector3d::Point3;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn fillet(b: &Brep, picks: &[Point3], r: f64) -> Brep {
    fillet_turn(b, picks, r, TurnChoice::Mitre).unwrap()
}

/// The pocket + slot block with its R5 and R8 rounds, and that with the R2 upright too.
fn stepped() -> (Brep, Brep) {
    let outer = block([-50.0, -30.0, -10.0], [0.0, 10.0, 30.0]);
    let pocket = block([-36.5, -16.5, 0.0], [-23.5, -2.0, 40.0]);
    let slot = block([-31.5, -18.5, 0.0], [-23.5, -16.4, 40.0]);
    let c = cut(&cut(&outer, &pocket), &slot);
    let r5 = fillet(&c, &[p(-31.5, -17.5, 0.0)], 5.0);
    let r8 = fillet(&r5, &[p(-36.5, -9.0, 0.0)], 8.0);
    let r2 = fillet(&r8, &[p(-36.5, -16.5, 15.0)], 2.0);
    (r8, r2)
}

/// The step round on `b`: the tangent chain from the step's foot, rounded at 0.37.
fn step_round(b: &Brep) -> Brep {
    let step = chain(b, &[p(-27.5, -16.5, 0.0)]);
    assert_eq!(
        step.len(),
        3,
        "the step's foot, up the R8 round, into the R2 foot"
    );
    blend_turn(b, &[round_ask(step, 0.37)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body
}

/// The input of the pin's
/// `deleting_a_round_that_ends_in_a_later_rounds_thinning_corner_patch_undoes_it_by_the_body_before_it`:
/// the pin builds it, 19 faces, 74096.0746321651.
#[test]
fn a_step_round_runs_up_a_bottom_round_into_an_upright_rounds_foot() {
    let (_, r2) = stepped();
    let input = step_round(&r2);
    full_clean(&input, "step round");
    assert_eq!(faces(&input), 19);
    close(vol(&input), 74_096.074_632_165_1, 1e-9, "against the pin");
}

/// The same test's expected body: the step round on the edges it ran along with no R2
/// upright (the pin's 18 faces, 74075.2807699739).
#[test]
fn the_step_round_without_the_upright_round() {
    let (r8, _) = stepped();
    let picks = [p(-27.5, -16.5, 0.0), p(-31.667, -16.5, 0.6538)];
    let edges: Vec<_> = picks.iter().map(|&q| pick(&r8, q, 1e-3).unwrap()).collect();
    let b = blend_turn(&r8, &[round_ask(edges, 0.37)], TurnChoice::Mitre)
        .unwrap()
        .done
        .body;
    full_clean(&b, "step round, no upright");
    assert_eq!(faces(&b), 18);
    close(vol(&b), 74_075.280_769_973_9, 1e-9, "against the pin");
}

/// The input of the pin's `deleting_a_round_a_later_window_breaks_undoes_and_redoes_the_window`:
/// a window cut through the pocket's wall after the R2 upright, then the step round (the
/// pin's 24 faces, 73819.8246321651).
#[test]
fn the_step_round_beside_a_window() {
    let (_, r2) = stepped();
    let windowed = cut(&r2, &block([-45.0, -14.5, 15.0], [-36.5, -8.0, 20.0]));
    let input = step_round(&windowed);
    full_clean(&input, "step round beside the window");
    assert_eq!(faces(&input), 24);
    close(vol(&input), 73_819.824_632_165_1, 1e-9, "against the pin");
}
