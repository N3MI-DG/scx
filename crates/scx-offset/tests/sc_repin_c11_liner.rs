// Written for solidcorex. Apache-2.0.
//! SolidCraft's `shell_separates_a_free_standing_pocket_liner` (engine tests, between pins
//! 0c0da31e54 and 5f720d856c), its kernel half: a 100 x 100 x 50 block with a pocket of radius
//! 20 cut 30 deep up from its bottom, shelled inside by 2 with the bottom face open. The outer
//! wall and the pocket's liner (its wall and roof thickened into the block) no longer touch, so
//! the shell is two solids: `100 100 50 - 96 96 48` and `pi ((22^2 - 20^2) 30 + 22^2 2)`.
//! SolidCraft then makes each solid a body of its own; that split is the application's.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use crate::sc_b11::{block, cut, cylinder, rel, shelled, sound, vol};

#[test]
fn a_shell_opening_a_pocketed_block_s_bottom_leaves_the_pocket_s_liner_free() {
    let part = cut(
        &block([-50.0, -50.0, 0.0], [100.0, 100.0, 50.0]),
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 20.0, 31.0),
    );
    let done = shelled(&part, &[[40.0, 0.0, 0.0]], 2.0).unwrap();
    sound("liner", &done);
    assert_eq!(done.regions().filter(|r| r.is_solid()).count(), 2);
    let outer = 100.0 * 100.0 * 50.0 - 96.0 * 96.0 * 48.0;
    let liner = PI * ((22.0 * 22.0 - 20.0 * 20.0) * 30.0 + 22.0 * 22.0 * 2.0);
    let v = vol(&done);
    assert!(
        rel(v, outer + liner) < 1e-9,
        "{v} against {}",
        outer + liner
    );
}
