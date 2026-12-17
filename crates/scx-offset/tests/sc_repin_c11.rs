// Written for solidcorex. Apache-2.0.
//! Cases that moved between pins 0c0da31e54 and 5f720d856c.
//!
//! SolidCraft's `shell_separates_a_free_standing_pocket_liner` (engine tests, between pins
//! 0c0da31e54 and 5f720d856c), its kernel half: a 100 x 100 x 50 block with a pocket of radius
//! 20 cut 30 deep up from its bottom, shelled inside by 2 with the bottom face open. The outer
//! wall and the pocket's liner (its wall and roof thickened into the block) no longer touch, so
//! the shell is two solids: `100 100 50 - 96 96 48` and `pi ((22^2 - 20^2) 30 + 22^2 2)`.
//! SolidCraft then makes each solid a body of its own; that split is the application's.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use crate::sc_b11::{block, cut, cylinder, fillet, rel, shelled, sound, vol};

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

/// The kernel case `1008-fillet-tray-floor-and-three-of-four-corners`, whose stated volume the
/// pin corrected at #33651: an open tray 100 x 100 x 50 with a 90 x 90 cavity from `z` = 5,
/// R10 rounds on the four floor edges and three of the four vertical corners. The plan outline
/// pulled in by `t` shrinks by `(3 pi / 2 + 2) t` (three rounded corners' arcs by `pi t / 2`
/// each, the sharp corner's two sides by `t` each), not `2 pi t`, so the rounds add
/// `347.1239 * 21.4602 - (3 pi / 2 + 2) 47.9352` and the tray is 145524.7077157 (the pin's
/// own answer; the old statement 145545.2817 was docs/12 `tray-fillet-volume-low`).
#[test]
fn a_tray_rounded_on_its_floor_and_three_corners_holds_the_corrected_volume() {
    let tray = cut(
        &block([0.0, -100.0, 0.0], [100.0, 100.0, 50.0]),
        &block([5.0, -95.0, 5.0], [90.0, 90.0, 50.0]),
    );
    let done = fillet(
        &tray,
        &[
            [5.0, -50.0, 5.0],
            [50.0, -95.0, 5.0],
            [95.0, -50.0, 5.0],
            [50.0, -5.0, 5.0],
            [95.0, -5.0, 27.5],
            [5.0, -5.0, 27.5],
            [5.0, -95.0, 27.5],
        ],
        10.0,
    );
    sound("tray", &done);
    let corner = 1.0 - PI / 4.0;
    let outline = 360.0 - 3.0 * (20.0 - 5.0 * PI);
    let g = corner * 100.0;
    let tg = 1000.0 * (5.0 / 6.0 - PI / 4.0);
    let added = outline * g - (1.5 * PI + 2.0) * tg;
    let want = 500_000.0 - (45.0 * (8100.0 - 3.0 * corner * 100.0) - added);
    assert!(rel(want, 145_524.707_715_7) < 1e-9, "{want}");
    let v = vol(&done);
    assert!(rel(v, want) < 1e-9, "{v} against {want}");
}
