// Written for solidcorex. Apache-2.0.
//! Rows `PF5564`, `PF5612`: a chamfer's volume does not depend on where a boss stands in its
//! band. The PF1559 block 40 x 30 x 20 with a 4 x 4 x 5 box boss at y 6..10 on its top, astride
//! the contact line y = 8 of the front top edge's equal chamfer of 8 (band y 0..8).
//!
//! One wall-foot setting for rounds and chamfers (row PF5612, Brett D69 12-18). By default
//! ([`scx_blend::WallFoot::Stop`]) the chamfer stops on the boss's walls carried on down
//! through the top: the column under the boss's foot in the band is kept,
//! `4 int_6^8 (8 - y) dy = 8` more than the prism's cut, 22808, 12 faces (the block's 6 with
//! the chamfer's, the boss's 5 carried down to the chamfer). Cut under the foot
//! ([`scx_blend::WallFoot::CutUnder`], the owner's ruling d7 of 2026-10-30, the pin's
//! chamfer): the block less the chamfer's prism, `40 * 8^2 / 2`, plus the boss's 80, 22800,
//! 13 faces (the underside of the boss's foot left over the chamfer). Either wherever the boss
//! stands. The pin builds 22800 (13 faces) at every x from 2 to 34; at 0 and 36, the boss's side
//! flush with the block's end, it refuses (status 1001, docs/12
//! `chamfer-boss-flush-with-end-refused`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use crate::sc::{
    block, chamfer, chamfer_cut_under, edge_at, extrude_xy, polygon, rel, sound, union, vol,
};

#[test]
fn a_boss_astride_a_chamfer_s_contact_line_takes_one_volume_wherever_it_stands() {
    let truth = 40.0 * 30.0 * 20.0 - 40.0 * 8.0 * 8.0 / 2.0 + 4.0 * 4.0 * 5.0;
    let stopped = truth + 4.0 * 2.0 * 2.0 / 2.0;
    let top = block([0.0; 3], [40.0, 30.0, 20.0]);
    for x in [
        0.0, 2.0, 6.0, 10.0, 14.0, 15.9, 16.0, 16.1, 18.0, 20.0, 22.0, 26.0, 30.0, 34.0, 36.0,
    ] {
        let boss = union(&top, &block([x, 6.0, 20.0], [4.0, 4.0, 5.0]));
        let e = edge_at(&boss, [2.0, 0.0, 20.0]);
        let flush = x == 0.0 || x == 36.0;
        let got = chamfer(&boss, &[e], 8.0).unwrap_or_else(|err| panic!("x {x}: {err:?}"));
        sound(&format!("boss at {x}"), &got);
        let v = vol(&got);
        assert!(
            rel(v, stopped) < 1e-12,
            "x {x}: volume {v} against {stopped}"
        );
        assert_eq!(got.faces().count(), if flush { 11 } else { 12 }, "x {x}");
        let got = chamfer_cut_under(&boss, &[e], 8.0)
            .unwrap_or_else(|err| panic!("x {x} cut under: {err:?}"));
        sound(&format!("boss at {x} cut under"), &got);
        let v = vol(&got);
        assert!(
            rel(v, truth) < 1e-12,
            "x {x} cut under: volume {v} against {truth}"
        );
        assert_eq!(got.faces().count(), if flush { 12 } else { 13 }, "x {x}");
    }
    // the boss's front foot on the contact line (y 8..12), its corner at the edge's middle at
    // x 16 and 20 (review 1218zz35): the same volume
    for x in [14.0, 16.0, 18.0, 20.0] {
        let boss = union(&top, &block([x, 8.0, 20.0], [4.0, 4.0, 5.0]));
        let e = edge_at(&boss, [2.0, 0.0, 20.0]);
        let got = chamfer(&boss, &[e], 8.0).unwrap_or_else(|err| panic!("x {x} y 8: {err:?}"));
        sound(&format!("boss at {x}, 8"), &got);
        let v = vol(&got);
        assert!(
            rel(v, truth) < 1e-12,
            "x {x} y 8: volume {v} against {truth}"
        );
    }
}

/// Review 1218zz35 (row `PF5564`): the rail's first foot at a vertex of the top's boundary, off
/// the axes. A four-sided boss (13 mm² in plan, 5 high) with its corner at (20, 8), the front
/// top edge's middle on the contact line y = 8 of the chamfer of 8, its two sides from that
/// corner running off at slants, so the rail starts through the corner into the boss. Both
/// sides' crossings lie at the start, onto two walls, and which one the rail leaves onto is
/// not decided there: the general trace takes the edge, so the answer does not depend on the
/// order the boss's outline is listed in (both turns, every start). Stopped on the boss's walls
/// carried down (row PF5612, the default): `24000 - 40 * 8^2 / 2 + 13 * 5` = 22785, plus the
/// column under the foot's part in the band, the triangle (20, 8) (23, 6) (13/3 + 20, 8) of
/// area 13/3 under the chamfer's depth `8 - y` (mean 2/3 over its corners): 26/9.
#[test]
fn a_rail_starting_through_a_slanted_corner_takes_one_volume_whatever_the_outline_order() {
    let truth = 40.0 * 30.0 * 20.0 - 40.0 * 8.0 * 8.0 / 2.0 + 13.0 * 5.0 + 26.0 / 9.0;
    let top = block([0.0; 3], [40.0, 30.0, 20.0]);
    let quad = [[20.0, 8.0], [23.0, 6.0], [25.0, 9.0], [22.0, 11.0]];
    for turn in [false, true] {
        for first in 0..4 {
            let mut pts: Vec<[f64; 2]> = (0..4).map(|i| quad[(first + i) % 4]).collect();
            if turn {
                pts.reverse();
            }
            let what = format!("turn {turn} first {first}");
            let boss = union(&top, &extrude_xy(polygon(&pts), vec![], 20.0, 25.0));
            let e = edge_at(&boss, [2.0, 0.0, 20.0]);
            let got = chamfer(&boss, &[e], 8.0).unwrap_or_else(|err| panic!("{what}: {err:?}"));
            sound(&what, &got);
            let v = vol(&got);
            assert!(rel(v, truth) < 1e-12, "{what}: volume {v} against {truth}");
        }
    }
}
