// Written for solidcorex. Apache-2.0.
//! Row `PF5612` (Brett D69, 12-18; t2's review 1218zz91): one wall-foot setting for rounds and
//! chamfers. By default ([`WallFoot::Stop`]) a convex blend whose band reaches the foot of a
//! wall standing on a face it rolls on stops on the wall carried on down through the face, the
//! material under the foot kept; cut under the foot ([`WallFoot::CutUnder`]) its exact section
//! is cut under the foot too, the wall standing whole over it (the owner's ruling d7 of
//! 2026-10-30, the pin's chamfers). Each case is a plain solid, asserted against its section
//! integral, one sound solid.
//!
//! - The pin's WR-631 stepped bar (the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20
//!   along z), the convex edge at (10, 5) between the 5 high side and the 3 wide step: an equal
//!   chamfer of `d` past the step's foot takes `20 d^2 / 2` cut under, and `20 (d - 3)^2 / 2`
//!   less stopped (the triangle past x = 7 under the riser; t2's `20 b max(a - 3, 0)^2 / (2a)`
//!   at a = b = d): 1580 / 1550 / 1490 at d 3.5 / 4 / 5 against 1577.5 / 1540 / 1450. The round
//!   of 4 there cut under takes its whole corner region, `20 r^2 (1 - pi / 4)`.
//! - A plate 60 x 40 x 10 with a pocket 30 x 20 x 5 (the rig's d7 case), its four rim edges
//!   chamfered 5.5, the legs 0.5 past the floor: cut under, `21000 - (50 d^2 + 4 d^3 / 3)`
//!   (19265.667); stopped (not built yet, see the test) `21000 - int_{0.5}^{5.5} (100 s + 4 s^2)
//!   ds` (19278.333).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use core::f64::consts::PI;

use crate::sc::{
    block, chamfer, chamfer_cut_under, cut, edge_at, extrude_xy, polygon, rel, round_cut_under,
    sound, vol,
};

/// WR-631's stepped bar, swept 20 along z.
fn stepped_bar() -> scx_brep::Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [7.0, 5.0],
            [7.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        0.0,
        20.0,
    )
}

#[test]
fn the_stepped_bar_s_chamfer_stops_on_the_riser_or_cuts_under_it() {
    let bar = stepped_bar();
    let whole = 1700.0;
    for (d, stopped, under) in [
        (3.5, 1580.0, 1577.5),
        (4.0, 1550.0, 1540.0),
        (5.0, 1490.0, 1450.0),
    ] {
        let o: f64 = d - 3.0;
        assert!(rel(whole - 10.0 * d * d + 10.0 * o * o, stopped) < 1e-15);
        assert!(rel(whole - 10.0 * d * d, under) < 1e-15);
        let e = edge_at(&bar, [10.0, 5.0, 10.0]);
        let got = chamfer(&bar, &[e], d).unwrap_or_else(|err| panic!("d {d}: {err:?}"));
        sound(&format!("bar chamfer {d}"), &got);
        let v = vol(&got);
        assert!(
            rel(v, stopped) < 1e-9,
            "d {d}: volume {v} against {stopped}"
        );
        let got = chamfer_cut_under(&bar, &[e], d)
            .unwrap_or_else(|err| panic!("d {d} cut under: {err:?}"));
        sound(&format!("bar chamfer {d} cut under"), &got);
        let v = vol(&got);
        assert!(
            rel(v, under) < 1e-9,
            "d {d} cut under: volume {v} against {under}"
        );
    }
}

#[test]
fn the_stepped_bar_s_round_cut_under_takes_its_whole_corner() {
    let bar = stepped_bar();
    let r = 4.0;
    let want = 1700.0 - 20.0 * r * r * (1.0 - PI / 4.0);
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let got = round_cut_under(&bar, &[e], r).unwrap_or_else(|err| panic!("{err:?}"));
    sound("bar round cut under", &got);
    let v = vol(&got);
    assert!(rel(v, want) < 1e-9, "volume {v} against {want}");
}

/// The pocket's rim chamfered all round: cut under (the rig's d7 truth). Stopped on the floor
/// carried on (19278.333, t2's 1218zz91 figure) is not built yet: the round into the walls
/// takes no run ending on a picked edge, and its four sides' boxes would take each other's
/// edges, so the chamfer is not judged into the floor there and is cut under in both settings
/// (row PF5612's split, handed back for its own construction).
#[test]
fn a_pocket_s_rim_chamfer_past_its_floor_cuts_under_it() {
    let plate = cut(
        &block([0.0; 3], [60.0, 40.0, 10.0]),
        &block([15.0, 10.0, 5.0], [30.0, 20.0, 5.0]),
    );
    let d: f64 = 5.5;
    let under = 21000.0 - (50.0 * d * d + 4.0 * d * d * d / 3.0);
    // int_{0.5}^{5.5} (100 s + 4 s^2) ds: the stopped figure owed
    let stopped = 21000.0 - (50.0 * (d * d - 0.25) + 4.0 * (d * d * d - 0.125) / 3.0);
    assert!(rel(under, 19_265.666_666_666_668) < 1e-12, "{under}");
    assert!(rel(stopped, 19_278.333_333_333_332) < 1e-12, "{stopped}");
    let rims = [
        [30.0, 10.0, 10.0],
        [30.0, 30.0, 10.0],
        [15.0, 20.0, 10.0],
        [45.0, 20.0, 10.0],
    ]
    .map(|p| edge_at(&plate, p));
    for (what, got) in [
        ("stop", chamfer(&plate, &rims, d)),
        ("cut under", chamfer_cut_under(&plate, &rims, d)),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("pocket rim {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, under) < 1e-9, "{what}: volume {v} against {under}");
    }
}
