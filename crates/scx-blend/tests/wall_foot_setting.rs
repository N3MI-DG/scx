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
//! - Slice 2 (row PF5612, t2's 1218zz91): every other convex section follows the setting the
//!   same way, through the same round into the walls, each ask keeping its own section and
//!   size. On the bar, a two-distance chamfer of `a` along the step's top and `b` down the side
//!   stopped returns `20 b max(a - 3, 0)^2 / (2a)` (5 at a 4, b 2; 0 swapped); an angle chamfer
//!   of the same setbacks the same; a chord-width round of the round's setbacks the round's
//!   figures.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use core::f64::consts::PI;

use scx_blend::{Chamfer, Size};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_surface::blend::Section;

use crate::sc::{
    blended, blended_cut_under, block, chamfer, chamfer_cut_under, cut, edge_at, extrude_xy, mm,
    polygon, rel, round, round_cut_under, sound, union, vol,
};

/// WR-631's stepped bar, swept 20 along z.
fn stepped_bar() -> Brep {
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

/// The bar's face through `e` whose outward normal is `n`.
fn face_of(b: &Brep, e: EdgeId, n: [f64; 3]) -> FaceId {
    let edge = b.edge(e).unwrap();
    edge.fins()
        .map(|f| f.face)
        .find(|&f| {
            scx_bodyq::outward_plane(b, f).is_ok_and(|p| {
                (p.outward.x - n[0]).abs() + (p.outward.y - n[1]).abs() + (p.outward.z - n[2]).abs()
                    < 1e-9
            })
        })
        .unwrap()
}

/// A two-distance chamfer of the bar: `a` along the step's top, `b` down the side. Stopped,
/// the riser keeps the triangle past x = 7, `20 b max(a - 3, 0)^2 / (2a)` (t2's figure); cut
/// under, the whole wedge goes. Swapped (a 2, b 4) the top's leg ends short of the riser and
/// both settings agree.
#[test]
fn the_stepped_bar_s_two_distance_chamfer_follows_the_setting() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let top = face_of(&bar, e, [0.0, 1.0, 0.0]);
    for (a, b, stopped, under) in [(4.0, 2.0, 1625.0, 1620.0), (2.0, 4.0, 1620.0, 1620.0)] {
        let back = 20.0 * b * scx_num::fmath::powi(f64::max(a - 3.0, 0.0), 2) / (2.0 * a);
        assert!(rel(1700.0 - 10.0 * a * b + back, stopped) < 1e-15);
        assert!(rel(1700.0 - 10.0 * a * b, under) < 1e-15);
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along: top,
        });
        for (what, got, want) in [
            (
                "stop",
                blended(&bar, &[e], size.clone(), Section::Chord),
                stopped,
            ),
            (
                "cut under",
                blended_cut_under(&bar, &[e], size.clone(), Section::Chord),
                under,
            ),
        ] {
            let got = got.unwrap_or_else(|err| panic!("a {a} b {b} {what}: {err:?}"));
            sound(&format!("bar chamfer {a} x {b} {what}"), &got);
            let v = vol(&got);
            assert!(
                rel(v, want) < 1e-9,
                "a {a} b {b} {what}: volume {v} against {want}"
            );
        }
    }
}

/// An angle chamfer of the bar, 2 down the side at atan 2 to it: the top's setback is 4, the
/// two-distance chamfer's (4, 2) above, and it stops or cuts under the same way.
#[test]
fn the_stepped_bar_s_angle_chamfer_follows_the_setting() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let side = face_of(&bar, e, [1.0, 0.0, 0.0]);
    let size = Size::Chamfer(Chamfer::DistanceAngle {
        distance: mm(2.0),
        angle: scx_num::fmath::atan(2.0),
        along: side,
    });
    for (what, got, want) in [
        (
            "stop",
            blended(&bar, &[e], size.clone(), Section::Chord),
            1625.0,
        ),
        (
            "cut under",
            blended_cut_under(&bar, &[e], size.clone(), Section::Chord),
            1620.0,
        ),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("bar angle chamfer {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "{what}: volume {v} against {want}");
    }
}

/// The lens a round of `r` on the bar's edge stopped on the riser keeps under it, per unit
/// length: its circle about (10 - r, 5 - r) under the top for x in [10 - r, 7].
fn kept_lens(r: f64) -> f64 {
    let u = r - 3.0;
    if u <= 0.0 {
        return 0.0;
    }
    let primitive = 0.5 * u * (r * r - u * u).sqrt() + 0.5 * r * r * scx_num::fmath::asin(u / r);
    r * u - primitive
}

/// A chord-width round of the bar of width `4 sqrt 2` across the right angle is the round of 4
/// (setbacks 4): stopped it keeps the lens under the riser, cut under it takes the whole
/// corner, as the round of 4 does.
#[test]
fn the_stepped_bar_s_chord_width_round_follows_the_setting() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let r = 4.0;
    let corner = 20.0 * r * r * (1.0 - PI / 4.0);
    let stopped = 1700.0 - corner + 20.0 * kept_lens(r);
    let under = 1700.0 - corner;
    let size = Size::ChordWidth(mm(r * 2.0_f64.sqrt()));
    let radius = round(&bar, &[e], r).unwrap_or_else(|err| panic!("round: {err:?}"));
    assert!(rel(vol(&radius), stopped) < 1e-9, "round {}", vol(&radius));
    for (what, got, want) in [
        (
            "stop",
            blended(&bar, &[e], size.clone(), Section::Circle),
            stopped,
        ),
        (
            "cut under",
            blended_cut_under(&bar, &[e], size.clone(), Section::Circle),
            under,
        ),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("bar chord-width round {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "{what}: volume {v} against {want}");
    }
}

/// t2's 1218zz91: one reached footprint whether the wall touches the band's edge, stands a
/// little past it, or a boss crosses the edge's middle. On the bar, the chamfer of 3 meets the
/// riser at its foot (x = 7) and the chamfer of 2.99 stops 0.01 short: neither cuts under, and
/// both settings give the plain wedge. A boss 1.5 x 3 x 2 on the step (x 7.5 to 9), astride the
/// chamfer of 2's contact line (x = 8), at z 8 to 10, 9 to 11 and 10 to 12 across the edge's
/// middle: stopped it stands whole on its column, keeping the wedge's 1 under its foot
/// (`2 int_8^9 (x - 8) dx`), 1670 every time; cut under it overhangs the full wedge, 1669.
#[test]
fn a_touching_wall_a_small_gap_and_a_boss_across_the_middle_reach_one_footprint() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    for d in [3.0, 2.99] {
        let want = 1700.0 - 10.0 * d * d;
        for (what, got) in [
            ("stop", chamfer(&bar, &[e], d)),
            ("cut under", chamfer_cut_under(&bar, &[e], d)),
        ] {
            let got = got.unwrap_or_else(|err| panic!("d {d} {what}: {err:?}"));
            sound(&format!("bar chamfer {d} {what}"), &got);
            let v = vol(&got);
            assert!(
                rel(v, want) < 1e-9,
                "d {d} {what}: volume {v} against {want}"
            );
        }
    }
    for z in [8.0, 9.0, 10.0] {
        let part = union(&bar, &block([7.5, 5.0, z], [1.5, 3.0, 2.0]));
        let e = edge_at(&part, [10.0, 5.0, 1.0]);
        for (what, got, want) in [
            ("stop", chamfer(&part, &[e], 2.0), 1670.0),
            ("cut under", chamfer_cut_under(&part, &[e], 2.0), 1669.0),
        ] {
            let got = got.unwrap_or_else(|err| panic!("boss at z {z} {what}: {err:?}"));
            sound(&format!("bar boss at z {z} {what}"), &got);
            let v = vol(&got);
            assert!(
                rel(v, want) < 1e-9,
                "boss at z {z} {what}: volume {v} against {want}"
            );
        }
    }
}
