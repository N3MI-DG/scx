// Written for solidcorex. Apache-2.0.
//! Shells open at a face whose wall steps where the open face meets a corner (rows PF3062,
//! PF3063), past the two SolidCraft cases in `sc_b11_shells`: a plate whose top front round
//! runs into its front right round under an open top (the step along the top round ends on
//! the right side and the vertical round tangent to it), and a box on a box overhanging it,
//! opened at the upper box's side over the saddle corner (the lower box's top and the
//! overhang's underside, one plane, move apart). Each wall Full clean, against its closed form
//! (the plate's within its rounds' shared corner).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use crate::sc_b11::{block, fillet, rel, shelled, sound, union, vol};

/// A 25 x 17.5 x 35 box under a 15 x (17.5 + `o`) x 7.5 box from x 7.5, overhanging it by `o`
/// at the back.
fn box_on_box(o: f64) -> scx_brep::Brep {
    union(
        &block([0.0; 3], [25.0, 17.5, 35.0]),
        &block([7.5, 0.0, 35.0], [15.0, 17.5 + o, 7.5]),
    )
}

/// [`box_on_box`] shelled `t` open at the upper box's side x = 7.5: the solid less the cavity
/// in the lower box, over it out to the opened side, and in the overhang.
fn open_side_volume(o: f64, t: f64) -> f64 {
    let solid = 25.0 * 17.5 * 35.0 + 15.0 * (17.5 + o) * 7.5;
    let lower = (25.0 - 2.0 * t) * (17.5 - 2.0 * t) * (35.0 - 2.0 * t);
    let above = (15.0 - t) * (17.5 - 2.0 * t) * 7.5;
    let overhang = (15.0 - t) * o * (7.5 - 2.0 * t);
    solid - lower - above - overhang
}

#[test]
fn a_box_on_box_opened_over_its_saddle_corner_shells_at_each_wall() {
    for o in [1.0, 2.5, 4.0] {
        for t in [0.5, 1.0, 1.5, 2.5] {
            let case = format!("overhang {o} wall {t}");
            let s = shelled(&box_on_box(o), &[[7.5, 8.75, 38.75]], t)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &s);
            let want = open_side_volume(o, t);
            assert!(rel(vol(&s), want) < 1e-9, "{case}: {} vs {want}", vol(&s));
        }
    }
}

/// The 60 x 40 x 15 plate with its top front and front right edges rounded `r`, shelled `t`
/// open at the top, `t < r`: the cavity is the 60 - 2t by 40 - 2t box from z = t up to
/// 15 - t with inner rounds of `r - t` (corner `a = (1 - pi/4)(r - t)^2` along both), and over
/// it the step from the top round's tangent line y = r back up through the top. The rounds'
/// shared corner is left out, under `(r - t)^3`.
fn plate_volume(body: f64, r: f64, t: f64) -> f64 {
    let (l, h) = (60.0 - 2.0 * t, 15.0 - 2.0 * t);
    let a = (1.0 - PI / 4.0) * (r - t) * (r - t);
    body - (l * (40.0 - 2.0 * t) * h - a * (l + h)) - l * (40.0 - r - t) * t
}

#[test]
fn a_plate_whose_rounds_meet_under_its_open_top_shells_at_each_wall() {
    for (r, t) in [(2.0, 1.0), (2.0, 1.5), (2.0, 1.9), (3.0, 1.0), (3.0, 2.0)] {
        let case = format!("round {r} wall {t}");
        let b = block([0.0; 3], [60.0, 40.0, 15.0]);
        let b = fillet(&b, &[[30.0, 0.0, 15.0], [60.0, 0.0, 7.0]], r);
        let s = shelled(&b, &[[30.0, 20.0, 15.0]], t).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(&case, &s);
        let want = plate_volume(vol(&b), r, t);
        let corner = (r - t) * (r - t) * (r - t);
        assert!(
            (vol(&s) - want).abs() < corner,
            "{case}: {} vs {want}",
            vol(&s)
        );
    }
}
