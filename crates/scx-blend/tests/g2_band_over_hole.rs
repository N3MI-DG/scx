// Written for solidcorex. Apache-2.0.
//! Row PF5187 (user case `sharp_corner_in_fillet`): a 30 x 40 x 10 block with a triangular
//! through hole (9, 5)-(21, 5)-(15, 35), or a through pocket x 10..20, y 10..35, whose top
//! back edge (y = 40, z = 10) is rounded G2 (curvature, equal-area fullness) of setback `r`.
//! For `r` past 5 the band on the top face (y from `40 - r` to 40) runs over the hole's apex
//! or the pocket's back wall, so the crease trim cuts the band by the hole's walls. scx
//! refused some radii ("NURBS geometry is not intersected yet (after a foot)") and built
//! others; the pin builds every one.
//!
//! The volume: the block less the hole, less the G2 section `(1 - pi/4) r²` along the 30,
//! plus what the section would take off over the hole: `∫ w(y) d(y) dy` for `y` from `40 - r`
//! to 35, `w` the hole's width at `y` and `d` the depth the band cuts below the top. That
//! term is at least 0 and at most the hole's area over the band times the band's depth at
//! `y = 35`; the G2 section leaves the face with order-3 contact, so it is small. Each case
//! is also checked against the pin's volume (solidcore at the pin, `blend` with
//! `Blend::Curvature`, `volume(1e-12)`), which lies within that bracket.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b3::{
    blend, edges_at, extrude_on, faces, full_clean, g2_ask, p3, plane_xy, polygon, vol, with_cx,
};
use scx_brep::Brep;
use scx_check::{Class, Scope};

/// The block with `hole` through it.
fn holed(hole: &[[f64; 2]]) -> Brep {
    extrude_on(
        &plane_xy(),
        polygon(&[[0.0, 0.0], [30.0, 0.0], [30.0, 40.0], [0.0, 40.0]]),
        vec![polygon(hole)],
        0.0,
        10.0,
    )
}

const TRIANGLE: [[f64; 2]; 3] = [[9.0, 5.0], [21.0, 5.0], [15.0, 35.0]];
const POCKET: [[f64; 2]; 4] = [[10.0, 10.0], [20.0, 10.0], [20.0, 35.0], [10.0, 35.0]];

/// The top back edge rounded G2 of setback `r`: it builds, one face more, and its volume is
/// `pin` and within the closed-form bracket (`hole_area`: the hole's area at `y > 40 - r`,
/// which bounds the term over the hole with the band's depth there). Full clean where
/// `clean`, else Full finds no failure and a solid, its undecided pairs allowed.
fn check(hole: &[[f64; 2]], hole_area: f64, r: f64, pin: f64, clean: bool) {
    let body = holed(hole);
    let base = vol(&body);
    let out = blend(&body, &[g2_ask(edges_at(&body, &[p3(2.0, 40.0, 10.0)]), r)])
        .unwrap_or_else(|e| panic!("r {r}: {e}"));
    if clean {
        full_clean(&out, &format!("r {r}"));
    } else {
        let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert!(found.list.is_empty(), "r {r}: {found:?}");
        assert_eq!(found.class, Class::Solid, "r {r}");
    }
    assert_eq!(faces(&out), faces(&body) + 1, "r {r}");
    let v = vol(&out);
    let plain = base - (1.0 - FRAC_PI_4) * r * r * 30.0;
    // Over the hole the band is at most `r - 5` from its foot, where the section's slope is
    // under 1 (it reaches 1 only at the middle, `r / 2` from the foot), so its depth there is
    // under `r - 5`.
    let over = hole_area * (r - 5.0);
    assert!(
        v >= plain - 1e-9 && v <= plain + over,
        "r {r}: {v} outside [{plain}, {}]",
        plain + over
    );
    assert!((v - pin).abs() < 1e-6, "r {r}: {v} against the pin's {pin}");
}

/// The triangle's area at `y > 40 - r`: the apex triangle of height `r - 5`.
fn apex(r: f64) -> f64 {
    let h = r - 5.0;
    0.5 * h * (0.4 * h)
}

/// The sweep over the radii the row names (5.1, 5.3, 5.6, 5.8, 6.1 and 7 refused) and its
/// neighbours, each with the pin's volume.
#[test]
fn g2_band_over_a_triangular_hole_builds_at_every_radius() {
    for (r, pin) in [
        (5.05, 10_035.813_499_861_3),
        (5.1, 10_032.546_186_899_9),
        (5.3, 10_019.155_032_858_6),
        (5.6, 9_998.102_622_571_7),
        (5.8, 9_983.423_976_901_0),
        (6.0, 9_968.230_517_084_3),
        (6.1, 9_960.440_796_898_8),
        (6.5, 9_927.996_185_141_4),
        (7.0, 9_884.551_319_553_3),
    ] {
        check(&TRIANGLE, apex(r), r, pin, true);
    }
}

/// The pocket variant: the band crosses the pocket's back wall (y = 35) and runs on along
/// its sides. Full finds no failure; it leaves the band against the back wall undecided (the
/// general intersector's iso line of the band's net lies in the wall's plane, `IsoTouch`
/// unresolved), a check gap asked as its own row.
#[test]
fn g2_band_over_a_pocket_builds() {
    for (r, pin) in [
        (5.3, 9_319.155_315_011_2),
        (5.8, 9_283.451_376_500_3),
        (6.0, 9_268.302_198_072_1),
    ] {
        check(&POCKET, 10.0 * (r - 5.0), r, pin, false);
    }
}
