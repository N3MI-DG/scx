// Written for solidcorex. Apache-2.0.
//! Row PF5187 (user case `sharp_corner_in_fillet`): a 30 x 40 x 10 block with a triangular
//! through hole (9, 5)-(21, 5)-(15, 35), or a through pocket x 10..20, y 10..35, whose top
//! back edge (y = 40, z = 10) is rounded G2 (curvature, equal-area fullness) of setback `r`.
//! For `r` past 5 the band on the top face (y from `40 - r` to 40) runs over the hole's apex
//! or the pocket's back wall, so the crease trim cuts the band by the hole's walls. scx
//! refused some radii ("NURBS geometry is not intersected yet (after a foot)") and built
//! others; the pin builds every one but 5.2 (the pocket: but 5.05 to 5.2).
//!
//! The volume: the block less the hole, less the G2 section `(1 - pi/4) r²` along the 30,
//! plus what the section would take off over the hole: `∫ w(y) d(y) dy` for `y` from `40 - r`
//! to 35, `w` the hole's width at `y` and `d` the depth the band cuts below the top. That
//! term is at least 0 and at most the hole's area over the band times the band's depth at
//! `y = 35`; the G2 section leaves the face with order-3 contact, so it is small. Each case
//! is also checked against the pin's volume (solidcore at the pin, `blend` with
//! `Blend::Curvature`, `volume(1e-12)`), which lies within that bracket.
//!
//! Under `Proofs::Sample` (SolidCraft's default, "Certify geometry" off) the round's section
//! net is the sampled fit, which bulges past the top plane by up to 7e-7 over its first
//! 0.07 mm from the tangent foot and past the back plane near its far end. Stage 2's window
//! cut the net's piece on the end face x = 0 at both ends, and the piece, open at both, was
//! refused (`LooseSpan`, reported "after a foot") at 5.3, 5.65, 5.95, 6.25, 6.75 and 7 (5.65
//! and 5.95 built at gate 964, before the extrusion's faces were numbered in the pin's order,
//! PF4826, which changed the fit). Each open end is now carried to the merged point beyond it
//! on the face's straight edge, as one open end was.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b3::{edges_at, extrude_on, faces, full_clean, g2_ask, p3, plane_xy, polygon, vol};
use scx_blend::BlendOptions;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;

/// A context under `proofs`.
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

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

/// The top back edge rounded G2 of setback `r` under `proofs`: it builds, one face more, and
/// its volume is within the closed-form bracket (`hole_area`: the hole's area at
/// `y > 40 - r`, which bounds the term over the hole with the band's depth there) and is
/// `pin`'s where the pin builds, and Full clean.
fn check(hole: &[[f64; 2]], hole_area: f64, r: f64, pin: Option<f64>, proofs: Proofs) {
    let body = holed(hole);
    let base = vol(&body);
    let ask = g2_ask(edges_at(&body, &[p3(2.0, 40.0, 10.0)]), r);
    let out = with_proofs(proofs, |cx| {
        scx_blend::blend_with(&body, &[ask], &BlendOptions::default(), cx)
    })
    .map_or_else(|e| panic!("r {r} {proofs:?}: {e}"), |m| m.done.body);
    full_clean(&out, &format!("r {r}"));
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
    if let Some(pin) = pin {
        assert!((v - pin).abs() < 1e-6, "r {r}: {v} against the pin's {pin}");
    }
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
        check(&TRIANGLE, apex(r), r, Some(pin), Proofs::Prove);
    }
}

/// The pocket variant: the band crosses the pocket's back wall (y = 35) and runs on along
/// its sides. Full clean (row PF5209): the band's run along the side wall x = 10 is its iso
/// line u = 20, whose enclosure (`u` one rounding either side of 20) the check took as a hole
/// in the band's asks, leaving a sliver ask that was that iso line, lying in the wall's plane,
/// which the intersector refused (pair side wall / band undecided). Such a hull encloses no
/// area and is no hole now.
#[test]
fn g2_band_over_a_pocket_builds() {
    for (r, pin) in [
        (5.3, 9_319.155_315_011_2),
        (5.8, 9_283.451_376_500_3),
        (6.0, 9_268.302_198_072_1),
    ] {
        check(&POCKET, 10.0 * (r - 5.0), r, Some(pin), Proofs::Prove);
    }
}

/// The triangular hole under `Proofs::Sample`, at the radii SolidCraft refused (gate 1027) and
/// 5.2, which the pin refuses (`NotSolidBecause(PointersInvalid)`): the bracket alone there.
#[test]
fn g2_band_over_a_triangular_hole_builds_sampled() {
    for (r, pin) in [
        (5.2, None),
        (5.3, Some(10_019.155_032_858_6)),
        (5.65, Some(9_994.481_233_834_9)),
        (5.95, Some(9_972.077_135_331_1)),
        (6.25, Some(9_948.515_075_273_2)),
        (6.75, Some(9_906.674_624_308_6)),
        (7.0, Some(9_884.551_319_553_3)),
    ] {
        check(&TRIANGLE, apex(r), r, pin, Proofs::Sample);
    }
}

/// The pocket under `Proofs::Sample`, at the same radii and 5.1, which the pin refuses ("a
/// body edge moved onto a blend's crease leaves geometry the trim does not take off").
#[test]
fn g2_band_over_a_pocket_builds_sampled() {
    for (r, pin) in [
        (5.1, None),
        (5.3, Some(9_319.155_315_011_2)),
        (5.65, Some(9_294.492_058_287_1)),
        (5.95, Some(9_272.134_812_420_0)),
        (6.25, Some(9_248.694_485_984_2)),
        (6.75, Some(9_207.326_547_006_8)),
        (7.0, Some(9_185.604_997_661_5)),
    ] {
        check(&POCKET, 10.0 * (r - 5.0), r, pin, Proofs::Sample);
    }
}
