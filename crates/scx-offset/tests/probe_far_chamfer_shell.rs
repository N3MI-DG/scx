// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own case of #29627 (solidcraft#29626), a large
//! chamfered cylinder far from the origin shelled with its bottom open. A cylinder of radius
//! 20 m and height 30 m (the lengths in mm), its seam 0.6131 rad from the frame's x as
//! SolidCraft puts it, stands at two bases 100 m and more from the origin; its top rim is
//! chamfered 3 m back on the top and 4 m down the side, and it is shelled 2 m inward with the
//! bottom face open. The pin refused the offset chamfer's B-spline face once with `SmFace::Test
//! #36` ("Face Near missing Seam"); the closed form below is the pin test's.
//!
//! Exact volume of the shell: the outer body is the cylinder less the ring the chamfer cuts,
//! `pi (20^2 26 + 4/3 (20^2 + 20 17 + 17^2))` in units of 1e9 mm^3, `11 772 pi`; the cavity
//! (inner radius 18, top at 28, its chamfer moved by (-1.6, -1.2) so it meets r = 18 at
//! z = 76/3 and z = 28 at r = 16) is `80 816 / 9 pi`; the wall is `25 132 / 9 pi` (1e9 mm^3).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::Brep;
use scx_num::fmath;

use crate::sc_b11::{edge_at, face_at, frame, mm, rel, shelled, sound, vol, with_cx};

/// A cylinder of radius `r` and height `h` up from `base`, its seam `0.6131` from the frame's x.
fn cylinder_with_seam(base: [f64; 3], r: f64, h: f64) -> Brep {
    let a = 0.6131;
    let f = frame(base, [0.0, 0.0, 1.0], [fmath::cos(a), fmath::sin(a), 0.0]);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// Pin `chamfered_large_cylinder_off_origin_shells_without_near_seam_refusal` (#29627), values
/// in the pin's test: the shell's volume `25 132 / 9 pi 1e9` to 1e-9 at both bases.
#[test]
fn a_large_chamfered_cylinder_off_origin_shells_without_a_near_seam_refusal() {
    let expected = (25_132.0 / 9.0) * 1.0e9 * PI;
    for base in [[100_000.0, 0.0, 0.0], [100_000.0, -200_000.0, 50_000.0]] {
        let b = cylinder_with_seam(base, 20_000.0, 30_000.0);
        let top = face_at(&b, [base[0], base[1], base[2] + 30_000.0]);
        let rim = edge_at(
            &b,
            [base[0] + 12_000.0, base[1] + 16_000.0, base[2] + 30_000.0],
        );
        let ask = BlendAsk {
            edges: vec![rim],
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(3_000.0),
                second: mm(4_000.0),
                along: top,
            }),
            section: scx_surface::blend::Section::Chord,
        };
        let b = with_cx(|cx| {
            blend(&b, &[ask], cx)
                .unwrap_or_else(|e| panic!("{e:?}"))
                .done
                .body
        });
        let s = shelled(&b, &[base], 2_000.0).unwrap_or_else(|e| panic!("base {base:?}: {e:?}"));
        sound(&format!("base {base:?}"), &s);
        let got = vol(&s);
        assert!(
            rel(got, expected) < 1e-9,
            "base {base:?}: {got} vs {expected}"
        );
    }
}
