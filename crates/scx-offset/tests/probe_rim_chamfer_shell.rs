// Written for solidcorex. Apache-2.0.
//! Row PF4955 (unclear-probe-1, slice 1): the pin's own cases of #30700 (solidcraft#29963), a
//! shell thicker than a cylinder's rim chamfer. An inset closes the band of a rim chamfer
//! where the inset circles of its top and its side meet; past that wall the cavity is the
//! plain cylinder's (open at the bottom) or the bore's, and short of it the chamfer's inset
//! stands between them. Each volume is the closed form of the pin's tests, to 1e-9.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, EdgeId};
use scx_surface::blend::Section;

use crate::sc_b11::{cut, cylinder, edge_at, face_at, mm, rel, shelled, sound, vol, with_cx};

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section: Section::Chord,
    };
    with_cx(|cx| {
        blend(b, &[ask], cx)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .done
            .body
    })
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's `rim_chamfered_cylinder`: a cylinder of radius 20 and height 30 on z = 0 with its
/// top rim chamfered 3 back on the top and 4 down the side, every length times `s`.
fn rim_chamfered_cylinder(s: f64) -> Brep {
    let b = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0 * s, 30.0 * s);
    let top = face_at(&b, [0.0, 0.0, 30.0 * s]);
    let rim = edge_at(&b, [12.0 * s, 16.0 * s, 30.0 * s]);
    blended(
        &b,
        vec![rim],
        Size::Chamfer(Chamfer::Distances {
            first: mm(3.0 * s),
            second: mm(4.0 * s),
            along: top,
        }),
    )
}

/// Pin `a_shell_thicker_than_a_rim_chamfer_drops_the_cone_from_its_cavity` (#30700), values in
/// the pin's test: the chamfer's cone 4 r + 3 z = 158 closes between the top's and the side's
/// insets at a wall of 6; short of it the cavity is the cylinder (radius 20 - t, height 30 - t)
/// less the ring of the triangle with legs 3 - t/2 and 4 - 2t/3; pin counts [7, 10, 6] short
/// of 6 and [6, 8, 5] from there on, at 1 and at 1/100 and 1000 times the size.
#[test]
fn a_shell_thicker_than_a_rim_chamfer_drops_the_cone_from_its_cavity() {
    let cases = [
        (5.9, [7, 10, 6]),
        (6.0, [6, 8, 5]),
        (6.5, [6, 8, 5]),
        (8.0, [6, 8, 5]),
        (10.0, [6, 8, 5]),
    ];
    for (s, walls) in [(0.01, 6.0..=6.5), (1.0, 5.9..=10.0), (1000.0, 6.0..=6.5)] {
        let whole = 11772.0 * PI * s * s * s;
        for (t, want_counts) in cases.iter().copied().filter(|c| walls.contains(&c.0)) {
            let b = rim_chamfered_cylinder(s);
            assert!(rel(vol(&b), whole) < 1e-9, "{s}: {}", vol(&b));
            let b = shelled(&b, &[[0.0, 0.0, 0.0]], t * s)
                .unwrap_or_else(|e| panic!("{s}: wall {t}: {e:?}"));
            let (a, h) = ((3.0 - t / 2.0).max(0.0), (4.0 - 2.0 * t / 3.0).max(0.0));
            let ring = 2.0 * PI * (17.0 - t / 2.0 + 2.0 * (20.0 - t)) / 3.0 * (a * h / 2.0);
            let cavity = PI * (20.0 - t) * (20.0 - t) * (30.0 - t) - ring;
            let want = (11772.0 * PI - cavity) * s * s * s;
            let got = vol(&b);
            assert!(rel(got, want) < 1e-9, "{s}: {t}: {got} {want}");
            assert_eq!(counts(&b), want_counts, "{s}: {t}");
            sound(&format!("{s}: {t}"), &b);
        }
    }
}

/// Pin `a_closed_shell_thicker_than_a_holes_rim_chamfer_has_a_plain_bore` (#30700): a
/// 60 x 60 x 20 block with a hole of radius 5, the hole's top rim chamfered 1, shelled closed
/// by 2: the cavity is the block's inset less the bore of radius 7. Pin counts [15, 32, 21].
#[test]
fn a_closed_shell_thicker_than_a_holes_rim_chamfer_has_a_plain_bore() {
    let block = crate::sc_b11::block([0.0; 3], [60.0, 60.0, 20.0]);
    let hole = cylinder([30.0, 30.0, -1.0], [0.0, 0.0, 1.0], 5.0, 22.0);
    let b = cut(&block, &hole);
    let rim = edge_at(&b, [35.0, 30.0, 20.0]);
    let b = blended(&b, vec![rim], Size::Chamfer(Chamfer::Equal(mm(1.0))));
    let whole = 72000.0 - 500.0 * PI - 16.0 * PI / 3.0;
    assert!(rel(vol(&b), whole) < 1e-9, "{}", vol(&b));
    let s = shelled(&b, &[], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    let want = whole - (56.0 * 56.0 * 16.0 - 49.0 * PI * 16.0);
    assert!(rel(vol(&s), want) < 1e-9, "{} {want}", vol(&s));
    assert_eq!(counts(&s), [15, 32, 21]);
    sound("holed block", &s);
}

/// Pin `a_closed_shell_past_a_band_between_two_rim_chamfers_ends_in_a_ridge` (#30700): a
/// disc of radius 20 and height 4 with both rims chamfered 1.5, shelled closed by 1.5 (pin
/// counts [9, 12, 7]); a tube of radii 10 and 20, height 30, both top rims chamfered 4,
/// shelled closed by 3 (pin counts [11, 19, 11]).
#[test]
fn a_closed_shell_past_a_band_between_two_rim_chamfers_ends_in_a_ridge() {
    let up = [0.0, 0.0, 1.0];
    let b = cylinder([0.0; 3], up, 20.0, 4.0);
    let rims = vec![
        edge_at(&b, [12.0, 16.0, 4.0]),
        edge_at(&b, [12.0, 16.0, 0.0]),
    ];
    let b = blended(&b, rims, Size::Chamfer(Chamfer::Equal(mm(1.5))));
    let whole = 1512.25 * PI;
    assert!(rel(vol(&b), whole) < 1e-9, "{}", vol(&b));
    let t = 1.5;
    let s = shelled(&b, &[], t).unwrap_or_else(|e| panic!("disc: {e:?}"));
    let (flat, ridge) = (18.5 - t * (SQRT_2 - 1.0), 20.5 - t * SQRT_2);
    let cavity = 2.0 * PI * (2.0 - t) / 3.0 * (flat * flat + flat * ridge + ridge * ridge);
    let want = whole - cavity;
    assert!(rel(vol(&s), want) < 1e-9, "disc: {} {want}", vol(&s));
    assert_eq!(counts(&s), [9, 12, 7], "disc");
    sound("disc", &s);

    let tube = cut(
        &cylinder([0.0; 3], up, 20.0, 30.0),
        &cylinder([0.0, 0.0, -1.0], up, 10.0, 32.0),
    );
    let rims = vec![
        edge_at(&tube, [12.0, 16.0, 30.0]),
        edge_at(&tube, [6.0, 8.0, 30.0]),
    ];
    let b = blended(&tube, rims, Size::Chamfer(Chamfer::Equal(mm(4.0))));
    let whole = 8520.0 * PI;
    assert!(rel(vol(&b), whole) < 1e-9, "{}", vol(&b));
    let t = 3.0;
    let s = shelled(&b, &[], t).unwrap_or_else(|e| panic!("tube: {e:?}"));
    let (inner, outer, top) = (10.0 + t, 20.0 - t, 26.0 - t * (SQRT_2 - 1.0));
    let cavity =
        PI * (outer * outer - inner * inner) * (top - t) + 2.0 * PI * 15.0 * (5.0 - t) * (5.0 - t);
    let want = whole - cavity;
    assert!(rel(vol(&s), want) < 1e-9, "tube: {} {want}", vol(&s));
    assert_eq!(counts(&s), [11, 19, 11], "tube");
    sound("tube", &s);
}
