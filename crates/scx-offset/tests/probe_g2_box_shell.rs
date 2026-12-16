// Written for solidcorex. Apache-2.0.
//! Row PF4955 (unclear-probe-1, slice 1): the pin's own case of #29604 (solidcore#3589): a
//! 70 x 50 x 30 box with its four upright edges rounded curvature-continuous (G2, size 11)
//! and shelled inward 1, 2 and 3, open at the top, is the wall each time. The pin gave, at 2,
//! the inner offset block (83057) with no error: the second side's bound of a round's section
//! grew from the first's, so the offset's box was 1.4e10 wide.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_mass::{RelAccuracy, area, edge_length, face_area};
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::sc_b11::{block, edge_at, face_at, mm, rel, shelled, sound, vol, with_cx};

fn rounded() -> Brep {
    let b = block([0.0; 3], [70.0, 50.0, 30.0]);
    let edges = [
        [70.0, 0.0, 15.0],
        [70.0, 50.0, 15.0],
        [0.0, 50.0, 15.0],
        [0.0, 0.0, 15.0],
    ]
    .map(|p| edge_at(&b, p))
    .to_vec();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(11.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    };
    with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// Pin `a_box_with_curvature_continuous_upright_edges_shells_to_its_wall` (#29604): the wall
/// is closed form in the inward distance d below the rounds' least radius of curvature: the
/// faces but the top, area A, swept inward d, less d^2/2 per unit of mean curvature on the
/// rounds (each turns a quarter over the height 30: 30 pi in all), less the d by d overlap
/// along the bottom face's rim (perimeter P), plus the d^3 pi the overlap counts twice where
/// the rim follows the rounds: `W = d A - 30 pi d^2 - P d^2 + pi d^3`, to 1e-7.
#[test]
fn a_box_with_curvature_continuous_upright_edges_shells_to_its_wall() {
    let part = rounded();
    let top = face_at(&part, [35.0, 25.0, 30.0]);
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let whole = area(
        &part,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let lid = face_area(
        part.face(top).unwrap(),
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let open_area = whole - lid;
    let rim: f64 = part
        .edges()
        .filter(|e| e.start().point().z.abs() < 1e-9 && e.end().point().z.abs() < 1e-9)
        .map(|e| {
            edge_length(e, accuracy, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value
        })
        .sum();
    for d in [1.0_f64, 2.0, 3.0] {
        let made = shelled(&part, &[[35.0, 25.0, 30.0]], d)
            .unwrap_or_else(|e| panic!("wall {d}: shell failed: {e:?}"));
        sound(&format!("wall {d}"), &made);
        let wall = vol(&made);
        let expected = d * open_area - 30.0 * PI * d * d - rim * d * d + PI * d * d * d;
        assert!(
            rel(wall, expected) < 1e-7,
            "wall {d}: volume {wall}, the closed form {expected}"
        );
    }
}
