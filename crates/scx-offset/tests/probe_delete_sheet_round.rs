// Written for solidcorex. Apache-2.0.
//! Row PF4955 (unclear-probe-1, slice 1): the pin's own case of #31085 (issue #26563, Delete
//! Face): a round or bevel between two surface bodies, open at its ends (no face beyond them),
//! comes off and the two sheets meet in a sharp edge. Lives with the shell tests for their
//! block, blend and area helpers (scx-local sits below scx-blend).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_local::{delete_faces, remove_faces};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::Section;

use crate::sc_b11::{block, edge_at, face_at, mm, with_cx};

fn total_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Pin `deleting_a_round_open_at_both_or_one_end_of_a_sheet_meets_in_a_sharp_edge` (#31085): a
/// block [-10, 10] x [0, 10] x [0, 10], the edge on y = 0, z = 0 beveled or rounded 2, then
/// its faces on y = 10, z = 10, x = 10 (and, for both ends open, x = -10) removed: two sheets
/// and the round. Deleting the round gives two planar faces of 20 x 10 (area 400) with both
/// ends open, or three (the 10 x 10 end kept: area 500), meeting in a sharp edge.
#[test]
#[ignore = "PF4973 delete_faces refuses a round between open sheets (NonManifold)"]
fn deleting_a_round_open_at_both_or_one_end_of_a_sheet_meets_in_a_sharp_edge() {
    let s2 = 2.0 - 2.0_f64.sqrt();
    for bevel in [true, false] {
        for both_ends in [true, false] {
            let case = format!("bevel {bevel}, both ends {both_ends}");
            let b = block([-10.0, 0.0, 0.0], [20.0, 10.0, 10.0]);
            let ask = BlendAsk {
                edges: vec![edge_at(&b, [0.0, 0.0, 0.0])],
                size: if bevel {
                    Size::Chamfer(Chamfer::Equal(mm(2.0)))
                } else {
                    Size::Radius(mm(2.0))
                },
                section: if bevel {
                    Section::Chord
                } else {
                    Section::Circle
                },
            };
            let cut = with_cx(|cx| blend(&b, &[ask], cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body;
            let mut away = vec![
                face_at(&cut, [0.0, 10.0, 5.0]),
                face_at(&cut, [0.0, 5.0, 10.0]),
                face_at(&cut, [10.0, 5.0, 5.0]),
            ];
            if both_ends {
                away.push(face_at(&cut, [-10.0, 5.0, 5.0]));
            }
            assert_eq!(away.len(), if both_ends { 4 } else { 3 }, "{case}");
            let sheet = with_cx(|cx| remove_faces(&cut, &away, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body;
            let mid = if bevel { 1.0 } else { s2 };
            let round = vec![face_at(&sheet, [0.0, mid, mid])];
            let healed = with_cx(|cx| delete_faces(&sheet, &round, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .body;
            assert_eq!(
                healed.faces().count(),
                if both_ends { 2 } else { 3 },
                "{case}"
            );
            // the wall on y = 0 and the floor on z = 0, one face each
            face_at(&healed, [0.0, 0.0, 5.0]);
            face_at(&healed, [0.0, 5.0, 0.0]);
            let got = total_area(&healed);
            let want = if both_ends { 400.0 } else { 500.0 };
            assert!((got - want).abs() < 1e-6, "{case}: {got} mm2, want {want}");
        }
    }
}
