// Written for solidcorex. Apache-2.0.
//! A blend made again after a face beside it moves is that blend: its face and edges come
//! from the old blend's (row PF4601; the pin's `OffsetFacesExecutive::restore`, step 6 of
//! `OffsetFaces`, which puts the followed blend's attributes on the new blend face and its
//! edges). SolidCraft's history names the round by it: after the move a reference told apart
//! by the round still finds its face (SolidCraft's
//! `a_reference_told_apart_by_a_face_a_blend_replaced_still_finds_its_face`). Before, the new
//! round came from nothing, named by its index.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::redundant_closure_for_method_calls
)]

use scx_brep::{Brep, EdgeId, FaceId, Origin};
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{block, face_at, fillet, mm, with_cx};

/// The edges face `f` of `b` shares with face `g`.
fn between(b: &Brep, f: FaceId, g: FaceId) -> Vec<EdgeId> {
    b.face(f)
        .unwrap()
        .uses()
        .map(|u| u.edge())
        .filter(|e| e.fins().any(|n| n.face == g))
        .map(|e| e.id())
        .collect()
}

#[test]
fn a_round_made_again_beside_a_moved_face_comes_from_the_round() {
    // A 40 x 20 x 10 block, its top front edge rounded 2; the front (y = 0) offset 2 out (the
    // SolidCraft case), or the top 1 up (the pin's `moved_top_and_a_round_put_back_on_its_sharp_edge`,
    // whose new round "stands for the old one").
    for (at, d) in [([20.0, 0.0, 5.0], 2.0), ([20.0, 10.0, 10.0], 1.0)] {
        moved(at, d);
    }
}

fn moved(at: [f64; 3], d: f64) {
    let b0 = block([0.0; 3], [40.0, 20.0, 10.0]);
    let body = fillet(&b0, &[[20.0, 0.0, 10.0]], 2.0);
    let round = face_at(
        &body,
        [
            20.0,
            2.0 - core::f64::consts::FRAC_1_SQRT_2 * 2.0,
            8.0 + core::f64::consts::FRAC_1_SQRT_2 * 2.0,
        ],
    );
    let front = face_at(&body, [20.0, 0.0, 5.0]);
    let top = face_at(&body, [20.0, 10.0, 10.0]);
    let (front_rail, top_rail) = (between(&body, round, front), between(&body, round, top));
    assert_eq!((front_rail.len(), top_rail.len()), (1, 1));
    let asked = face_at(&body, at);
    let done = with_cx(|cx| offset_faces(&body, &[(asked, mm(d))], Join::Extend, cx)).unwrap();
    let made = &done.body;
    // The round, made again, is the one face that comes from the old round, and only from it.
    let heirs = done.changes.faces.kept(round);
    assert_eq!(heirs.len(), 1, "{at:?}: {:?}", done.changes.faces);
    let new = heirs[0];
    assert_eq!(
        done.changes.faces.origins(new).unwrap().as_slice(),
        &[Origin::Face(round)]
    );
    // Its rails come from the old rails on the same faces.
    assert_eq!(done.changes.faces.kept(asked), vec![asked]);
    for (support, rail) in [(front, &front_rail), (top, &top_rail)] {
        let edges = between(made, new, support);
        assert!(!edges.is_empty());
        for e in edges {
            let os = done.changes.edges.origins(e).unwrap();
            assert_eq!(
                os.as_slice(),
                &[Origin::Edge(rail[0])],
                "{at:?}: {support:?}"
            );
        }
    }
    // Its end edges come from the old end edges on the same side faces.
    for x in [0.0, 40.0] {
        let side = face_at(&body, [x, 10.0, 5.0]);
        let old_end = between(&body, round, side);
        assert_eq!(old_end.len(), 1);
        for e in between(made, new, side) {
            let os = done.changes.edges.origins(e).unwrap();
            assert_eq!(
                os.as_slice(),
                &[Origin::Edge(old_end[0])],
                "{at:?}: end at x {x}"
            );
        }
    }
}
