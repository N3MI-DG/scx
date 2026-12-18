// Written for solidcorex. Apache-2.0.
//! Rounds on the NURBS twins of plain blocks (row `PF4778`): a face replaced by its exact
//! NURBS image is the same point set, so the round on the twin is the round on the analytic
//! body, and the rail's crossing of a twin face across a boundary edge is certified as the
//! crossing of the plane it equals.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_bodyq::nurbs_twin;
use scx_brep::{Brep, EdgeId};

use crate::sc::{area, block, edges_at, extrude_xy, polygon, rel, round, sound, vol};

fn all_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges().map(scx_brep::Edge::id).collect()
}

fn l_block() -> Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [60.0, 0.0],
            [60.0, 8.0],
            [8.0, 8.0],
            [8.0, 40.0],
            [0.0, 40.0],
        ]),
        vec![],
        0.0,
        20.0,
    )
}

/// Every edge of an L block rounded R2 on its NURBS twin: the analytic block's round.
#[test]
fn every_edge_of_an_l_blocks_twin_rounds_as_the_block() {
    let l = l_block();
    let base = round(&l, &all_edges(&l), 2.0).unwrap();
    let twin = nurbs_twin(&l, &[]).unwrap().body;
    let f = match round(&twin, &all_edges(&twin), 2.0) {
        Ok(f) => f,
        Err(e) => panic!("twin: {e:?}"),
    };
    sound("L block twin", &f);
    assert!(rel(vol(&f), vol(&base)) < 1e-9, "volume {} vs {}", vol(&f), vol(&base));
    assert!(rel(area(&f), area(&base)) < 1e-9, "area {} vs {}", area(&f), area(&base));
}

/// Probe: the base and the twin of `b` with `edges` rounded at `r`, by volume and area.
fn same_on_twin(case: &str, b: &Brep, edges: &[EdgeId], r: f64) {
    let base = round(b, edges, r).unwrap();
    let twin = nurbs_twin(b, &[]).unwrap().body;
    let f = match round(&twin, edges, r) {
        Ok(f) => f,
        Err(e) => panic!("{case} twin: {e:?}"),
    };
    sound(case, &f);
    assert!(rel(vol(&f), vol(&base)) < 1e-9, "{case} volume {} vs {}", vol(&f), vol(&base));
    assert!(rel(area(&f), area(&base)) < 1e-9, "{case} area {} vs {}", area(&f), area(&base));
}

/// A 40 x 40 x 2 plate's four top edges rounded at its thickness, on its twin.
#[test]
fn a_plates_twin_rounded_at_its_thickness_is_the_plates_round() {
    let b = block([-20.0, -20.0, 0.0], [40.0, 40.0, 2.0]);
    let e = edges_at(&b, &[[0.0, -20.0, 2.0], [20.0, 0.0, 2.0], [0.0, 20.0, 2.0], [-20.0, 0.0, 2.0]]);
    same_on_twin("plate", &b, &e, 2.0);
}

/// Every edge of a block rounded R2, on its twin.
#[test]
fn every_edge_of_a_blocks_twin_rounds_as_the_block() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    same_on_twin("block", &b, &all_edges(&b), 2.0);
}

/// Two top edges of a block meeting at a corner, rounded R2, on its twin.
#[test]
fn two_top_edges_of_a_blocks_twin_round_as_the_block() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let e = edges_at(&b, &[[15.0, 0.0, 10.0], [30.0, 10.0, 10.0]]);
    same_on_twin("two edges", &b, &e, 2.0);
}
