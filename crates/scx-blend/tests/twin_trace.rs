// Written for solidcorex. Apache-2.0.
//! Rounds on the NURBS twins of plain blocks (row `PF4778`): a face replaced by its exact
//! NURBS image is the same point set, so the round on the twin is the round on the analytic
//! body, and the rail's crossing of a twin face across a boundary edge is certified as the
//! crossing of the plane it equals.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_bodyq::nurbs_twin;
use scx_brep::{Brep, EdgeId};

use crate::sc::{area, extrude_xy, polygon, rel, round, sound, vol};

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
