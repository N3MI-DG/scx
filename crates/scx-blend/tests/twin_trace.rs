// Written for solidcorex. Apache-2.0.
//! Rounds on the NURBS twins of plain blocks (row `PF4778`): a face replaced by its exact
//! NURBS image is the same point set, so the round on the twin is the round on the analytic
//! body. A rail's crossing of a flat twin face across a boundary edge is read by the plane
//! form its net is proved to lie on, and its fence on a flat twin support is the plane's.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_bodyq::nurbs_twin;
use scx_brep::{Brep, EdgeId};

use crate::sc::{area, block, edges_at, rel, round, sound, vol};

fn all_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges().map(scx_brep::Edge::id).collect()
}

/// The round of `edges` at `r` on `b`'s NURBS twin is the round on `b`: the same volume
/// and area, and it checks clean.
fn same_on_twin(case: &str, b: &Brep, edges: &[EdgeId], r: f64) -> Brep {
    let base = round(b, edges, r).unwrap();
    let twin = nurbs_twin(b, &[]).unwrap().body;
    let f = match round(&twin, edges, r) {
        Ok(f) => f,
        Err(e) => panic!("{case} twin: {e:?}"),
    };
    sound(case, &f);
    let (v, a) = ((vol(&f), vol(&base)), (area(&f), area(&base)));
    assert!(rel(v.0, v.1) < 1e-9, "{case} volume {v:?}");
    assert!(rel(a.0, a.1) < 1e-9, "{case} area {a:?}");
    f
}

/// A 40 x 40 x 2 plate's four top edges rounded at its thickness, on its twin (the
/// form-twin pass's `trace_undecided`: each rail runs along its side face's bottom edge and
/// meets the next side's twin at a double root, read across that plane's fence). Closed form
/// (`moved_plate_round`): the block less `(4 - pi) r^2` along each edge's 40, with
/// `16 - 4 pi - 8 / 3` put back at each corner.
#[test]
fn a_plates_twin_rounded_at_its_thickness_is_the_plates_round() {
    let b = block([-20.0, -20.0, 0.0], [40.0, 40.0, 2.0]);
    let e = edges_at(
        &b,
        &[
            [0.0, -20.0, 2.0],
            [20.0, 0.0, 2.0],
            [0.0, 20.0, 2.0],
            [-20.0, 0.0, 2.0],
        ],
    );
    let f = same_on_twin("plate", &b, &e, 2.0);
    let pi = core::f64::consts::PI;
    let want = 3200.0 - 160.0 * (4.0 - pi) + 4.0 * (16.0 - 4.0 * pi - 8.0 / 3.0);
    assert!(rel(vol(&f), want) < 1e-9, "volume {} vs {want}", vol(&f));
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

/// Every edge of an L block rounded R2, on its twin: the inner corner's rails cross the
/// knot lines of the earlier rounds' nets.
#[test]
fn every_edge_of_an_l_blocks_twin_rounds_as_the_block() {
    let l = crate::sc::extrude_xy(
        crate::sc::polygon(&[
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
    );
    same_on_twin("L block", &l, &all_edges(&l), 2.0);
}
