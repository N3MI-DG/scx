// Written for solidcorex. Apache-2.0.
//! Row `PF5564`: a chamfer's volume does not depend on where a boss stands in its band. The
//! PF1559 block 40 x 30 x 20 with a 4 x 4 x 5 box boss at y 6..10 on its top, astride the
//! contact line y = 8 of the front top edge's equal chamfer of 8 (band y 0..8). Under the owner's
//! ruling d7 (kept by D69 A) the chamfer is built as if the boss's walls went on below the top,
//! what it takes cut from the block, the boss standing whole over it: the block less the
//! chamfer's prism, `40 * 8^2 / 2`, plus the boss's 80, 22800, wherever the boss stands. 13
//! faces: the block's 6 with the chamfer's, the boss's 5, and the underside of its foot left
//! over the chamfer.
//!
//! Before, the edge's middle (x 20) decided the route: under the boss (16 < x < 20) the rail is
//! off the top there, and the crease trim built 22800; elsewhere the rail left the top partway
//! and was judged into the material as a round's (PF5377), and the into-wall route kept the
//! column under the boss's foot (`4 int_6^8 (8 - y) dy = 8` more, 22808). With a boss side on
//! the middle (x 16, 20) the rail's first foot is on the boss's foot edge and the leave there
//! was not read: the build refused and the into-wall route built 22808. The pin builds 22800
//! (13 faces) at every x from 2 to 34; at 0 and 36, the boss's side flush with the block's end
//! (12 faces, the side and the end one face), it refuses (status 1001, docs/12
//! `chamfer-boss-flush-with-end-refused`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use crate::sc::{block, chamfer, edge_at, rel, sound, union, vol};

#[test]
fn a_boss_astride_a_chamfer_s_contact_line_takes_one_volume_wherever_it_stands() {
    let truth = 40.0 * 30.0 * 20.0 - 40.0 * 8.0 * 8.0 / 2.0 + 4.0 * 4.0 * 5.0;
    let top = block([0.0; 3], [40.0, 30.0, 20.0]);
    for x in [
        0.0, 2.0, 6.0, 10.0, 14.0, 15.9, 16.0, 16.1, 18.0, 20.0, 22.0, 26.0, 30.0, 34.0, 36.0,
    ] {
        let boss = union(&top, &block([x, 6.0, 20.0], [4.0, 4.0, 5.0]));
        let e = edge_at(&boss, [2.0, 0.0, 20.0]);
        let got = chamfer(&boss, &[e], 8.0).unwrap_or_else(|err| panic!("x {x}: {err:?}"));
        sound(&format!("boss at {x}"), &got);
        let v = vol(&got);
        assert!(rel(v, truth) < 1e-12, "x {x}: volume {v} against {truth}");
        let flush = x == 0.0 || x == 36.0;
        assert_eq!(got.faces().count(), if flush { 12 } else { 13 }, "x {x}");
    }
}
