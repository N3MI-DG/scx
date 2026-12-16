// Written for solidcorex. Apache-2.0.
//! Pin #30060 (fillet: the three rounds at a gusset's tip build, the same on both sides, issue
//! #29150), the pin's own cases (`rib_tip_rounds.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use std::f64::consts::PI;

use scx_brep::Brep;
use scx_make::{Span, extrude};
use scx_num::fmath;
use scx_planar::Region;

use crate::probe3_support::{
    block, edge_at, frame, mm, polygon, round, sound, union, vol, with_cx,
};

/// The wall's face is at `x = X0`, the plate's top at `z = Z0`; the rib is `W` long on the
/// plate and `H` high on the wall, from `y = -HALF` to `HALF`.
const X0: f64 = 12.0;
const Z0: f64 = 10.0;
const W: f64 = 8.0;
const H: f64 = 22.0;
const HALF: f64 = 3.0;

/// The plate, the wall block standing on it and the triangular rib between them (6 thick, its
/// sloped top running into the wall at 20 degrees).
fn bracket() -> Brep {
    // the triangle (X0, Z0), (X0 + W, Z0), (X0, Z0 + H) in the plane y = HALF, run along -y
    let rib = with_cx(|cx| {
        let tri = polygon(&[[X0, Z0], [X0 + W, Z0], [X0, Z0 + H]]);
        let region = Region::new(tri, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0, HALF, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        extrude(&region, &f, Span::new(mm(0.0), mm(2.0 * HALF)), cx)
            .unwrap()
            .body
    });
    let plate = block([-40.0, -15.0, 0.0], [80.0, 30.0, Z0]);
    let wall = block([-X0, -15.0, Z0], [2.0 * X0, 30.0, H + 6.0]);
    union(&union(&plate, &wall), &rib)
}

/// What rounding the three edges at the tip's end on `side` (`-1.0` or `1.0`, the sign of y) at
/// `r` gives: the rounded part or the refusal.
fn rounded(side: f64, r: f64) -> Result<Brep, String> {
    let b = bracket();
    let y = side * HALF;
    let edges = [
        edge_at(&b, [X0, 0.0, Z0 + H]),
        edge_at(&b, [X0, y, Z0 + H / 2.0]),
        edge_at(&b, [X0 + W / 2.0, y, Z0 + H / 2.0]),
    ];
    round(&b, &edges, r)
}

/// #30060, the pin's `the_rounds_at_a_rib_tip_build_alike_at_both_ends`
/// (solidcore-ops/tests/rib_tip_rounds.rs): a plate, a wall and a 6 thick triangular rib
/// between them; the top against the wall, the side against the wall and the sloped outside
/// edge at the tip's end on each side are rounded together at 0.5, 1 and 2. The pin builds
/// valid bodies of 17 faces, 43 edges and 28 vertices at both ends, each taking
/// `along r^2` of volume to within `0.2 r^3`, for `along = (H - hypot(W, H)) (1 - pi/4) + 6
/// (tan 10 deg - pi/18)`, the two ends' volumes within 1e-3 of each other. (The pin also asserts
/// the polls of cancellation each end takes are within a tenth of each other; scx has no such
/// counter.)
#[test]
#[ignore = "PF5034 #30060 rounds not alike at both ends"]
fn probe3_rounds_at_a_rib_tip_build_alike_at_both_ends() {
    let v0 = vol(&bracket());
    let quarter = 1.0 - PI / 4.0;
    let shallow = fmath::tan(PI / 18.0) - PI / 18.0;
    let along = (H - fmath::hypot(W, H)) * quarter + 2.0 * HALF * shallow;
    for r in [0.5, 1.0, 2.0] {
        let [a, b] =
            [-1.0, 1.0].map(|side| rounded(side, r).unwrap_or_else(|e| panic!("{side} {r}: {e}")));
        for (side, body) in [("-y", &a), ("+y", &b)] {
            sound(&format!("r {r} {side}"), body);
            let counts = (
                body.faces().count(),
                body.edges().count(),
                body.vertices().count(),
            );
            assert_eq!(counts, (17, 43, 28), "r {r} {side}");
            let taken = vol(body) - v0;
            assert!(
                (taken - along * r * r).abs() < 0.2 * r * r * r,
                "r {r} {side}: {taken} for {}",
                along * r * r
            );
        }
        assert!(
            (vol(&a) - vol(&b)).abs() < 1e-3,
            "r {r}: {} and {}",
            vol(&a),
            vol(&b)
        );
    }
}

/// #30060, the pin's `rounds_too_large_for_a_rib_tip_are_refused_alike_at_both_ends`: at 4 mm
/// the rib's side face has no room for its two rounds, refused (`Error::NoRoom`) at both ends.
#[test]
fn probe3_rounds_too_large_for_a_rib_tip_are_refused_at_both_ends() {
    for side in [-1.0, 1.0] {
        let made = rounded(side, 4.0);
        assert!(made.is_err(), "side {side}: built, the pin refuses it");
    }
}
