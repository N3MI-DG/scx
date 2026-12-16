// Written for solidcorex. Apache-2.0.
//! Pin PR #31739 (solidcraft#31383), pin test `solidcore-ops/tests/offset_surface.rs::
//! a_block_rounded_by_a_ball_shells_with_one_vertex_at_each_corner`: a 60 x 40 x 25 block
//! (corner (-30, -20, 0)) intersected with a ball at (0, 0, 12.5), shelled closed. The pin
//! builds each of six (radius, wall) cases with a valid check at its level All, the volume
//! below to a relative 1e-8, and 36 edges more than the body had (the cavity: 8 corners of 3
//! arcs, 8 straight ones, 4 upright where the sides meet). The pin goes through its record
//! first, as SolidCraft hands the body over (the two vertices a boolean left as one were two
//! there); scx has no such round trip, so the body is as the boolean leaves it.

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc_b11::{block, common, rel, shelled, sound, sphere, vol};

/// Pin #31739: the six cases' volumes by Simpson's rule over 200 000 slices, the pin's values.
#[test]
fn probe3_block_rounded_by_a_ball_shells_with_one_vertex_at_each_corner() {
    let cases = [
        (35.75, 1.1, 10073.181115),
        (35.75, 1.0, 9202.542833),
        (35.75, 1.2, 10934.874287),
        (35.5, 1.8, 15868.794726),
        (36.0, 0.4, 3802.484156),
        (36.0, 0.5, 4730.023749),
    ];
    let mut wrong = Vec::new();
    for (radius, wall, volume) in cases {
        let body = common(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &sphere([0.0, 0.0, 12.5], radius),
        );
        let skin = body.edges().count();
        let made = match shelled(&body, &[], wall) {
            Ok(m) => m,
            Err(e) => {
                wrong.push(format!("ball {radius}, wall {wall}: {e:?}"));
                continue;
            }
        };
        sound(&format!("ball {radius}, wall {wall}"), &made);
        let got = vol(&made);
        let edges = made.edges().count();
        if rel(got, volume) > 1e-8 || edges != skin + 36 {
            wrong.push(format!(
                "ball {radius}, wall {wall}: {edges} edges (want {}), {got} for {volume}",
                skin + 36
            ));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
