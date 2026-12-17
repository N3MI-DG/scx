// Written for solidcorex. Apache-2.0.
//! The pin's #34290 (T-6526) `a_concave_round_ending_on_a_rim_round_that_runs_into_the_end_face_
//! builds_up_to_the_ball_that_fits`: a concave round where a cylinder R 11 along x, about
//! (y, z) = (10.9, 13) from x = -50 to 50, stands out of a block's front face y = 3.5, the
//! cylinder's ends rounded R 3. The round's chain runs along the cylinder, then on along each
//! end's rim round (a torus) down to the end face x = -50 (and 50). The torus runs on into the
//! end face along its circle R 8; the round's rail on the torus meets that circle only where the
//! ball touching the end face touches the front face too, its centre at y = 3.5 - r, which
//! exists down to the circle's front-most point y = 10.9 - 8 = 2.9: up to r = 0.6.
//!
//! **Truth.** Rounds up to there build, each adding, along the cylinder's 94, the section area
//! `A(r)` between the front face, the cylinder and the ball, exactly; over each end's 3 along the
//! torus the faces' normals turn from 47.7 degrees apart to 90, so the section there is at least
//! `A(r)` and at most a right-angled valley's `(1 - pi / 4) r^2`. A round of 2 is past every
//! ball that fits: refused, the body unchanged.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::fmath::{acos, hypot, sin};

use crate::sc::{block, chain, cylinder, edge_at, edges_at, round, sound, union, vol};

/// The cylinder with its rims rounded 3, joined to the block.
fn body() -> scx_brep::Brep {
    let c = cylinder([-50.0, 10.9, 13.0], [1.0, 0.0, 0.0], 11.0, 100.0);
    let rims = [
        edge_at(&c, [-50.0, 10.9, 24.0]),
        edge_at(&c, [50.0, 10.9, 24.0]),
    ];
    let c = round(&c, &rims, 3.0).unwrap();
    union(&c, &block([-50.0, 3.5, 5.0], [100.0, 15.0, 19.0]))
}

/// The section between the front face, the cylinder and the ball of radius `r`.
fn area(r: f64) -> f64 {
    let (oy, oz, big) = (10.9, 13.0, 11.0);
    let sq = |x: f64| x * x;
    let (cy, cz) = (3.5 - r, oz + (sq(big + r) - sq(oy - (3.5 - r))).sqrt());
    let ez = oz + (big * big - sq(oy - 3.5)).sqrt();
    let d = hypot(cy - oy, cz - oz);
    let (ty, tz) = (oy + big * (cy - oy) / d, oz + big * (cz - oz) / d);
    let pts = [(cy, cz), (3.5, cz), (3.5, ez), (ty, tz)];
    let quad = 0.5
        * (0..4)
            .map(|i| {
                let ((x1, y1), (x2, y2)) = (pts[i], pts[(i + 1) % 4]);
                x1 * y2 - x2 * y1
            })
            .sum::<f64>()
            .abs();
    let angle = |u: (f64, f64), v: (f64, f64)| {
        acos((u.0 * v.0 + u.1 * v.1) / (hypot(u.0, u.1) * hypot(v.0, v.1)))
    };
    let ball = 0.5 * r * r * angle((3.5 - cy, 0.0), (ty - cy, tz - cz));
    let phi = angle((3.5 - oy, ez - oz), (ty - oy, tz - oz));
    quad - ball - 0.5 * big * big * (phi - sin(phi))
}

/// The round's chain: the cylinder's edge with the front face and each end's rim round's.
fn rail(b: &scx_brep::Brep) -> Vec<scx_brep::EdgeId> {
    let z = 13.0 + (121.0_f64 - 7.4 * 7.4).sqrt();
    chain(
        b,
        &edges_at(
            b,
            &[[0.0, 3.5, z], [-49.476, 3.5, 19.26], [49.476, 3.5, 19.26]],
        ),
    )
}

#[test]
fn a_concave_round_ending_on_a_rim_round_builds_up_to_the_ball_that_fits() {
    for r in [0.2, 0.45, 0.5, 0.55] {
        let b = body();
        let before = vol(&b);
        let made = round(&b, &rail(&b), r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&format!("r {r}"), &made);
        let added = vol(&made) - before;
        let (low, high) = (
            100.0 * area(r),
            94.0 * area(r) + 6.0 * (1.0 - PI / 4.0) * r * r,
        );
        assert!(
            low < added && added < high,
            "r {r}: {low} < {added} < {high}"
        );
    }
    let b = body();
    assert!(
        round(&b, &rail(&b), 2.0).is_err(),
        "a round of 2 fits no ball"
    );
}
