// Written for solidcorex. Apache-2.0.
//! Pin #31415 (#31041, row PF4327): the two-arc bottom loop of a smooth three-section loft
//! through overlapping two-circle outlines chamfers and rounds at every size across both
//! concave corners where the arcs meet: direct mitres, narrow bevel-gap patches and wide
//! ones. The pin's `issue_31041_chamfer_loft_bottom_loop_concave_corners`, its bounds kept:
//! each result is one sound solid, its removed volume within the leading-order closed form's
//! band, and the volume falls as the size grows. Ignored until row `PF4342` builds these
//! corners: scx refuses them (a chamfer's `Corner { kind: Turn }`, a round's setback
//! `Turn(Mitre)` not planar).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::Brep;
use scx_make::loft::{Loft, Section, loft};
use scx_num::fmath;
use scx_planar::Segment;

use crate::sc::{arc, chamfer, edges_at, frame, round, sound, with_cx};

/// Where the two circles of the outline cross, at scale 1: x and the angles from each
/// circle's centre (the big one's about the origin, the small one's about (4, 0)).
fn crossing() -> (f64, f64, f64) {
    let x = 112.25 / 8.0;
    let y = (20.5_f64 * 20.5 - x * x).sqrt();
    (x, fmath::atan2(y, x), fmath::atan2(y, x - 4.0))
}

/// The outline at scale `s`: the big circle's arc of radius 20.5 about the origin outside
/// the small one's, and the small circle's arc of radius 18 about (4, 0) outside the big one.
fn outline(s: f64) -> Vec<Segment> {
    let (_, big, small) = crossing();
    vec![
        arc([0.0, 0.0], 20.5 * s, big, TAU - 2.0 * big),
        arc([4.0 * s, 0.0], 18.0 * s, -small, 2.0 * small),
    ]
}

/// The pin's band: the loft through the outline at scales 0.985, 1 and 0.975 at heights 0,
/// 3.2 and 7.
fn band() -> Brep {
    let s: Vec<Section> = [(0.985, 0.0), (1.0, 3.2), (0.975, 7.0)]
        .into_iter()
        .map(|(s, z)| {
            Section::new(
                frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                outline(s),
            )
        })
        .collect();
    with_cx(|cx| loft(&s, &Loft::new(), cx).unwrap().body)
}

/// A volume good to a part in 10^9 (the loft's walls are splines).
fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value
}

const S0: f64 = 0.985;

/// The bottom loop's two arcs, picked at their far sides.
fn bottom(b: &Brep) -> Vec<scx_brep::EdgeId> {
    edges_at(b, &[[-20.5 * S0, 0.0, 0.0], [22.0 * S0, 0.0, 0.0]])
}

/// The bottom loop's length at z = 0.
fn perimeter() -> f64 {
    let (_, big, small) = crossing();
    20.5 * S0 * (TAU - 2.0 * big) + 18.0 * S0 * (2.0 * small)
}

/// The pin's chamfers: the removed volume within 15% of the leading-order equal chamfer's
/// `d²/2` along the loop (the wall meets the base at about 102 degrees, sin 0.98).
#[test]
#[ignore = "PF4342: a concave corner on a loft's bottom loop refuses (Turn)"]
fn the_bottom_loop_of_a_two_circle_loft_chamfers_at_every_size() {
    let body = band();
    sound("band", &body);
    let base = volume(&body);
    let edges = bottom(&body);
    assert_eq!(edges.len(), 2);
    let mut last: Option<f64> = None;
    for d in [
        0.01, 0.02, 0.03, 0.05, 0.08, 0.09, 0.1, 0.12, 0.15, 0.17, 0.18, 0.2, 0.25, 0.35,
    ] {
        let c = chamfer(&body, &edges, d).unwrap_or_else(|e| panic!("chamfer {d}: {e:?}"));
        sound(&format!("chamfer {d}"), &c);
        let v = volume(&c);
        let removed = base - v;
        let approx = 0.5 * d * d * perimeter();
        assert!(
            removed > 0.85 * approx && removed < 1.15 * approx,
            "chamfer {d}: removed {removed} against {approx}"
        );
        if let Some(prev) = last {
            assert!(v < prev, "chamfer {d}: {v} not below {prev}");
        }
        last = Some(v);
    }
}

/// The pin's rounds: the removed volume within 20% of the leading-order round's
/// `r² (cot(α/2) - (π - α)/2)` along the loop, `α` the wall's angle to the base,
/// `π/2 + atan 0.192` (the wall's flare at z = 0).
#[test]
#[ignore = "PF4342: a concave corner on a loft's bottom loop refuses (Turn)"]
fn the_bottom_loop_of_a_two_circle_loft_rounds_at_every_size() {
    let body = band();
    let base = volume(&body);
    let edges = bottom(&body);
    let alpha = FRAC_PI_2 + fmath::atan(0.192);
    let per = 1.0 / fmath::tan(0.5 * alpha) - 0.5 * (PI - alpha);
    let mut last: Option<f64> = None;
    for r in [0.05, 0.1, 0.2, 0.35] {
        let c = round(&body, &edges, r).unwrap_or_else(|e| panic!("round {r}: {e:?}"));
        sound(&format!("round {r}"), &c);
        let v = volume(&c);
        let removed = base - v;
        let approx = r * r * per * perimeter();
        assert!(
            removed > 0.8 * approx && removed < 1.2 * approx,
            "round {r}: removed {removed} against {approx}"
        );
        if let Some(prev) = last {
            assert!(v < prev, "round {r}: {v} not below {prev}");
        }
        last = Some(v);
    }
}
