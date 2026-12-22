// Written for solidcorex. Apache-2.0.
//! A torus less a box through its tube (row `PF5935`, case lab `torus_box_corner`): the box's
//! upright edges and the curves its faces cut on the torus, rounded.

#![allow(clippy::unwrap_used)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;

use crate::sc::{block, cut, edges_at, frame, mm, vol, with_cx};

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The torus (major 20, minor 5, about z) less the 32 x 32 box about its axis.
fn body() -> Brep {
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(20.0),
            mm(5.0),
            cx,
        )
        .unwrap()
        .body
    });
    cut(&torus, &block([-16.0, -16.0, -10.0], [32.0, 32.0, 20.0]))
}

/// A point on each of the four cut curves meeting at the box's upright edge at `(-16, 16)`
/// (`x` or `y` at 16, the other at 13.5, on the tube), and on that edge (`z` 0).
fn picks() -> Vec<[f64; 3]> {
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    vec![
        [-16.0, 16.0, 0.0],
        [-16.0, a, -z],
        [-a, 16.0, -z],
        [-16.0, a, z],
        [-a, 16.0, z],
    ]
}

/// The rounded corner at `(-16, 16)`, Sample, against the pin's (040be9a512's repro of one
/// corner, SolidCraft's): the concave N x N fill there takes the net rounds' sections, each
/// two rational arcs with a weight-derivative jump at the join, and before row `PF5935` its
/// homogeneous blend carried that jump into the patch as a crease (`Flaw::Crease` across
/// `v = 0.5`). Now Full-check clean, a solid of 12 faces, the volume the pin's within 1e-4.
fn corner(r: f64, pin: f64) {
    let b = body();
    let edges = edges_at(&b, &picks());
    let done = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(
            &b,
            &[scx_blend::BlendAsk {
                edges: edges.clone(),
                size: scx_blend::Size::Radius(mm(r)),
                section: scx_surface::blend::Section::Circle,
            }],
            &scx_blend::BlendOptions::default(),
            cx,
        )
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    assert_eq!(body.faces().count(), 12);
    // rounding a concave corner takes material away: below the unrounded body's volume
    let v = vol(&body);
    assert!(v < vol(&b), "{v}");
    assert!((v - pin).abs() < 1e-4 * pin, "{v} against the pin's {pin}");
}

#[test]
fn a_torus_box_corner_rounded_half_has_no_crease() {
    corner(0.5, 7_583.869_055);
}

#[test]
fn a_torus_box_corner_rounded_one_has_no_crease() {
    corner(1.0, 7_566.045_733);
}

/// A point on each of the sixteen cut curves, and one on each of the four upright edges.
fn every_pick() -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    let (mut curves, mut uprights) = (Vec::new(), Vec::new());
    for s in [-1.0, 1.0] {
        for t in [-1.0, 1.0] {
            uprights.push([16.0 * s, 16.0 * t, 0.0]);
            for sz in [-1.0, 1.0] {
                curves.push([16.0 * s, a * t, z * sz]);
                curves.push([a * t, 16.0 * s, z * sz]);
            }
        }
    }
    (curves, uprights)
}

/// Every cut curve rounded `r` and every upright edge `k` in one blend, against the rolling
/// ball's volume `truth`: row `PF6158`. The ball of `r` inside the torus rolls along the flat
/// walls and round the upright rounds' cylinders, its centre on the torus of tube `5 - r` and
/// `r` off the walls (at a corner on the cylinder of radius `k + r` about the upright round's
/// axis); the volume is `2 z dx^dy` integrated over the torus outside its contact and over
/// the band of arcs between its two contacts (Gauss-Legendre, 24 to 96 points agreeing to
/// 1e-9). The corner's face before that row cut the upright round at a constant height,
/// 1.2 mm3 above the ball's at `r` 1.
fn every_edge(proofs: Proofs, r: f64, k: f64, truth: f64) {
    let b = body();
    let (curves, uprights) = every_pick();
    let ask = |pts: &[[f64; 3]], size: f64| scx_blend::BlendAsk {
        edges: edges_at(&b, pts),
        size: scx_blend::Size::Radius(mm(size)),
        section: scx_surface::blend::Section::Circle,
    };
    let asks = [ask(&curves, r), ask(&uprights, k)];
    assert_eq!((asks[0].edges.len(), asks[1].edges.len()), (16, 4));
    let done = with_proofs(proofs, |cx| {
        scx_blend::blend_with(&b, &asks, &scx_blend::BlendOptions::default(), cx)
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    let v = vol(&body);
    assert!(
        (v - truth).abs() < 1e-8 * truth,
        "{v} against the ball's {truth}, {} faces",
        body.faces().count()
    );
}

/// The pin gives 7545.050634 (case lab point `corner_1`).
#[test]
fn every_edge_of_a_torus_box_rounded_one_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 1.0, 1.0, 7_545.050_625_303);
}

/// The pin gives 7579.967353 (case lab point `corner_half`).
#[test]
fn every_edge_of_a_torus_box_rounded_half_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 0.5, 0.5, 7_579.967_341_953);
}

/// The proving mode builds the same body.
#[test]
fn every_edge_of_a_torus_box_rounded_one_is_the_rolling_ball_s_proving() {
    every_edge(Proofs::Prove, 1.0, 1.0, 7_545.050_625_303);
}

/// The upright rounds larger and smaller than the curves': the ball rolls round them all the
/// same (a concave round of any radius has room for it).
#[test]
fn every_edge_of_a_torus_box_rounded_one_with_other_uprights_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 1.0, 1.5, 7_556.378_010_283);
    every_edge(Proofs::Sample, 1.0, 0.5, 7_538.419_563_902);
}
/// All sixteen cut curves rounded 0.5, Sample (case lab `torus_box_corner` point `curves`):
/// before row `PF5935` the mitre at `(-16, 16, -3.37)` was refused as untraced, its rib's end
/// on the shared row `2.3e-15` short of it where the mirror-image corners' reach it. Now
/// Full-check clean, a solid of 15 faces, the volume the pin's (7578.000837) within 1e-6 and
/// the rolling ball's (7578.02, integrated) within 1e-5.
#[test]
fn a_torus_box_with_all_cut_curves_rounded_builds() {
    let b = body();
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    let mut pts = Vec::new();
    for s in [-1.0, 1.0] {
        for sz in [-1.0, 1.0] {
            for t in [-a, a] {
                pts.push([16.0 * s, t, z * sz]);
                pts.push([t, 16.0 * s, z * sz]);
            }
        }
    }
    let edges = edges_at(&b, &pts);
    assert_eq!(edges.len(), 16);
    let done = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(
            &b,
            &[scx_blend::BlendAsk {
                edges,
                size: scx_blend::Size::Radius(mm(0.5)),
                section: scx_surface::blend::Section::Circle,
            }],
            &scx_blend::BlendOptions::default(),
            cx,
        )
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    assert_eq!(body.faces().count(), 15);
    let (v, pin) = (vol(&body), 7_578.000_837);
    assert!((v - pin).abs() < 1e-6 * pin, "{v} against the pin's {pin}");
}
