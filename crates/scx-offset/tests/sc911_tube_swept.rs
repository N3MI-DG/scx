// Written for solidcorex. Apache-2.0.
//! SolidCraft `engine/src/cmd/features.rs::a_tube_saved_with_the_old_auto_turn_keeps_its_swept_corners`
//! (sc-911 G35 [127], row PF4761): a 100 x 100 x 50 square tube with 10 mm walls, its top rim
//! rounded 5 with `TurnChoice::Auto` (SolidCraft's saved `swept`: swept at the four inside
//! corners, mitred at the outside ones), its bottom rim rounded 5 mitred. The outer and inner
//! rounds of a wall share one cylinder and take the wall's top whole between the inside
//! corners; at each inside corner a small piece of the top is left, between the outer rounds'
//! rails and the torus's arc. The top is parted into those four pieces (`Insert::part` on
//! every piece, not only the first).
//!
//! **Truth.** The mitred rims take `(1 - pi/4) r^2` per unit of each rim (outer 400, inner
//! 320). At an inside corner the mitre takes, over the height `t` in `[0, r]` above the
//! round's axis, the square of side `r - sqrt(r^2 - t^2)` beside the corner's upright edge,
//! `int (r - sqrt(r^2 - t^2))^2 dt = r^3 (5/3 - pi/2)`; the swept turn takes the quarter disc
//! of that radius, `pi/4` of it. So each swept inside corner leaves `r^3 (5/3 - pi/2)
//! (1 - pi/4)` more than the mitre. The pin builds the top 4 tori, 8 cylinders, 13 planes
//! (8 walls, the floor, 4 corner pieces), valid, at 176147.453916660.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::Brep;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc_b11::{block, chain, cut, edges_at, mm, vol, with_cx};

fn kinds(b: &Brep) -> BTreeMap<&'static str, usize> {
    let mut m = BTreeMap::new();
    for f in b.faces() {
        let k = match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Torus(_) => "torus",
            _ => "other",
        };
        *m.entry(k).or_default() += 1;
    }
    m
}

/// The tube `[0, x] x [0, y] x [0, h]` less `[w, x - w] x [w, y - w]`.
fn tube(x: f64, y: f64, h: f64, w: f64) -> Brep {
    cut(
        &block([0.0; 3], [x, y, h]),
        &block([w, w, -5.0], [x - 2.0 * w, y - 2.0 * w, h + 10.0]),
    )
}

/// The rim at height `z` of [`tube`]`(x, y, _, w)`, its 8 edges rounded `r` with `turn`.
fn rim(b: &Brep, [x, y]: [f64; 2], w: f64, z: f64, r: f64, turn: TurnChoice) -> Brep {
    let (mx, my) = (x / 2.0, y / 2.0);
    let picks = [
        [mx, 0.0, z],
        [mx, y, z],
        [0.0, my, z],
        [x, my, z],
        [mx, w, z],
        [mx, y - w, z],
        [w, my, z],
        [x - w, my, z],
    ];
    let edges = chain(b, &edges_at(b, &picks));
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx))
        .unwrap_or_else(|e| panic!("{z} {turn:?}: {e:?}"))
        .done
        .body
}

fn clean(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(report.is_clean(), "{what}: {report:?}");
}

fn near(v: f64, want: f64, what: &str) {
    assert!((v - want).abs() < 1e-9 * want, "{what}: {v} against {want}");
}

/// What each swept inside corner keeps over the mitre, at radius `r`.
fn swept_gain(r: f64) -> f64 {
    r * r * r * (5.0 / 3.0 - PI / 2.0) * (1.0 - PI / 4.0)
}

/// [127]: the top rim swept at the inside corners is Full-clean, 4 tori with the top's four
/// corner pieces (the pin's 13 planes), at the closed form; the bottom rim mitred on it too.
/// scx keeps the outer and inner rounds of a wall as two faces under the swept top, as the
/// pin (8 cylinders); the mitred bottom's rounds of one wall are one face each (row
/// `PF4667`), so the whole is 12 cylinders where the pin and SolidCraft's test have 16.
#[test]
fn a_tubes_swept_top_rim_and_mitred_bottom_rim_are_full_clean() {
    let (r, a) = (5.0, 25.0 * (1.0 - PI / 4.0));
    let t = tube(100.0, 100.0, 50.0, 10.0);
    let top = rim(&t, [100.0; 2], 10.0, 50.0, r, TurnChoice::Auto);
    clean(&top, "top");
    let want_top = 50.0 * (100.0 * 100.0 - 80.0 * 80.0) - a * 720.0 + 4.0 * swept_gain(r);
    near(vol(&top), want_top, "top");
    let k = kinds(&top);
    assert_eq!(
        (k.get("torus"), k.get("cylinder"), k.get("plane")),
        (Some(&4), Some(&8), Some(&13)),
        "top {k:?}"
    );
    let both = rim(&top, [100.0; 2], 10.0, 0.0, r, TurnChoice::Mitre);
    clean(&both, "both");
    near(vol(&both), want_top - a * 720.0, "both");
    let k = kinds(&both);
    assert_eq!(
        (k.get("torus"), k.get("cylinder"), k.get("plane")),
        (Some(&4), Some(&12), Some(&12)),
        "both {k:?}"
    );
}

/// SolidCraft's `rim_rounds_mitre_at_inside_and_outside_corners_by_default` swept tube (row
/// `PF4667`'s test, its `swept` part): a 100 x 60 x 30 tube with 2 mm walls, its top rim
/// rounded 1 under `Auto`: the wall's top taken whole again, 4 tori at the inside corners.
#[test]
fn a_thin_tubes_swept_top_rim_is_full_clean() {
    let r = 1.0;
    let t = tube(100.0, 60.0, 30.0, 2.0);
    let top = rim(&t, [100.0, 60.0], 2.0, 30.0, r, TurnChoice::Auto);
    clean(&top, "top");
    let rims = 320.0 + 2.0 * (96.0 + 56.0);
    let want = 30.0 * (6000.0 - 96.0 * 56.0) - (1.0 - PI / 4.0) * rims + 4.0 * swept_gain(r);
    near(vol(&top), want, "top");
    assert_eq!(kinds(&top).get("torus"), Some(&4), "{:?}", kinds(&top));
}
