// Written for solidcorex. Apache-2.0.
//! The top front edge of a plate whose top narrows to a wall's foot, rounded (rows PF5527 and
//! PF5528; SolidCraft's `tapering_plate` fixture): a plate 15 high whose top runs from 20 deep
//! at x = 0 to `tip` deep at x = 40, and a wall standing behind its slanted side from z = -15
//! to 30, which the plate's top meets in a concave edge. The round of the front edge (along x
//! at y = 0, z = 15) is wider than the top where the top narrows: its rail runs over the
//! wall's foot. The round is the round of the plate, kept at its radius, and stops on the
//! wall carried on down through the plate's top (`round_into_wall`): the wall stays whole. Past
//! R 15 the ball is taller than the front face too: it keeps the front's bottom edge
//! (`EdgeOverflow::KeepEdges`, the circle through it) or rolls past it (`RollPast`, tangent
//! to the front).
//!
//! Before PF5527 a round whose rail is off the top where its trace starts (from R 12 at the
//! 2 mm tip) was built by the crease trim or the kept edge as if the wall were not there, and
//! cut the wall: R 20 took off more than R 22.
//!
//! Truth: the section square to x is the same at every x. With the ball's centre at
//! `(c, 15 - R)` in (y, z), the plate left at height z starts at
//! `y0(z) = c - sqrt(R^2 - (z - 15 + R)^2)` where the ball's arc is over it (else 0); `c = R`
//! for a round within the front face or rolled past it, `c = sqrt(30 R - 225)` for one keeping
//! the front's bottom edge (the circle through (0, 0) tangent to the top). The plate's
//! horizontal section past `y0` is `20 ((20 - y0)+^2 - (tip - y0)+^2) / (20 - tip)` (its depth
//! runs linearly from 20 to `tip` along 40), integrated over z by the midpoint rule; the wall,
//! `20 (40 - tip)` in section, is whole over its 45 height.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::Section;

use crate::sc::{common, edge_at, extrude_xy, mm, polygon, rel, union, vol};

/// The plate's section along x, as SolidCraft's fixture draws it.
fn plate_outline(tip: f64) -> Vec<[f64; 2]> {
    if tip > 0.0 {
        vec![[0.0, 0.0], [40.0, 0.0], [40.0, tip], [0.0, 20.0]]
    } else {
        vec![[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]]
    }
}

/// The wall behind the plate's slanted side, from z = -15 to 30.
fn wall(tip: f64) -> Brep {
    let outline = [[40.0, tip], [0.0, 20.0], [0.0, 30.0], [40.0, 30.0]];
    extrude_xy(polygon(&outline), Vec::new(), -15.0, 30.0)
}

/// The plate and the wall joined (SolidCraft's `tapering_plate(tip, true)`).
fn plate(tip: f64) -> Brep {
    union(
        &extrude_xy(polygon(&plate_outline(tip)), Vec::new(), 0.0, 15.0),
        &wall(tip),
    )
}

/// The part's volume after the round of radius `r` (module docs), keeping the front's bottom
/// edge or rolling past it.
fn truth(tip: f64, r: f64, keep: bool) -> f64 {
    let c = if keep && r > 15.0 {
        (30.0 * r - 225.0).sqrt()
    } else {
        r
    };
    let n = 400_000_u32;
    let dz = 15.0 / f64::from(n);
    let mut sum = 0.0_f64;
    for i in 0..n {
        let z = (f64::from(i) + 0.5) * dz;
        let h = z - 15.0 + r;
        let y0 = if h > 0.0 {
            (c - (r * r - h * h).sqrt()).max(0.0)
        } else {
            0.0
        };
        let (a, b) = ((20.0 - y0).max(0.0), (tip - y0).max(0.0));
        sum += 20.0 * (a * a - b * b) / (20.0 - tip);
    }
    sum * dz + 900.0 * (40.0 - tip)
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The round of the top front edge at `r`, built, one sound solid, the wall whole, and the
/// part's volume within 1e-7 relative of [`truth`]; the volume.
fn rounded(tip: f64, r: f64, overflow: EdgeOverflow, proofs: Proofs) -> f64 {
    let at = format!("tip {tip} R {r} {overflow:?} {proofs:?}");
    let body = plate(tip);
    let ask = BlendAsk {
        edges: vec![edge_at(&body, [20.0, 0.0, 15.0])],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let out = with_proofs(proofs, |cx| blend_with(&body, &[ask], &opts, cx))
        .unwrap_or_else(|e| panic!("{at}: {e}"))
        .done
        .body;
    let report = with_proofs(proofs, |cx| {
        scx_check::check(&out, cx, scx_check::Scope::Full).unwrap()
    });
    assert!(
        report.is_clean() && report.class == scx_check::Class::Solid,
        "{at}: {report:?}"
    );
    let w = wall(tip);
    let (kept, whole) = (vol(&common(&out, &w)), vol(&w));
    assert!(rel(kept, whole) < 1e-9, "{at}: wall {kept} of {whole}");
    let (v, want) = (
        vol(&out),
        truth(tip, r, overflow == EdgeOverflow::KeepEdges),
    );
    assert!(rel(v, want) < 1e-7, "{at}: {v} vs {want}");
    v
}

/// PF5527: at the 2 mm tip every radius from 12 (where the rail is off the top at the edge's
/// middle) to 25 (either side of `17 + sqrt(60)`, where the rolled ball's arc meets the
/// bottom past the tip's 2 mm) keeps the wall whole and takes off the plate's section, in
/// both overflows and both proof modes; a larger round takes off more.
#[test]
fn a_round_past_the_top_onto_a_walls_foot_keeps_the_wall() {
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let mut last = f64::INFINITY;
            for r in [11.0, 12.0, 20.0, 22.0, 24.5, 25.0] {
                let v = rounded(2.0, r, overflow, proofs);
                assert!(v < last, "{overflow:?} {proofs:?}: R {r} took off less");
                last = v;
            }
        }
    }
}

/// PF5528: where the plate's top closes to a point at the wall (tip 0), R 16 keeps the front's
/// bottom edge or rolls past it, each as its truth.
#[test]
fn a_round_on_a_wedge_closing_at_a_walls_foot_keeps_the_wall() {
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            rounded(0.0, 16.0, overflow, proofs);
        }
    }
}
