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

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, Size, WallFoot, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::Section;

use crate::sc::{block, common, edge_at, extrude_xy, mm, polygon, rel, union, vol};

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

/// The part's volume after the round of radius `r` cut under the wall's foot
/// ([`WallFoot::CutUnder`], row PF5612, t2's 1218zz91): the round's exact section is cut along
/// the whole edge, through the wall's material under the top as through the plate's. Over
/// z = 0 to 15 the part spans y = 0 to 30, so the section takes `40 y0(z)`; below the plate
/// (z from `15 - R` to 0) only the wall stands, behind its slanted side `y = 20 - (20 - tip) x
/// / 40`, and the section takes `20 (y0 - tip)+^2 / (20 - tip)` there (zero until the rolled
/// arc passes the tip's depth at z = 0, past `R = 17 + sqrt 60` at the 2 mm tip). Midpoint rule.
/// The part's volume, and what the section takes of the wall below the plate.
fn truth_cut_under(tip: f64, r: f64, keep: bool) -> (f64, f64) {
    let c = if keep && r > 15.0 {
        (30.0 * r - 225.0).sqrt()
    } else {
        r
    };
    let y0 = |z: f64| {
        let h = z - 15.0 + r;
        if h > 0.0 && h < r {
            (c - (r * r - h * h).sqrt()).max(0.0)
        } else {
            0.0
        }
    };
    let n = 400_000_u32;
    let dz = 15.0 / f64::from(n);
    let top: f64 = (0..n)
        .map(|i| 40.0 * y0((f64::from(i) + 0.5) * dz).min(30.0))
        .sum::<f64>()
        * dz;
    let low = (r - 15.0).max(0.0);
    let dl = low / f64::from(n);
    let under: f64 = (0..n)
        .map(|i| {
            let y = y0(-(f64::from(i) + 0.5) * dl);
            20.0 * scx_num::fmath::powi((y - tip).max(0.0), 2) / (20.0 - tip)
        })
        .sum::<f64>()
        * dl;
    let whole = 900.0 * (40.0 - tip) + 15.0 * 20.0 * (20.0 + tip);
    (whole - top - under, under)
}

/// PF5527 under [`WallFoot::CutUnder`] (row PF5612, t2's 1218zz91 table): at the 2 mm tip the
/// round of R 12 / 20 / 22 leaves 39563.893421 / 37789.486861 / 37436.894141 keeping the
/// front's bottom edge and 39563.893421 / 37408.436900 / 36750.886309 rolling past it; R 24.5
/// and 25 either side of `17 + sqrt 60`, where the rolled arc at z = 0 reaches the wall below
/// the plate (y = 2), are checked against the same section, the wall below the plate included.
/// One sound solid each, within 1e-7 relative, and a larger round takes off more.
#[test]
fn a_round_past_the_top_cut_under_the_walls_foot_takes_its_whole_section() {
    let table = [
        (12.0, 39_563.893_421, 39_563.893_421),
        (20.0, 37_789.486_861, 37_408.436_900),
        (22.0, 37_436.894_141, 36_750.886_309),
    ];
    for (r, keep, roll) in table {
        // t2's figures to their last place, less the midpoint rule's error at the arc's
        // vertical end (z = 15)
        assert!(
            (truth_cut_under(2.0, r, true).0 - keep).abs() < 2e-5,
            "R {r} keep"
        );
        assert!(
            (truth_cut_under(2.0, r, false).0 - roll).abs() < 2e-5,
            "R {r} roll"
        );
    }
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let mut last = f64::INFINITY;
        for r in [12.0, 20.0, 22.0, 24.5, 25.0] {
            let at = format!("R {r} {overflow:?} cut under");
            let body = plate(2.0);
            let ask = BlendAsk {
                edges: vec![edge_at(&body, [20.0, 0.0, 15.0])],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let opts = BlendOptions {
                edge_overflow: overflow,
                wall_foot: WallFoot::CutUnder,
                ..BlendOptions::default()
            };
            let out = with_proofs(Proofs::Sample, |cx| blend_with(&body, &[ask], &opts, cx))
                .unwrap_or_else(|e| panic!("{at}: {e}"))
                .done
                .body;
            let report = with_proofs(Proofs::Sample, |cx| {
                scx_check::check(&out, cx, scx_check::Scope::Full).unwrap()
            });
            assert!(
                report.is_clean() && report.class == scx_check::Class::Solid,
                "{at}: {report:?}"
            );
            let (want, below) = truth_cut_under(2.0, r, overflow == EdgeOverflow::KeepEdges);
            let v = vol(&out);
            assert!(rel(v, want) < 1e-7, "{at}: {v} vs {want}");
            assert!(v < last, "{at}: took off less than the smaller round");
            last = v;
            // the wall below the plate (760 in section over z -15 to 0), what the section
            // takes of it read on its own: nothing up to R 24.5, 0.000565 rolling past at 25
            let low = vol(&common(
                &out,
                &block([-1.0, -1.0, -16.0], [42.0, 32.0, 16.0]),
            ));
            let taken = 760.0 * 15.0 - low;
            assert!(
                (taken - below).abs() < 1e-7,
                "{at}: the wall below the plate lost {taken} against {below}"
            );
        }
    }
}
