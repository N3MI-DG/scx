// Written for solidcorex. Apache-2.0.
//! The pin's #31341 (#31043): a round on a shallow concave (valley) crease builds at every
//! radius above the too-small limit, whether the end-cap altitude of its triangle falls inside
//! the sliver-deletion band or the edge-split band of the pin's stitch.
//!
//! Pin test: solidcore-ops `tests/blend.rs`,
//! `issue_31043_shallow_valley_crease_round_across_sliver_and_split_band`. The pin runs it with
//! every upstream fix on and with none; scx has no fix switches, so each case runs once.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::InsertError;
use scx_blend::TurnChoice;
use scx_brep::Document;
use scx_brep::{Brep, EdgeId};
use scx_num::cert::Proofs;
use scx_planar::{Region, Segment};

use crate::probe3_a2_support::{edge_through, extruded, full_valid, p2, round_with, vol_to};

/// The prism of the polygon `pts` (z from 0 to `depth`) and its vertical edge at `corner`.
fn prism(pts: &[[f64; 2]], corner: [f64; 2], depth: f64) -> (Brep, EdgeId) {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, Vec::new(), Document::default().resolution()).unwrap();
    let body = extruded(&region, depth);
    let edge = edge_through(&body, [corner[0], corner[1], 0.5 * depth]);
    (body, edge)
}

/// The pin's `check_round`: the body rounded, valid, its volume change that of a circular fillet
/// of radius `r` on a crease turning by `a`, `sign * depth * r^2 * (tan(a / 2) - a / 2)`,
/// within `1e-3` of it relative (and 1e-9 absolute).
fn check_round(
    label: &str,
    pts: &[[f64; 2]],
    corner: [f64; 2],
    depth: f64,
    r: f64,
    a: f64,
    sign: f64,
) {
    let (body, edge) = prism(pts, corner, depth);
    let before = vol_to(&body, 1e-13);
    let made = round_with(&body, &[edge], r, Proofs::Prove, TurnChoice::default())
        .unwrap_or_else(|e| panic!("{label} r={r} failed: {e:?}"));
    full_valid(&format!("{label} r={r}"), &made);
    let dv = vol_to(&made, 1e-13) - before;
    let expected = sign * depth * r * r * (::scx_num::fmath::tan(a / 2.0) - a / 2.0);
    assert!(
        (dv - expected).abs() <= expected.abs() * 1e-3 + 1e-9,
        "{label} r={r}: dv={dv:+.6e} vs expected={expected:+.6e}"
    );
}

#[test]
fn probe3_shallow_valley_crease_round_across_sliver_and_split_band() {
    let a_issue = ::scx_num::fmath::atan(2.0 / 9.1) - ::scx_num::fmath::atan(2.0 / 9.9);
    let valley = [
        [0.0, 10.0],
        [9.1, 8.0],
        [19.0, 6.0],
        [19.0, 0.0],
        [0.0, 0.0],
    ];
    let ridge = [
        [0.0, 10.0],
        [9.9, 8.0],
        [19.0, 6.0],
        [19.0, 0.0],
        [0.0, 0.0],
    ];

    // Below the geometric sagitta cutoff (s < 1e-5) the round is refused as too small.
    let (body, edge) = prism(&valley, [9.1, 8.0], 2.6);
    let small = round_with(&body, &[edge], 0.25, Proofs::Prove, TurnChoice::default());
    assert!(
        matches!(small, Err(InsertError::TooSmall { .. })),
        "r=0.25: expected too small, got {small:?}"
    );

    // Issue #31043: every radius above the limit through 3.0 builds cleanly.
    for r in [0.28, 0.5, 1.0, 2.0, 2.2, 2.3, 3.0] {
        check_round("0.974deg valley", &valley, [9.1, 8.0], 2.6, r, a_issue, 1.0);
    }

    // Control: the convex ridge of the same 0.974deg turn angle removes the same volume.
    for r in [0.5, 2.0] {
        check_round("0.974deg ridge", &ridge, [9.9, 8.0], 2.6, r, a_issue, -1.0);
    }

    // General shallow valleys across the full sliver-deletion and edge-split sagitta band.
    for deg in [0.6_f64, 1.5, 3.0] {
        let ang = deg.to_radians();
        let dip = 10.0 * ::scx_num::fmath::tan(ang / 2.0);
        let pts = [
            [0.0, 10.0],
            [10.0, 10.0 - dip],
            [20.0, 10.0],
            [20.0, 0.0],
            [0.0, 0.0],
        ];
        let reach = 1.0 / ::scx_num::fmath::cos(ang / 2.0) - 1.0;
        for s in [1.05e-5, 2.0e-5, 3.0e-5, 4.0e-5, 6.0e-5] {
            let r = s / reach;
            check_round(
                &format!("{deg}deg s={s:.1e}"),
                &pts,
                [10.0, 10.0 - dip],
                5.0,
                r,
                ang,
                1.0,
            );
        }
    }
}
