// Written for solidcorex. Apache-2.0.
//! The pin's #30827 (#30822): rounding all 12 outer edges of a thin-walled hollow block with a
//! closed cavity keeps the cavity shell, and its exact volume, also when the block is 230 m from
//! the origin (the pin's `nest_shells` once classified the untouched cavity against the newly
//! closed outer shell and dropped it).
//!
//! Pin tests: solidcore-ops `tests/blend.rs`,
//! `rounding_all_outer_edges_of_hollow_block_far_from_origin_keeps_cavity`, and SolidCraft's
//! kernel `tests.rs`, `fillet_all_outer_edges_of_hollow_block_far_from_origin_keeps_cavity`.
//! Blocks 0.6 x 0.4 x 0.25 (wall 0.03, round 0.05) and 0.2 x 0.16 x 0.12 (wall 0.02, round 0.03)
//! at the origin and at `(100000, -200000, 50000)`, shelled closed (no face open), the 12 outer
//! edges rounded together. The pin: valid, 2 shells and 32 faces, one void region, volume
//! `box - (4 - pi) r^2 (sum of the edge lengths less 6 r) - (8 - 4 pi / 3) r^3 - cavity` within
//! 1e-6 relative; the kernel-level test also runs the 0.6 block under both fillet overflow
//! modes (a request of 12 edges rolls past whichever scx is asked, so one run covers both).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge passing through `q` to 1e-7 (each edge sampled, the nearest sample refined).
fn edge_through(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let n = 64;
            let h = interval.length() / f64::from(n);
            let d = |t: f64| (curve.point(t) - q).length();
            let best = (0..=n)
                .map(|i| interval.min() + h * f64::from(i))
                .min_by(|a, b| d(*a).total_cmp(&d(*b)))
                .unwrap();
            let (mut lo, mut hi) = (
                (best - h).max(interval.min()),
                (best + h).min(interval.max()),
            );
            for _ in 0..100 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if d(m1) < d(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            d(0.5 * (lo + hi)) < 1e-7
        })
        .unwrap_or_else(|| panic!("no edge through {q:?}"))
        .id()
}

#[test]
#[ignore = "PF5023 #30827 shell count 4 vs 2"]
fn probe3_rounding_all_outer_edges_of_hollow_block_far_from_origin_keeps_cavity() {
    let cases = [
        ("0.6x0.4x0.25", [0.6_f64, 0.4, 0.25], 0.03_f64, 0.05_f64),
        ("0.2x0.16x0.12", [0.2_f64, 0.16, 0.12], 0.02_f64, 0.03_f64),
    ];
    for (size_label, [lx, ly, lz], wall, r) in cases {
        let expected_outer = lx * ly * lz
            - (4.0 - PI) * r * r * ((lx - 2.0 * r) + (ly - 2.0 * r) + (lz - 2.0 * r))
            - (8.0 - 4.0 * PI / 3.0) * r * r * r;
        let expected_cavity = (lx - 2.0 * wall) * (ly - 2.0 * wall) * (lz - 2.0 * wall);
        let expected_vol = expected_outer - expected_cavity;
        for (place_label, origin) in [
            ("origin", [0.0_f64, 0.0, 0.0]),
            ("far-229m", [100_000.0_f64, -200_000.0, 50_000.0]),
        ] {
            let label = format!("{size_label} {place_label}");
            let [ox, oy, oz] = origin;
            let frame = Frame::new(Point3::new(ox, oy, oz), Vec3::Z, Vec3::X).unwrap();
            let block = made::block(&frame, [lx, ly, lz].map(mm), &Document::default())
                .unwrap()
                .body;
            let hollow = with_cx(|cx| shell(&block, &[], mm(-wall), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{label}: shell failed: {e:?}"))
                .body;
            assert_eq!(
                (hollow.shells().count(), hollow.faces().count()),
                (2, 12),
                "{label} shell"
            );
            let outer_edge_points = [
                [ox + 0.5 * lx, oy, oz],
                [ox + 0.5 * lx, oy, oz + lz],
                [ox + 0.5 * lx, oy + ly, oz],
                [ox + 0.5 * lx, oy + ly, oz + lz],
                [ox, oy + 0.5 * ly, oz],
                [ox, oy + 0.5 * ly, oz + lz],
                [ox + lx, oy + 0.5 * ly, oz],
                [ox + lx, oy + 0.5 * ly, oz + lz],
                [ox, oy, oz + 0.5 * lz],
                [ox, oy + ly, oz + 0.5 * lz],
                [ox + lx, oy, oz + 0.5 * lz],
                [ox + lx, oy + ly, oz + 0.5 * lz],
            ];
            let edges: Vec<EdgeId> = outer_edge_points
                .iter()
                .map(|&p| edge_through(&hollow, p))
                .collect();
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let made = with_cx(|cx| blend(&hollow, &[ask], cx))
                .unwrap_or_else(|e| panic!("{label}: blend failed: {e:?}"))
                .done
                .body;

            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert!(
                report.class == Class::Solid && report.list.is_empty(),
                "{label}: invalid: {report:?}"
            );
            assert_eq!(
                (made.shells().count(), made.faces().count()),
                (2, 32),
                "{label}: expected 2 shells and 32 faces"
            );
            let voids = made
                .regions()
                .filter(|reg| !reg.is_solid() && !reg.is_outside())
                .count();
            assert_eq!(voids, 1, "{label}: expected 1 void cavity region");
            let v = vol(&made);
            assert!(
                (v - expected_vol).abs() <= 1e-6 * expected_vol,
                "{label}: volume {v:.12} != expected {expected_vol:.12}"
            );
        }
    }
}
