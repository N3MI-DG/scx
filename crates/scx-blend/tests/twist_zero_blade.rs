// Written for solidcorex. Apache-2.0.
//! Rounds on the straight inner edges of an untwisted elliptic blade (row PF5467, the twist-0
//! control of a SolidCraft user's screw blade): an ellipse (semi-axes 5 along x and 10 along
//! y, as four rational quarters from the major tip (0, 10)) swept 10 mm up Z, bored by an r 6
//! cylinder about Z, which leaves two blades. The +y blade has two straight edges between the
//! bore and the elliptic wall, at (+-4.6188, 3.8297), mirror images of each other in x = 0,
//! so a round of either builds the same volume, under either proofs mode.
//!
//! SolidCraft hands scx this blade with its elliptic wall as one closed net across the major
//! tip, a face whose box runs below the net's seam; there the sampled ray fire missed the
//! wall and the band-cut check refused the r 1 round on one edge as too large. That reading
//! is `scx-surface`'s `a_ray_leaves_an_elliptic_wall_near_its_seam`; the blade here, built
//! from scx's own makers, holds the volumes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The ellipse about the origin, semi-axes 5 along x and 10 along y, as four rational
/// quadratic quarters counter-clockwise from the major tip (0, 10): the conics a SolidCraft
/// sketch ellipse hands on.
fn profile() -> Region {
    let doc = Document::default();
    let ends = [
        Point2::new(0.0, 10.0),
        Point2::new(-5.0, 0.0),
        Point2::new(0.0, -10.0),
        Point2::new(5.0, 0.0),
    ];
    let pieces = (0..4)
        .map(|i| {
            let (a, b) = (ends[i], ends[(i + 1) % 4]);
            // the apex at the corner of the axes' box between the ends
            let apex = if a.x == 0.0 {
                Point2::new(b.x, a.y)
            } else {
                Point2::new(a.x, b.y)
            };
            Segment::rational(a, apex, b, FRAC_1_SQRT_2).unwrap()
        })
        .collect();
    Region::new(pieces, Vec::new(), doc.resolution()).unwrap()
}

/// The two blades: the profile swept 10 up Z, less the r 6 bore.
fn blades(proofs: Proofs) -> Brep {
    let doc = Document::default();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::new(0.0, 0.0, 0.0),
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape::PLAIN);
    let swept = with_cx(proofs, |cx| {
        sweep(&profile(), &plane, &path, &frame, cx).unwrap().body
    });
    let at = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let bore = with_cx(proofs, |cx| {
        cylinder(&at, Length::from_mm(6.0), Length::from_mm(20.0), cx)
            .unwrap()
            .body
    });
    with_cx(proofs, |cx| {
        boolean(&swept, &bore, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The straight edges up Z through (x, y).
fn edges_at(b: &Brep, x: f64, y: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.max()].iter().all(|&t| {
                let p = curve.point(t);
                (p.x - x).abs() < 1e-6 && (p.y - y).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        blend_with(b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("r {r} {proofs:?}: {e}"))
            .done
            .body
    })
}

/// Where each straight edge meets the bore: x^2 / 25 + y^2 / 100 = 1 with x^2 + y^2 = 36.
const X: f64 = 4.618_802_154;
const Y: f64 = 3.829_708_431;

/// One blade's volume: the user case's `V0`.
const BLADE: f64 = 272.622_873_5;

/// A round of radius r on either straight edge of the +y blade, under Sample and Prove,
/// leaves the blade at the closed form: `V0` less 10 x the area the round takes from a
/// z-slice, the ball on the bore's outside (centre 6 + r from the axis) and r inside the
/// ellipse (the drop folder's expect.py, and again by a separate slice integration:
/// 267.712069 at r 0.5, 256.238448 at r 1; the pin builds both, 256.238447). Within 1e-5:
/// the round's band is about 20 mm^2 and its surface lies within the resolution of the
/// true cylinder, and the closed forms agree to 1e-6.
#[test]
fn both_straight_edges_round_to_the_closed_form() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let b = blades(proofs);
        let whole = vol(&b);
        assert!((whole - 2.0 * BLADE).abs() < 1e-5, "{whole}");
        for x in [X, -X] {
            let edges = edges_at(&b, x, Y);
            assert_eq!(edges.len(), 1, "x {x}");
            for (r, truth) in [(0.5, 267.712_069), (1.0, 256.238_448)] {
                let done = round(&b, edges.clone(), r, proofs);
                let blade = vol(&done) - whole + BLADE;
                assert!(
                    (blade - truth).abs() < 1e-5,
                    "x {x} r {r} {proofs:?}: {blade} against {truth}"
                );
                let class = with_cx(proofs, |cx| {
                    scx_check::check(&done, cx, Scope::Full).unwrap().class
                });
                assert_eq!(class, Class::Solid, "x {x} r {r} {proofs:?}");
            }
        }
    }
}
