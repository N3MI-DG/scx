// Written for solidcorex. Apache-2.0.
//! A round on one inner helix edge of a screw blade past the size at which the rounds of both
//! inner edges meet (row PF5463, a SolidCraft user's design): an ellipse (semi-axes 10 along
//! y and 5 along x) swept 10 mm up Z with a 270 degree twist, bored by an r 6 cylinder about
//! Z placed as SolidCraft places it (seam at 35.13 degrees), which leaves two congruent
//! blades. Each blade's inner edges A and B are helices of radius 6 where the bore meets the
//! helicoid flanks.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The ellipse about the origin, major semi-axis 10 along y, minor 5, in two halves meeting
/// at the major tips.
fn profile() -> Region {
    let doc = Document::default();
    let (top, bottom) = (Point2::new(0.0, 10.0), Point2::new(0.0, -10.0));
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(
            Point2::new(0.0, 0.0),
            Vec2::new(0.0, 10.0),
            0.5,
            [from, to],
            Sense::Forward,
        )
    };
    Region::new(
        vec![half(top, bottom), half(bottom, top)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap()
}

/// The two blades: the ellipse swept 10 up Z turning 270 degrees, less the r 6 bore from
/// `z = 0` up 20 (SolidCraft's cylinder, its seam 0.6131 rad, 35.13 degrees, round from x).
fn blades() -> Brep {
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
    let frame = PathFrame::Shaped(Shape {
        twist: 270.0_f64.to_radians(),
        ..Shape::PLAIN
    });
    let swept = sweep(
        &profile(),
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let seam = 0.6131_f64;
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .unwrap();
    let bore = cylinder(
        &at,
        Length::from_mm(6.0),
        Length::from_mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| {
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

/// The edges passing within 1e-6 of `at`.
fn edges_at(b: &Brep, at: Point3) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let near = |t: f64| (curve.point(t) - at).length();
            let (mut lo, mut hi) = (interval.min(), interval.max());
            let n = 4096;
            let (mut best, mut bt) = (f64::INFINITY, lo);
            for i in 0..=n {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(n);
                if near(t) < best {
                    (best, bt) = (near(t), t);
                }
            }
            let step = (hi - lo) / f64::from(n);
            (lo, hi) = (
                (bt - step).max(interval.min()),
                (bt + step).min(interval.max()),
            );
            for _ in 0..80 {
                let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if near(a) < near(c) {
                    hi = c;
                } else {
                    lo = a;
                }
            }
            near(0.5 * (lo + hi)) < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        blend_with(b, &asks, &BlendOptions::default(), cx)
            .map(|d| d.done.body)
            .map_err(|e| format!("{} {e}", e.name()))
    })
}

/// The check run after each feature ([`Scope::Feature`], as SolidCraft runs it): the full
/// scope cannot decide the face pairs on the helicoid (a procedural screw sweep: its crossings
/// are refused, `SsiRefused`), and takes minutes reading them.
fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Feature)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

/// One blade's volume, `10` times its slice's area (the blade is carried to itself by the
/// screw, 27 degrees per mm up Z): `integral of rho span(rho)` over `6 <= rho <= 10`.
const BLADE: f64 = 272.622_873_486;

/// The angle (degrees) at which inner edge A of the blade at `+y` leaves the cap at z 0: the
/// bore `rho = 6` meets the ellipse `x^2/25 + y^2/100 = 1` where `y^2 = 44/3`.
const A0: f64 = 39.664_035;

/// Every edge along the inner helix of radius 6 that starts at angle `deg0` (degrees) at
/// z 0 and turns 27 degrees per mm up Z: the whole chain, as SolidCraft asks it (the bore's
/// seam cuts it in two).
fn helix_edges(b: &Brep, deg0: f64) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = Vec::new();
    for i in 0..40 {
        let z = 0.125 + 0.25 * f64::from(i);
        let a = (deg0 + 27.0 * z).to_radians();
        for e in edges_at(b, Point3::new(6.0 * fmath::cos(a), 6.0 * fmath::sin(a), z)) {
            if !out.contains(&e) {
                out.push(e);
            }
        }
    }
    out
}

/// The blade at `-y` at z 0 (SolidCraft's "Body1 (1)"), its inner edge A' (A turned half a
/// turn about Z, the bore's seam cutting it at z 6.499) rounded r 1.15 on its own (row
/// PF5463). Past r* = 1.144767, where the balls of A' and B' meet at the middle of the bore
/// and rounds of both edges together overlap, one edge's round still fits: its ball touches
/// the bore 90.2 degrees on from A' (B' lies 100.7 degrees on), the round's section stays
/// inside the blade, and its rails reach B' only at r 2.412371 (the bore rail at B', the
/// helicoid rail at the major tip). It builds at the truth, the blade less 10 times the area
/// the round takes from a z slice: the slice of the pipe of radius r about the centres' helix
/// (radius 6 + r, the ball touching the helicoid at the nearest point to its centre), between
/// the bore at A' and the ellipse, 2.128625 mm^2 here, read by a 16000-sided polygon and
/// Richardson's step, checked clean as after a feature (the same reading gives r 1 at 256.1687436, the user case's 256.168741
/// within its own 3e-6). The pin refuses from r 0.5 on this blade (SMLib).
#[test]
fn one_inner_edge_rounds_past_where_both_meet() {
    let both = blades();
    let doc = Document::default();
    let part = both
        .lumps()
        .map(|l| both.part(&[l], &doc).unwrap().0)
        .find(|p| !helix_edges(p, A0 + 180.0).is_empty())
        .unwrap();
    let whole = vol(&part);
    assert!((whole - BLADE).abs() <= 1e-6, "{whole}");
    let edges = helix_edges(&part, A0 + 180.0);
    assert_eq!(edges.len(), 2);
    let done = round(&part, edges, 1.15).unwrap();
    let got = vol(&done);
    let want = 251.336_625_6;
    assert!((got - want).abs() <= 1e-6, "{got} against {want}");
    clean(&done);
}
