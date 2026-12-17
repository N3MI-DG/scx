// Written for solidcorex. Apache-2.0.
//! SolidCraft's `two_spline_edges_cut_short_by_a_wide_notch_are_rounded` (the pin's #32904, for
//! SolidCraft #32866), restated on scx's makers, boolean and blend: a plate whose opening is two
//! spline halves, a notch 5 deep cut across the opening's front, and the two halves of the
//! opening's top edge rounded 1 mm, so each edge ends on a wall of the notch. Each edge's rail
//! runs on past the edge's end across the notch and meets the top face again at the far wall;
//! the pin took that crossing for one past the edge's other end and refused the round once the
//! notch was wide.
//!
//! The truth is the pin test's own: the round the same edges take before the notch is cut, less
//! what the notch removes of it. The two orders give one part, so their volumes agree to 1e-6.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::control_spline::uniform_spline;
use scx_planar::{Region, Segment, nurbs_segments};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// SolidCraft's control point spline over `p`: the clamped uniform cubic (its sketch's
/// `control_knots`), as its Bezier spans.
fn control_spline(p: &[Point2]) -> Vec<Segment> {
    nurbs_segments(&uniform_spline(p, 3).unwrap()).unwrap()
}

/// The half of the opening on the side `side` (`1` right, `-1` left), from `(0, -45)` round to
/// `(0, 80)`; `kink` lifts its fifth control point, so the halves meet at the back at an angle.
fn half(side: f64, kink: f64) -> Vec<Segment> {
    let q = [
        [0.0, -45.0],
        [90.0, -45.0],
        [175.0, -45.0],
        [175.0, 80.0],
        [90.0, 80.0 + kink],
        [0.0, 80.0],
    ];
    control_spline(&q.map(|c| pt(side * c[0], c[1])))
}

/// The 20 mm plate, `(-200, -80)` to `(200, 100)`, with the opening through it: each spline half
/// one wall (its three spans joined, as SolidCraft extrudes one drawn curve).
fn plate(kink: f64) -> Brep {
    let doc = Document::default();
    let outer = vec![
        Segment::line(pt(-200.0, -80.0), pt(200.0, -80.0)),
        Segment::line(pt(200.0, -80.0), pt(200.0, 100.0)),
        Segment::line(pt(200.0, 100.0), pt(-200.0, 100.0)),
        Segment::line(pt(-200.0, 100.0), pt(-200.0, -80.0)),
    ];
    let right = half(1.0, kink);
    let left = half(-1.0, kink);
    assert_eq!((right.len(), left.len()), (3, 3), "three knot spans each");
    let mut hole = right;
    hole.extend(left.iter().rev().map(Segment::reversed));
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let joins = [vec![false; 4], vec![false, true, true, false, true, true]];
    extrude_joined(
        &region,
        &joins,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The notch: the box from `(from, -100, 15)`, `to - from` long, 60 wide and 6 tall.
fn notch(from: f64, to: f64) -> Brep {
    let doc = Document::default();
    let outline = vec![
        Segment::line(pt(from, -100.0), pt(to, -100.0)),
        Segment::line(pt(to, -100.0), pt(to, -40.0)),
        Segment::line(pt(to, -40.0), pt(from, -40.0)),
        Segment::line(pt(from, -40.0), pt(from, -100.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(15.0), mm(21.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn cut(body: &Brep, from: f64, to: f64) -> Brep {
    with_cx(|cx| boolean(body, &notch(from, to), BooleanOp::Subtract, cx))
        .unwrap_or_else(|e| panic!("notch {from} to {to}: {e}"))
        .body
}

/// The opening's top edges: the edges at `z = 20` that are not straight (the two spline halves,
/// whole or cut short by the notch).
fn spline_rims(body: &Brep) -> Vec<EdgeId> {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                !matches!(curve, Curve::Line(_))
                    && [interval.min(), interval.mid(), interval.max()]
                        .iter()
                        .all(|&t| (curve.point(t).z - 20.0).abs() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 2, "the two spline halves");
    found
}

fn round(body: &Brep, case: &str) -> Brep {
    let asks = [BlendAsk {
        edges: spline_rims(body),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend(body, &asks, cx))
        .unwrap_or_else(|e| panic!("{case}: round: {e}"))
        .done
        .body
}

fn solid(b: &Brep, case: &str) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
}

/// The pin's four cases: a notch from -90 to 90 and from -90 to 45 across halves meeting
/// tangentially at the back, and the wide notch across halves meeting there with a kink up and
/// down. Notch then round gives the part round then notch does.
#[test]
fn two_spline_edges_cut_short_by_a_wide_notch_are_rounded() {
    for (from, to, kink) in [
        (-90.0, 90.0, 0.0),
        (-90.0, 45.0, 0.0),
        (-90.0, 90.0, 10.0),
        (-90.0, 90.0, -10.0),
    ] {
        let case = format!("notch {from} to {to}, kink {kink}");
        let body = plate(kink);
        let after = round(&cut(&body, from, to), &case);
        let before = cut(&round(&body, &case), from, to);
        solid(&after, &case);
        solid(&before, &case);
        let (a, b) = (vol(&after), vol(&before));
        assert!((a - b).abs() <= 1e-6 * b, "{case}: {a} against {b}");
    }
}
