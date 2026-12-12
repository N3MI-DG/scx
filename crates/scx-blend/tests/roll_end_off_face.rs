// Written for solidcorex. Apache-2.0.
//! Row PF3344: the edge roll's strip cut by an end face's surface only within that end's
//! reach. A 50 x 50 x 20 block notched `x < 10, z > 15`, its floor front edge rounded at the
//! block's height (20), then the notch's inner edge at more than the wall's height (the round
//! rolls on the wall's top edge). The floor round's cylinder ends the notch round's strip at
//! the front, and its whole surface crosses the strip a second time behind the floor round
//! (`y` about 40), off the round's face. That crossing used to end the strip too, short of the
//! back face (43437.088476 at 5.1 floor first, against 43495.089917 the other way). Both
//! orders now build the pin's body (its one after the other, in either order).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The block notched `x < 10, z > 15` through its depth.
fn notched() -> Brep {
    notched_at(50.0)
}

/// A `50 x d x 20` block notched `x < 10, z > 15` through its depth `d`.
fn notched_at(d: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = block([-1.0, -1.0, 15.0], [11.0, d + 2.0, 6.0]);
    boolean(
        &block([0.0; 3], [50.0, d, 20.0]),
        &cut,
        BooleanOp::Subtract,
        &mut cx,
    )
    .unwrap()
    .body
}

/// The edge passing nearest `q`, within 0.1.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=400)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                (curve.point(t) - q).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.1, "no edge at {q:?}: {d}");
    e
}

/// `b` with the edge at `q` rounded at `r`.
fn round(b: &Brep, q: [f64; 3], r: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, q)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).unwrap().done.body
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

fn full_clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

const FLOOR_FRONT: [f64; 3] = [25.0, 0.0, 0.0];
const INNER: [f64; 3] = [10.0, 25.0, 15.0];

#[test]
fn a_notch_round_past_the_wall_beside_a_floor_round_at_the_height_builds_in_either_order() {
    // the pin's one after the other, either order (volumes to 1e-6)
    for (r, pin) in [(5.1, 43495.089917325), (6.0, 43579.612402965)] {
        let floor_first = round(&round(&notched(), FLOOR_FRONT, 20.0), INNER, r);
        let notch_first = round(&round(&notched(), INNER, r), FLOOR_FRONT, 20.0);
        for b in [&floor_first, &notch_first] {
            full_clean(b);
            assert_eq!(b.faces().count(), 8, "IN {r}");
            let v = vol(b);
            assert!((v - pin).abs() <= 1e-6, "IN {r}: {v} != the pin's {pin}");
        }
    }
}

/// Each edge `(q, r)` rounded in turn.
fn rounds(b: &Brep, seq: &[([f64; 3], f64)]) -> Brep {
    seq.iter().fold(b.clone(), |b, (q, r)| round(&b, *q, *r))
}

#[test]
fn a_deep_block_s_notch_round_beside_a_floor_round_builds_in_either_order() {
    // depth 80: the floor round's cylinder crosses the notch round's strip again at y about
    // 40, short of the middle of the strip's room (the old split station, 50); that crossing
    // ended the floor-first strip there and built 72104.394208. The pin's either way, and
    // the closed form's (72162.3957, composite Gauss quadrature)
    let (d, r, pin) = (80.0, 5.1, 72162.395677);
    let inner = [10.0, 0.5 * d, 15.0];
    let n = notched_at(d);
    for seq in [
        [(FLOOR_FRONT, 20.0), (inner, r)],
        [(inner, r), (FLOOR_FRONT, 20.0)],
    ] {
        let b = rounds(&n, &seq);
        full_clean(&b);
        assert_eq!(b.faces().count(), 8);
        let v = vol(&b);
        assert!((v - pin).abs() <= 1e-6, "{v} != the pin's {pin}");
    }
}

#[test]
fn a_notch_round_between_a_front_and_a_back_floor_round_builds_in_any_order() {
    // the floor's front and back edges rounded at the block's height: with both first, both
    // ends of the notch round's strip are cylinders whose surfaces cross the strip again off
    // their faces. Depth 90: two cut ends and an uncut middle (floor first built 77374.176952);
    // depth 50: the reaches 10 apart, the two ends meet half way. The closed form's (composite
    // Gauss quadrature, to about 2e-4)
    for (d, truth) in [(50.0, 39211.337029), (90.0, 77434.411371)] {
        let (front, back, inner) = (
            (FLOOR_FRONT, 20.0),
            ([25.0, d, 0.0], 20.0),
            ([10.0, 0.5 * d, 15.0], 5.1),
        );
        let n = notched_at(d);
        for seq in [
            [front, back, inner],
            [inner, front, back],
            [front, inner, back],
            [back, inner, front],
        ] {
            let b = rounds(&n, &seq);
            full_clean(&b);
            assert_eq!(b.faces().count(), 8, "depth {d}");
            let v = vol(&b);
            assert!(
                (v - truth).abs() <= 1e-3,
                "depth {d}: {v} != the closed form's {truth}"
            );
        }
    }
}
