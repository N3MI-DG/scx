// Written for solidcorex. Apache-2.0.
//! A round whose rail just reaches a hole in the face it rolls on: the plate
//! `[0, 80] x [0, 50] x [0, 8]` with two through holes of radius 4 at `(12, 25)` and `(68, 25)`
//! and a boss of radius 12 at `(40, 25)` standing on its top, the boss's base edge rounded. The
//! round's rail on the top is the circle of radius `12 + r` about the boss's axis, so at
//! `r = 12` it touches both holes' rims at `(16, 25, 8)` and `(64, 25, 8)`; below that it keeps
//! clear of them. The touching body is a valid solid (a tangent contact of two loops is no
//! crossing, `scx-check` loops.rs) and must be drawn whole.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_tess::{TessSpec, display_plan};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(at(o), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The plate with its two holes and the boss, unrounded.
fn plate() -> Brep {
    let doc = Document::default();
    let block = made::block(&frame([0.0; 3]), [mm(80.0), mm(50.0), mm(8.0)], &doc)
        .unwrap()
        .body;
    let hole = |x: f64| {
        made::cylinder(&frame([x, 25.0, -1.0]), mm(4.0), mm(10.0), &doc)
            .unwrap()
            .body
    };
    let holed = cut(
        &cut(&block, &hole(12.0), BooleanOp::Subtract),
        &hole(68.0),
        BooleanOp::Subtract,
    );
    let boss = made::cylinder(&frame([40.0, 25.0, 8.0]), mm(12.0), mm(14.0), &doc)
        .unwrap()
        .body;
    cut(&holed, &boss, BooleanOp::Union)
}

/// The edge through `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 480.0;
                (curve.point(t) - at(p)).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-6, "no edge at {p:?}: {d}");
    e
}

/// The plate with the boss's base edge rounded `r`.
fn rounded(r: f64) -> Brep {
    let doc = Document::default();
    let b = plate();
    let base = edge_at(&b, [28.0, 25.0, 8.0]);
    let ask = BlendAsk {
        edges: vec![base],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(&b, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body
}

/// The body's full check: no finding, nothing undecided.
fn checked(b: &Brep, r: f64) {
    let doc = Document::default();
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "r {r}: {report:?}"
    );
}

/// Every face drawn: the display plan leaves none out.
fn drawn(b: &Brep, r: f64) {
    let spec = TessSpec::new(mm(0.05), b.resolution()).unwrap();
    let (p, _) = display_plan(
        b,
        &spec,
        scx_num::cert::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        p.unmeshed.is_empty(),
        "r {r}: faces left out {:?}",
        p.unmeshed
    );
}

#[test]
fn a_round_clear_of_the_holes_is_sound_and_drawn() {
    let b = rounded(11.9);
    checked(&b, 11.9);
    drawn(&b, 11.9);
}

#[test]
fn a_round_whose_rail_touches_the_holes_is_sound_and_drawn() {
    let b = rounded(12.0);
    checked(&b, 12.0);
    drawn(&b, 12.0);
}
