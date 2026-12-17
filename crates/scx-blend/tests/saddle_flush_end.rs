// Written for solidcorex. Apache-2.0.
//! Row `PF5182`: one blend ending at the 6-edge saddle vertex of three boxes. The union of
//! `[0,25]x[0,25]x[0,20]`, `[25,50]x[0,25]x[0,40]` and `[25,50]x[25,50]x[0,20]` has at
//! `P = (25, 25, 20)` three concave edges (V: `x = y = 25`, `z` 0..20; Y: `x = 25, z = 20`,
//! `y` 0..25; X: `y = 25, z = 20`, `x` 25..50) between three convex ones. A single round or
//! chamfer (or curvature-continuous round) on one concave edge ends there on the pin's free cap (row `BL14i`): the plane
//! through `P` square to the edge, bounded by the section's rib and the two side lines from
//! the feet to `P`. Each side line lies on a face of the body there, so the end is flat and
//! flush in that plane: the blend is a straight prism of its section over the edge's length.
//!
//! Truths (closed form): the base is `25*25*20 + 25*25*40 + 25*25*20 = 50000`; a concave
//! chamfer of distance `d` adds the triangle `d^2 / 2` over the edge's length `L` (V 20, Y
//! and X 25); a concave round of radius `r` adds `r^2 (1 - pi/4)` over `L`. Each adds one face
//! (the blend's) to the body's 12, and its cap lies on two faces of the body, which it joins:
//! 13 faces, 31 edges, 20 vertices, as the pin (solidcore at the pin) gives for every case
//! here. The row's text said 12 faces; the pin and Euler's `V - E + F = 2` both give 13.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let c = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(lo[2]), mm(hi[2])),
        &doc,
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The three boxes' union, 50000 mm^3.
fn three_square() -> Brep {
    let a = block([0.0, 0.0, 0.0], [25.0, 25.0, 20.0]);
    let b = block([25.0, 0.0, 0.0], [50.0, 25.0, 40.0]);
    let c = block([25.0, 25.0, 0.0], [50.0, 50.0, 20.0]);
    union(&union(&a, &b), &c)
}

/// The edge from `a` to `b` (either way).
fn edge(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-9;
    body.edges()
        .find(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map_or_else(|| panic!("no edge {a:?} {b:?}"), scx_brep::Edge::id)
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

/// Faces, edges with a curve, vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [
        b.faces().count(),
        b.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .count(),
        b.vertices().count(),
    ]
}

/// The body passes scx's own Full check with no finding.
fn assert_clean(b: &Brep, name: &str) {
    with_cx(|cx| {
        let r = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid, "{name}");
        assert!(r.list.is_empty(), "{name}: {:?}", r.list);
    });
}

/// The three concave edges at the saddle vertex, each with its length.
fn concave(body: &Brep) -> [(&'static str, EdgeId, f64); 3] {
    let at = p(25.0, 25.0, 20.0);
    [
        ("V", edge(body, p(25.0, 25.0, 0.0), at), 20.0),
        ("Y", edge(body, p(25.0, 0.0, 20.0), at), 25.0),
        ("X", edge(body, p(50.0, 25.0, 20.0), at), 25.0),
    ]
}

/// Blends `e` alone by `size` and `section`, and checks the closed-form volume `want`, the
/// pin's counts and the Full check.
fn single(body: &Brep, name: &str, e: EdgeId, size: Size, section: Section, want: f64) {
    let asks = [BlendAsk {
        edges: vec![e],
        size,
        section,
    }];
    let done = with_cx(|cx| blend(body, &asks, cx))
        .unwrap_or_else(|err| panic!("{name}: {err:?}"))
        .done
        .body;
    let got = vol(&done);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{name}: volume {got}, want {want}"
    );
    assert_eq!(counts(&done), [13, 31, 20], "{name}");
    assert_clean(&done, name);
}

#[test]
fn base_is_the_three_boxes() {
    let body = three_square();
    assert!((vol(&body) - 50_000.0).abs() <= 1e-9 * 50_000.0);
    assert_eq!(counts(&body), [12, 27, 17]);
}

/// Each chamfer alone ends flush in the plane through the vertex square to its edge: the
/// triangle `d^2 / 2` over the edge's whole length (the pin: 50010, 50012.5, 50012.5 at
/// `d = 1`; 50040, 50050, 50050 at 2; 50090, 50112.5, 50112.5 at 3).
#[test]
fn chamfer_singles_end_flush() {
    let body = three_square();
    for d in [1.0, 2.0, 3.0] {
        for (name, e, len) in concave(&body) {
            single(
                &body,
                &format!("chamfer {name} d={d}"),
                e,
                Size::Chamfer(Chamfer::Equal(mm(d))),
                Section::Chord,
                50_000.0 + len * d * d / 2.0,
            );
        }
    }
}

/// The same end for a round and for the curvature-continuous round of equal area: `r^2 (1 -
/// pi/4)` over the edge's length (the pin, `Round` and `Curvature` alike: 50004.292037,
/// 50005.365046 at `r = 1`).
#[test]
fn round_singles_end_flush() {
    let body = three_square();
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    for r in [1.0, 2.0, 3.0] {
        for (name, e, len) in concave(&body) {
            for (kind, section) in [("round", Section::Circle), ("g2", g2)] {
                single(
                    &body,
                    &format!("{kind} {name} r={r}"),
                    e,
                    Size::Radius(mm(r)),
                    section,
                    50_000.0 + len * r * r * (1.0 - PI / 4.0),
                );
            }
        }
    }
}
