// Written for solidcorex. Apache-2.0.
//! Row `PF5803`: a setback asked at a corner whose rounds are of both convexities. The block
//! `[0, 60] x [0, 40] x [0, 20]` less the notch `[40, 70] x [20, 50] x [10, 30]` has, at
//! `(40, 20, 20)`, the notch's inner edge (concave, along z) and the two top edges of its walls
//! (convex, along x and y): three edges, every one rounded r 3, of both convexities.
//!
//! The pin refuses a setback there (`CornerRefused { corner: 0 }`, Open and Filled alike; its
//! `corners` sets back only its same-convexity N x N corner or a corner whose event is the
//! setback), and builds the rounds without one. scx refuses it the same way, naming the corner
//! and why, before the concave-first passes take the corner apart (before: the second pass's
//! vertex where a round ends, `ViaSetback { why: AtEnd }`). The SolidCraft case is
//! `the_default_corner_is_the_rolling_ball_and_g2_sets_it_back_for_its_patch` (setback 1.5 r).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, InsertError, OpenError, SetBack, Size, TurnChoice, blend_open,
    blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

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

fn block(at: Point3, size: [f64; 3]) -> Brep {
    made::block(
        &Frame::new(at, Vec3::Z, Vec3::X).unwrap(),
        size.map(mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The 60 x 40 x 20 block less the 30 x 30 x 20 notch at `(40, 20, 10)`.
fn notched() -> Brep {
    let b = block(p(0.0, 0.0, 0.0), [60.0, 40.0, 20.0]);
    let n = block(p(40.0, 20.0, 10.0), [30.0, 30.0, 20.0]);
    with_cx(|cx| boolean(&b, &n, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The vertex at `q`.
fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .map_or_else(|| panic!("no vertex at {q:?}"), scx_brep::Vertex::id)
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

/// The corner's three edges: the notch's inner edge (concave) and its walls' top edges
/// (convex).
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    let c = p(40.0, 20.0, 20.0);
    [
        edge(body, p(40.0, 20.0, 10.0), c),
        edge(body, c, p(60.0, 20.0, 20.0)),
        edge(body, c, p(40.0, 40.0, 20.0)),
    ]
}

fn asks(edges: &[EdgeId]) -> Vec<BlendAsk> {
    vec![BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }]
}

/// The options as SolidCraft's G2 corner asks them: the mitre, and each edge set back 1.5 r
/// at the corner (`setbacks` empty: none).
fn opts(edges: &[EdgeId], corner: Option<VertexId>) -> BlendOptions {
    BlendOptions {
        turn: TurnChoice::Mitre,
        setbacks: corner.map_or_else(Vec::new, |v| {
            edges
                .iter()
                .map(|&edge| SetBack {
                    edge,
                    vertex: Some(v),
                    distance: mm(4.5),
                })
                .collect()
        }),
        ..BlendOptions::default()
    }
}

/// The refusal names the corner's vertex and point, and says why in the pin's words.
fn assert_refused(e: &InsertError, v: VertexId) {
    let InsertError::MixedSetback { vertex, at } = e else {
        panic!("{e:?}");
    };
    assert_eq!(*vertex, v);
    assert_eq!(*at, Some(p(40.0, 20.0, 20.0)));
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(e.name(), "blend_mixed_setback");
    let words = e.to_string();
    assert!(
        words.contains("(40.000, 20.000, 20.000)") && words.contains("all convex or all concave"),
        "{words}"
    );
}

#[test]
fn a_setback_at_a_corner_of_both_convexities_is_refused_naming_it() {
    let body = notched();
    let edges = corner_edges(&body);
    let v = vertex_at(&body, p(40.0, 20.0, 20.0));
    let asks = asks(&edges);
    let set_back = opts(&edges, Some(v));
    // filled and open alike, as the pin refuses both
    let filled = with_cx(|cx| blend_with(&body, &asks, &set_back, cx));
    assert_refused(&filled.unwrap_err(), v);
    match with_cx(|cx| blend_open(&body, &asks, &set_back, cx)) {
        Err(OpenError::Blend(e)) => assert_refused(&e, v),
        other => panic!("{:?}", other.map(|o| o.holes)),
    }
    // a setback along one of the rounds there is refused too
    let one = BlendOptions {
        setbacks: set_back.setbacks[..1].to_vec(),
        ..set_back.clone()
    };
    assert_refused(
        &with_cx(|cx| blend_with(&body, &asks, &one, cx)).unwrap_err(),
        v,
    );
    // without a setback the corner is built, as the pin builds it: one closed solid
    let plain = with_cx(|cx| blend_with(&body, &asks, &opts(&edges, None), cx)).unwrap();
    let report = with_cx(|cx| scx_check::check(&plain.done.body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}
