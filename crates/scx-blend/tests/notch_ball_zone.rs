// Written for solidcorex. Apache-2.0.
//! A ball as wide as a face it rolls on, its zone open at an end of the edge (row `PF952`,
//! the pin's `ball_zone_open_at_an_end`, #18190).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge of `b` whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let d = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges().min_by(|a, b| d(a).total_cmp(&d(b))).unwrap().id()
}

/// An r 1.85 rod 20 long notched by an r 0.5 disc centred on the rod's surface, at
/// (0, -1.85), from z = 5 to 15.
fn notched_rod() -> Brep {
    let p = Point2::new;
    with_cx(|cx| {
        let res = cx.doc.resolution();
        let circle = |c: Point2, r: f64| {
            Region::new(vec![Segment::circle(c, r, Sense::Forward)], Vec::new(), res).unwrap()
        };
        let rod = extrude(
            &circle(p(0.0, 0.0), 1.85),
            &Frame::WORLD,
            Span::new(mm(0.0), mm(20.0)),
            cx,
        )
        .unwrap()
        .body;
        let disc = extrude(
            &circle(p(0.0, -1.85), 0.5),
            &Frame::WORLD,
            Span::new(mm(5.0), mm(15.0)),
            cx,
        )
        .unwrap()
        .body;
        boolean(&rod, &disc, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// #18190: the notch's floor and roof edges are arcs that end on the rod's side. Rounded at
/// the notch's own radius, the ball's centre stays on the notch's axis and it touches the
/// floor (roof) at the one point below it, which lies on the rod's side: the round's ends in
/// the side run down to that point, so it would take the whole floor. Refused as a collapsed
/// offset before the march, naming a radius below 0.5 (open), at which it builds.
#[test]
fn a_round_at_a_notch_s_radius_ending_on_a_side_through_its_axis_names_the_size_below() {
    let b = notched_rod();
    let before = vol(&b);
    let edges = [
        edge_at(&b, [0.0, -1.35, 5.0]),
        edge_at(&b, [0.0, -1.35, 15.0]),
    ];
    let fits = match round(&b, &edges, 0.5) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { fits, .. },
            ..
        })) => fits,
        other => panic!("{other:?}"),
    };
    assert!((0.49..0.5).contains(&fits), "{fits}");
    let made = round(&b, &edges, fits).unwrap_or_else(|e| panic!("{fits}: {e:?}"));
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert!(vol(&made) > before);
    // named because it builds, Full clean (row PF3343)
    crate::sc::b3::full_clean(&made, "the named fit");
}

/// Row PF5595: a ball wider than the notch (r 0.6 and 1 against its 0.5) is not enclosed by
/// the notch's face, and no face is as wide as the ball along part of the edge only, so no
/// partial zone caps the size that works (0.5, the notch's radius). That radius is open
/// (the test above: at 0.5 the round would take the whole floor), so the size named is 0.5
/// less the fit margin, as the pin names it (`p3.rs`: the zone open at the radius that
/// works; pin ca90a33b45: 0.4999 at r 0.6, 0.499 at r 1, both building), and it builds; the
/// open bound stays 0.5 unadjusted. Before, 0.5 itself was named, refused when built, and so
/// no size was named at all (`fits` 0).
#[test]
fn a_round_wider_than_a_notch_names_a_size_below_the_notch_s_radius() {
    let b = notched_rod();
    let before = vol(&b);
    let floor = edge_at(&b, [0.0, -1.35, 5.0]);
    let roof = edge_at(&b, [0.0, -1.35, 15.0]);
    for edges in [vec![floor], vec![floor, roof]] {
        for r in [0.6, 1.0] {
            let (fits, below) = match round(&b, &edges, r) {
                Err(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::TooTight { fits, below, .. },
                    ..
                })) => (fits, below),
                other => panic!("{r}: {other:?}"),
            };
            assert!((0.49..0.5).contains(&fits), "{r}: {fits}");
            let below = below.unwrap_or_else(|| panic!("{r}: no bound"));
            assert!((below - 0.5).abs() < 1e-6, "{r}: {below}");
            let made = round(&b, &edges, fits).unwrap_or_else(|e| panic!("{r} {fits}: {e:?}"));
            let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
            assert_eq!(class, Class::Solid);
            assert!(vol(&made) > before);
        }
    }
}
