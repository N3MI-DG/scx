// Written for solidcorex. Apache-2.0.
//! Rails beside another blend's band that the band test reads in closed form and owes no
//! samples for: one crossing a straight band's line past the end of the band's stations (by
//! the band's strip), and a tube's two rim rounds (by the round band's reach).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The box `x0..x1` by `y0..y1` by `z0..z1`.
fn block(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    let p =
        [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(z[0]), mm(z[1])), cx))
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edge of `b` from `p` to `q`, either way round.
fn edge(b: &Brep, p: Point3, q: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-9;
    b.edges()
        .find(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            (near(s, p) && near(t, q)) || (near(s, q) && near(t, p))
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A plate 60 by 40 by 5 with two bosses 10 tall: one over `[20, 30] x [10, 20]`, one over
/// `[33.5, 40] x [2, 30]`. The first's front base edge (y = 10) and the second's left base
/// edge (x = 33.5) are rounded 2: the second's rail on the plate, x = 31.5, crosses the line
/// of the first's rail, y = 8, 1.5 past the first band's end at x = 30, on its run's side,
/// and nearer than the band test's prune. The band of the first edge is its stations' strip,
/// `[20, 30] x [8, 10]`, which the rail misses: no sample is read and `RailBand` is not owed.
/// Each round is a prism of its edge's length and section `(1 - pi / 4) r^2`, cut square by
/// the bosses' side walls.
#[test]
fn a_rail_past_a_straight_bands_end_is_clear_in_closed_form() {
    let plate = block([0.0, 60.0], [0.0, 40.0], [0.0, 5.0]);
    let first = block([20.0, 30.0], [10.0, 20.0], [5.0, 15.0]);
    let second = block([33.5, 40.0], [2.0, 30.0], [5.0, 15.0]);
    let body = union(&union(&plate, &first), &second);
    let p = |x: f64, y: f64| Point3::new(x, y, 5.0);
    let edges = vec![
        edge(&body, p(20.0, 10.0), p(30.0, 10.0)),
        edge(&body, p(33.5, 2.0), p(33.5, 30.0)),
    ];
    let r = 2.0;
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let done = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.is_empty(), "{report:?}");
    with_cx(|cx| scx_check::contract(&done, cx, Contacts::Refused)).unwrap();
    let owed: Vec<Owed> = sampled_warnings(&done)
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    assert!(!owed.contains(&Owed::RailBand), "{owed:?}");
    let section = (1.0 - PI / 4.0) * r * r;
    let want = 60.0 * 40.0 * 5.0 + 10.0 * 10.0 * 10.0 + 6.5 * 28.0 * 10.0 + (10.0 + 28.0) * section;
    let got = vol(&done);
    assert!((got - want).abs() <= 1e-9 * want, "{got}, not {want}");
}

/// A tube of radii 8 and 10, 10 tall, both top rims rounded 0.8: each round's rail on the top
/// stands 0.4 off the other's band, nearer than the band test's prune, and the other's band
/// is round, so no strip reads it; its reach does (the rail stands the band's width off its
/// rim), and `RailBand` is not owed. Each round takes the corner `(1 - pi / 4) r^2` about its
/// rim; by Pappus the two take that area round a mean circle of radius 9 (their centroids lie
/// the same distance inside each rim).
#[test]
fn a_tubes_two_rim_rounds_are_clear_by_reach() {
    let circle = |r: f64, sense: Sense| vec![Segment::circle(Point2::new(0.0, 0.0), r, sense)];
    let region = Region::new(
        circle(10.0, Sense::Forward),
        vec![circle(8.0, Sense::Reversed)],
        Document::default().resolution(),
    )
    .unwrap();
    let body = with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body;
    let rims: Vec<EdgeId> = body
        .edges()
        .filter(|e| e.start().point().z > 9.5 && e.end().point().z > 9.5)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rims.len(), 2);
    let r = 0.8;
    let ask = BlendAsk {
        edges: rims,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let done = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.is_empty(), "{report:?}");
    with_cx(|cx| scx_check::contract(&done, cx, Contacts::Refused)).unwrap();
    let owed: Vec<Owed> = sampled_warnings(&done)
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    assert!(!owed.contains(&Owed::RailBand), "{owed:?}");
    let want = PI * (100.0 - 64.0) * 10.0 - (1.0 - PI / 4.0) * r * r * 2.0 * PI * 18.0;
    let got = vol(&done);
    assert!((got - want).abs() <= 1e-9 * want, "{got}, not {want}");
}
