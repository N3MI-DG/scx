// Written for solidcorex. Apache-2.0.
//! A round that ends where one side edge is a cliff and the other bends as the round does,
//! with a face between the two end faces, against closed forms (row `PF3985`; the shape of the
//! pin's kernel case `3662-round-mirror-set-r0-5` at its end `(-33, -45, 2.03)`, solidcore#3662).
//!
//! A block `0 <= x <= 5, -8 <= y <= 0, 1 <= z <= 6` hangs off the end `y = 0` of a plate
//! `-10 <= x <= 10, 0 <= y <= 10` whose top is `z = 4` and whose bottom leans, `z = 1 + x / 5`,
//! through the block's lower edge at `(0, 0, 1)`. The edge `x = 0, z = 1` of the block's
//! bottom and its side `x = 0` is rounded. At its end `V = (0, 0, 1)` five edges meet: the
//! round's, the cliff `x = 0, y = 0` up the plate's end face (concave), the block's bottom edge
//! along its end face `y = 0` (convex, the round's convexity), and the plate's bottom edge on
//! either side of `V`. The faces between the side edges are the plate's end face, its bottom
//! and the block's end face below the plate. The pin ends the round on the cliff's end face,
//! the plane `y = 0` (`finish_nx1_end`'s side of the round's convexity), so the round takes off
//! the prism of its section over `-8 <= y <= 0`, both ends square.
//!
//! The plate's bottom may also be a cylinder about `y` through `(0, 0, 1)` (row `PF4315`), its
//! centre below, so the step face's wall at `V` is an arc that bulges up into the cap, as the
//! pin case's 562 mm roof does at that end.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The block, `5 x 8 x 5`, and the plate, `20 x 10` over a mean height of `3`.
const PLAIN: f64 = 5.0 * 8.0 * 5.0 + 20.0 * 10.0 * 3.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The polygon `at`, in `(z, x)`, swept over `span` along `y`.
fn prism(at: &[[f64; 2]], span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let o = Point3::new(0.0, 0.0, 0.0);
    let along_y = Frame::new(o, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let p: Vec<Point2> = at.iter().map(|&[a, b]| Point2::new(a, b)).collect();
    let next = p.iter().cycle().skip(1);
    let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(span[0]), mm(span[1]));
    made::extrude(&region, &along_y, span, &doc).unwrap().body
}

/// The plate and the block hanging off its end, the plate's bottom leaning by `lean` per unit
/// of `x` through `(0, 0, 1)`; mirrored in `x = 0` where `mirror` (the vertex's edges come in
/// the other order).
fn body(lean: f64, mirror: bool) -> Brep {
    let s = if mirror { -1.0 } else { 1.0 };
    let turn = |mut at: Vec<[f64; 2]>| {
        for p in &mut at {
            p[1] *= s;
        }
        if mirror {
            at.reverse();
        }
        at
    };
    let block = prism(
        &turn(vec![[1.0, 0.0], [1.0, 5.0], [6.0, 5.0], [6.0, 0.0]]),
        [-8.0, 0.0],
    );
    let plate = prism(
        &turn(vec![
            [1.0 - 10.0 * lean, -10.0],
            [1.0 + 10.0 * lean, 10.0],
            [4.0, 10.0],
            [4.0, -10.0],
        ]),
        [0.0, 10.0],
    );
    with(|cx| boolean(&block, &plate, BooleanOp::Union, cx).unwrap().body)
}

/// The plate's bottom the arc of [`arc_body`]: its centre in `(z, x)`.
fn arc_centre(lean: f64, big: f64) -> [f64; 2] {
    let n = (1.0 + lean * lean).sqrt();
    [1.0 - big / n, big * lean / n]
}

/// The plate and block of [`body`], the plate's bottom the cylinder of radius `big` through
/// `(0, 0, 1)` with slope `lean` there, its axis along `y` below; mirrored in `x = 0` where
/// `mirror`.
fn arc_body(lean: f64, big: f64, mirror: bool) -> Brep {
    raised_arc_body(0.0, lean, big, mirror)
}

/// [`arc_body`], the plate's bottom raised by `h` (its arc through `(0, 0, 1 + h)`).
fn raised_arc_body(h: f64, lean: f64, big: f64, mirror: bool) -> Brep {
    let s = if mirror { -1.0 } else { 1.0 };
    let [zc, xc] = arc_centre(lean, big);
    let zc = zc + h;
    let low = |x: f64| zc + (big * big - (x - xc) * (x - xc)).sqrt();
    let p = |z: f64, x: f64| Point2::new(z, s * x);
    let (a, b) = (p(low(-10.0), -10.0), p(low(10.0), 10.0));
    let (c, d) = (p(4.0, 10.0), p(4.0, -10.0));
    let centre = p(zc, xc);
    // counter-clockwise in `(z, x)`; the mirror runs the loop back, the arc the same sense
    let sides = if mirror {
        vec![
            Segment::arc(centre, b, a, Sense::Forward),
            Segment::line(a, d),
            Segment::line(d, c),
            Segment::line(c, b),
        ]
    } else {
        vec![
            Segment::arc(centre, a, b, Sense::Forward),
            Segment::line(b, c),
            Segment::line(c, d),
            Segment::line(d, a),
        ]
    };
    let doc = Document::default();
    let o = Point3::new(0.0, 0.0, 0.0);
    let along_y = Frame::new(o, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let plate = made::extrude(&region, &along_y, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let block: Vec<[f64; 2]> = [[1.0, 0.0], [1.0, 5.0], [6.0, 5.0], [6.0, 0.0]]
        .into_iter()
        .map(|[z, x]| [z, s * x])
        .collect();
    let block: Vec<[f64; 2]> = if mirror {
        block.into_iter().rev().collect()
    } else {
        block
    };
    let block = prism(&block, [-8.0, 0.0]);
    with(|cx| boolean(&block, &plate, BooleanOp::Union, cx).unwrap().body)
}

/// The edge whose middle is at `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-9,
        EdgeShape::Collapsed => false,
    });
    let e = found.next().expect("an edge there");
    assert!(found.next().is_none());
    e.id()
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

/// The round of radius `r` on the block's edge `x = 0, z = 1`.
fn round(body: &Brep, r: f64) -> Vec<BlendAsk> {
    vec![BlendAsk {
        edges: vec![edge_at(body, Point3::new(0.0, -4.0, 1.0))],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

#[test]
fn the_body_is_the_plate_and_the_block() {
    for mirror in [false, true] {
        let b = body(0.2, mirror);
        assert!((vol(&b) - PLAIN).abs() < 1e-9 * PLAIN, "{}", vol(&b));
        // five edges at the round's end: the round's, the two side edges and the plate's bottom
        // edge on either side
        let v = Point3::new(0.0, 0.0, 1.0);
        let at_v = b
            .edges()
            .filter(|e| {
                (e.start().point() - v).length() < 1e-9 || (e.end().point() - v).length() < 1e-9
            })
            .count();
        assert_eq!(at_v, 5);
    }
}

/// The round ends on the plane of the cliff's end face: it takes off its section,
/// `r^2 (1 - pi / 4)`, over the block's length, and the result passes the whole check.
/// The plate's bottom edge crosses the cap, so the cap is the cliff's face extended up to it,
/// and the block's end face below the plate is cut back by the round's section (row
/// `PF3985`). A body and its mirror image give the same solid, with the pin's topology.
#[test]

fn the_round_ends_on_the_cliffs_end_face() {
    let cases = [(0.2, 0.5), (0.2, 1.0), (0.05, 0.5)];
    for ((lean, r), mirror) in cases.into_iter().flat_map(|c| [(c, false), (c, true)]) {
        let b = body(lean, mirror);
        let what = format!("lean {lean}, r {r}, mirror {mirror}");
        with(|cx| {
            let out = blend(&b, &round(&b, r), cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let want = PLAIN - 8.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
            let got = vol(&out);
            assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
            let report = scx_check::check(&out, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            // the pin's 15 faces, 35 edges and 22 vertices: the plate's bottom edge runs on
            // whole through the old vertex, now inside the end face
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(counts, [15, 35, 22], "{what}");
        });
    }
}

/// The plate's bottom an arc raised above the block's bottom by less than the radius, so
/// that the round's end has three edges (row `PF4356`, the pin case's end `(28, -45, 2.03)`):
/// the round's, the block's bottom edge along its end face (that face now a step, the riser
/// up to the plate's bottom arc), and the short riser edge up the block's side to the arc,
/// where the block's side edge against the plate's end face runs on up through the rail's
/// foot. The cap is on the end face's plane, built into the plate's end face above the arc,
/// the step cut back by the section beneath it: the round takes off its section over the
/// block's length, and the result passes the whole check.
#[test]
fn a_plain_end_whose_section_crosses_a_raised_step_wall() {
    // the pin's case's roof (its slope falling across the block) and a tighter arc
    let cases = [
        (0.25, -0.03, 562.0, 0.5),
        (0.3, -0.05, 50.0, 0.5),
        (0.4, -0.02, 50.0, 1.0),
    ];
    for ((h, lean, big, r), mirror) in cases.into_iter().flat_map(|c| [(c, false), (c, true)]) {
        let b = raised_arc_body(h, lean, big, mirror);
        let what = format!("h {h}, lean {lean}, radius {big}, r {r}, mirror {mirror}");
        let v = Point3::new(0.0, 0.0, 1.0);
        let at_v = b
            .edges()
            .filter(|e| {
                (e.start().point() - v).length() < 1e-9 || (e.end().point() - v).length() < 1e-9
            })
            .count();
        assert_eq!(at_v, 3, "{what}");
        with(|cx| {
            let out = blend(&b, &round(&b, r), cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let want = vol(&b) - 8.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
            let got = vol(&out);
            assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
            let report = scx_check::check(&out, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
            assert!(report.list.is_empty(), "{what}: {report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            // the raised arc's riser edge and the block's side edge above it make one; the
            // plane bottom's topology
            assert_eq!(counts, [15, 35, 22], "{what}");
        });
    }
}

/// The plate's bottom an arc (row `PF4315`): the step face's wall at the round's end is an
/// arc of the plate's cylinder, which bulges into the cap above its chord. The pin's
/// `find_step_wall_crossing` takes the wall whatever its curve; the cap is proved by its parts
/// either side of the arc, so the round ends on the cliff's end face as for a plane bottom,
/// taking off its section over the block's length, and the result passes the whole check.
#[test]
fn the_round_ends_on_the_cliffs_end_face_under_an_arc() {
    // the pin's case's roof: slope 0.054 and radius 562 at its end; and a tighter arc
    let cases = [(0.054, 562.0, 0.5), (0.2, 50.0, 0.5), (0.2, 50.0, 1.0)];
    for ((lean, big, r), mirror) in cases.into_iter().flat_map(|c| [(c, false), (c, true)]) {
        let b = arc_body(lean, big, mirror);
        let what = format!("lean {lean}, radius {big}, r {r}, mirror {mirror}");
        with(|cx| {
            let out = blend(&b, &round(&b, r), cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let want = vol(&b) - 8.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
            let got = vol(&out);
            assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
            let report = scx_check::check(&out, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            // the plane bottom's topology: the plate's bottom edge runs on whole through the
            // old vertex, now inside the end face
            assert_eq!(counts, [15, 35, 22], "{what}");
        });
    }
}
