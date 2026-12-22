// Written for solidcorex. Apache-2.0.
//! Row `PF6388`: whose a touch of an edge on a face is, beside the edge's end on the face's rim,
//! where the edge is stated one with an edge of the other side ([`Fact::SameEdge`],
//! [`Given::is_end_of`]): the end's where it can be no other's, a place of its own else.

use scx_brep::{EdgeId, EdgeShape};
use scx_curve::{Circle, Curve, Line};
use scx_num::cert::Proofs;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::*;
use crate::boolean::interfere_given;
use crate::contact::Sampling;
use crate::given::{Given, false_fact};
use crate::{Cut, Fact, Incidences, imprint_curves};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The step's wall stands at `x = WALL`; the fill's round has radius 1.
const WALL: f64 = 0.5;

/// A prism of `segs` (`x`, `z`) over `y` in `[-half, half]`.
fn over_y(segs: Vec<Segment>, half: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::new(0.0, half, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    extrude(&region, &f, Span::new(mm(0.0), mm(2.0 * half)), &doc)
        .unwrap()
        .body
}

/// `body` with its face in `z = 0` cut by `on`, whole.
fn scored(body: &Brep, on: &[Curve]) -> Brep {
    let flat = |e: EdgeId| {
        body.edge(e)
            .unwrap()
            .ends()
            .iter()
            .all(|v| body.vertex(*v).unwrap().point().z.abs() < 1e-9)
    };
    let face = body
        .faces()
        .find(|f| f.uses().all(|u| flat(u.record().edge)))
        .unwrap()
        .id();
    let cuts: Vec<Cut> = on.iter().cloned().map(Cut::whole).collect();
    with_cx(|cx| imprint_curves(body, face, &cuts, cx).unwrap().done.body)
}

/// How far beside the rail the fill's round comes down to the tread.
const S: f64 = 5.385e-4;

fn at(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::through(a, b).unwrap())
}

/// The line `y = 0`, from the rail to the wall.
fn straight() -> Curve {
    line(at(0.0, 0.0), at(WALL, 0.0))
}

/// The circle of radius 0.25 about the origin, its seam behind the rail: its half before the
/// rail leaves the rail at `y = -0.25` and ends on it at `y = 0.25`.
fn round() -> Curve {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, -Vec3::X).unwrap();
    Curve::Circle(Circle::new(f, mm(0.25), Sense::Forward).unwrap())
}

/// A line that cuts the half circle `S / 2` short of its second end: the longer piece leaves
/// the rail at one end only and comes back under the round's line of contact before it stops.
fn short_of_the_rail() -> Curve {
    let x = 0.5 * S;
    line(at(-0.2, -0.15), at(x, (0.0625 - x * x).sqrt()))
}

/// A step, its tread at `z = 0` cut across at `x = 0` and by `cuts`, and the fill of its corner
/// under a round of radius 1 about `x = S`, its bottom at `z = 0` cut by `cuts` too. The round's
/// rail is `x = 0`, over which its surface stands `1 - sqrt(1 - S^2)`, 1.45e-7, as a fitted
/// round's does; it is over the tread everywhere, and touches it along `x = S` alone.
fn step_and_fill(cuts: &[Curve]) -> [Brep; 2] {
    let p = [
        [-2.0, -1.0],
        [2.0, -1.0],
        [2.0, 1.0],
        [WALL, 1.0],
        [WALL, 0.0],
        [-2.0, 0.0],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let segs = (0..6)
        .map(|i| Segment::line(p[i], p[(i + 1) % 6]))
        .collect();
    let mut on_tread = vec![line(at(0.0, -2.0), at(0.0, 2.0))];
    on_tread.extend(cuts.iter().cloned());
    let step = scored(&over_y(segs, 2.0), &on_tread);
    let top = 1.0 - (1.0 - (WALL - S) * (WALL - S)).sqrt();
    let q = [[0.0, 0.0], [WALL, 0.0], [WALL, top]].map(|[x, z]| Point2::new(x, z));
    let segs = vec![
        Segment::line(q[0], q[1]),
        Segment::line(q[1], q[2]),
        Segment::arc(Point2::new(S, 1.0), q[2], q[0], Sense::Reversed),
    ];
    [step, scored(&over_y(segs, 1.0), cuts)]
}

/// The longest edge of `body` on `on` that runs before the rail.
fn before_the_rail(body: &Brep, on: &Curve) -> EdgeId {
    let long = |e: &scx_brep::Edge| match e.shape() {
        EdgeShape::Curve { curve, interval } if curve == on => {
            (curve.point(interval.mid()).x > 0.0).then(|| interval.length())
        }
        _ => None,
    };
    body.edges()
        .filter_map(|e| Some((long(&e)?, e.id())))
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The touches read as a vertex's, by that vertex's point; with `one`, the edges on it stated
/// one.
fn read(a: &Brep, b: &Brep, one: Option<&Curve>) -> Vec<Point3> {
    let facts: Incidences = one
        .map(|on| Fact::SameEdge {
            a: before_the_rail(a, on),
            b: before_the_rail(b, on),
        })
        .into_iter()
        .collect();
    let ops = Operands { a, b };
    let given = Given::of(ops, &facts).unwrap();
    interfere_given(
        ops,
        &given,
        &mut Sampling::new(Proofs::Prove),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .touches
    .iter()
    .map(|t| {
        let body = if t.side == Side::A { a } else { b };
        body.vertex(t.vertex).unwrap().point()
    })
    .collect()
}

/// [`read`] in either order.
fn both(bodies: &[Brep; 2], one: Option<&Curve>) -> [Vec<Point3>; 2] {
    let [step, fill] = bodies;
    [read(step, fill, one), read(fill, step, one)]
}

/// The tread's line and the fill's own, one edge that leaves the round at the rail and never
/// meets it again: the round's touch on it `S` in is the rail's end's. Not stated one, it is a
/// place of its own.
#[test]
fn a_touch_on_an_edge_stated_one_with_the_other_side_s_is_the_corner_s() {
    let on = straight();
    let bodies = step_and_fill(std::slice::from_ref(&on));
    for got in both(&bodies, Some(&on)) {
        assert_eq!(got.len(), 1, "{got:?}");
        assert!((got[0] - Point3::ORIGIN).length() < 1e-9, "{got:?}");
    }
    assert_eq!(both(&bodies, None), [vec![], vec![]]);
}

/// The half circle has both ends on the round's rail: which of them a touch is, the statement
/// does not say, and each touch is kept.
#[test]
fn a_touch_on_an_edge_with_both_ends_on_the_face_is_kept() {
    let on = round();
    let bodies = step_and_fill(std::slice::from_ref(&on));
    for one in [Some(&on), None] {
        assert_eq!(both(&bodies, one), [vec![], vec![]]);
    }
}

/// The circle's piece from the rail that comes back to the round and stops short of the rail:
/// the touch beside the end it leaves from is that end's, the one it comes back to is kept.
#[test]
fn a_touch_an_edge_returns_to_is_kept() {
    let on = round();
    let bodies = step_and_fill(&[on.clone(), short_of_the_rail()]);
    for got in both(&bodies, Some(&on)) {
        assert_eq!(got.len(), 1, "{got:?}");
        assert!((got[0] - at(0.0, -0.25)).length() < 1e-9, "{got:?}");
    }
    assert_eq!(both(&bodies, None), [vec![], vec![]]);
}

/// Two edges of one line, one after the other, are not one, nor are two on lines that cross.
#[test]
fn edges_that_are_not_one_are_refused_as_a_false_fact() {
    let on = straight();
    let [step, fill] = step_and_fill(std::slice::from_ref(&on));
    let b = before_the_rail(&fill, &on);
    let ops = Operands { a: &step, b: &fill };
    let own = before_the_rail(&step, &on);
    let mut others = 0;
    for e in step.edges().filter(|e| e.id() != own) {
        let fact = Fact::SameEdge { a: e.id(), b };
        let got = Given::of(ops, &[fact].into_iter().collect());
        assert_eq!(got.unwrap_err(), false_fact(fact));
        others += 1;
    }
    assert!(others > 12, "{others}");
}
