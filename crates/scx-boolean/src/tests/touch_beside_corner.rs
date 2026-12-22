// Written for solidcorex. Apache-2.0.
//! Row `PF6388`: whose a touch of an edge on a face is, beside the edge's end on the face's rim
//! ([`crate::points::face_touch_of_vertex`]): the end's where the other side has an edge of its
//! own along the piece, a place of its own else.

use scx_curve::{Curve, Line};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::*;
use crate::{Cut, imprint_curves};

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

/// `body` with the face through `at` (its box's middle) cut by whole lines.
fn scored(body: &Brep, on: impl Fn(Point3) -> bool, lines: &[[Point3; 2]]) -> Brep {
    let face = body
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = body.edge(u.record().edge).unwrap();
                e.ends()
                    .iter()
                    .all(|v| on(body.vertex(*v).unwrap().point()))
            })
        })
        .unwrap()
        .id();
    let cuts: Vec<Cut> = lines
        .iter()
        .map(|[a, b]| Cut::whole(Curve::Line(Line::through(*a, *b).unwrap())))
        .collect();
    with_cx(|cx| imprint_curves(body, face, &cuts, cx).unwrap().done.body)
}

/// A step, its tread at `z = 0` scored along `y = 0` and across at `x = 0`, and the fill of its
/// corner under a round of radius 1 that stands `h = 1 - sqrt(1 - s^2)` over the tread at its
/// rail `x = 0`, as a fitted round does, and comes down to it at `x = s`. With `own` the
/// fill's bottom is scored along `y = 0` too: its own line there, which meets the round at the
/// rail alone.
fn step_and_fill(s: f64, own: bool) -> (Brep, Brep) {
    let h = 1.0 - (1.0 - s * s).sqrt();
    let top = 1.0 - (1.0 - (WALL - s) * (WALL - s)).sqrt();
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
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let all = [
        [at(0.0, -2.0, 0.0), at(0.0, 2.0, 0.0)],
        [at(-2.0, 0.0, 0.0), at(WALL, 0.0, 0.0)],
    ];
    let step = scored(&over_y(segs, 2.0), |q| q.z.abs() < 1e-9, &all);
    let q = [[0.0, h], [WALL, 0.0], [WALL, top]].map(|[x, z]| Point2::new(x, z));
    let segs = vec![
        Segment::line(q[0], q[1]),
        Segment::line(q[1], q[2]),
        Segment::arc(Point2::new(s, 1.0), q[2], q[0], Sense::Reversed),
    ];
    let whole = over_y(segs, 1.0);
    let fill = if own {
        scored(
            &whole,
            |q| (q.z - h * (1.0 - q.x / WALL)).abs() < 1e-9,
            &[[at(0.0, 0.0, h), at(WALL, 0.0, 0.0)]],
        )
    } else {
        whole
    };
    (step, fill)
}

/// The touches read as a vertex's, by that vertex's point.
fn read(a: &Brep, b: &Brep) -> Vec<Point3> {
    interfere(Operands { a, b }, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .touches
        .iter()
        .map(|t| {
            let body = if t.side == Side::A { a } else { b };
            body.vertex(t.vertex).unwrap().point()
        })
        .collect()
}

/// The tread's line runs with the fill's own from the rail: the touch `5.4e-4` in, under a round
/// `1.45e-7` off, is the rail's end's, in either order. Without the fill's line nothing says so,
/// and it is not.
#[test]
fn a_touch_along_the_other_side_s_own_edge_is_the_corner_s() {
    let (step, fill) = step_and_fill(5.385e-4, true);
    for at in [read(&step, &fill), read(&fill, &step)] {
        assert_eq!(at.len(), 1, "{at:?}");
        assert!((at[0] - Point3::ORIGIN).length() < 1e-9, "{at:?}");
    }
    let (step, fill) = step_and_fill(5.385e-4, false);
    assert_eq!(read(&step, &fill), []);
}
