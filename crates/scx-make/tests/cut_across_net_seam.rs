// Written for solidcorex. Apache-2.0.
//! A cut through a face that runs across the cut of a closed net (row `PF3595`). The net is
//! a straight barrel about `z` over a square of side 10 with rounded corners, closed (so
//! periodic) in `u` with its cut where the right side meets a corner; the solid is the prism
//! on the lower half of that side and the corner, closed by a flat face on their chord, so
//! its curved face runs over one span each side of the cut. A block pierces
//! the right side, in the face's part below the cut: its edges along `x` cross the curved
//! face there.
//!
//! An aircraft's fuselage skin was such a face (its box `u` in `[-0.28, 0.28]` on a net
//! periodic over `[0, 1]`): the edge-face test read only the part of the face's box inside
//! the net's domain, met no edge below the cut, and a section ending at such an edge was
//! refused `Defect(LooseSection)`, and a point test's ray out through the face's part past the
//! domain met nothing, so a union kept a block inside the solid as a second lump (row
//! `PF4297`). Every volume is a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_curve::{Curve, Line};
use scx_make::{BodyKind, Span, SplineBody, SplineEdge, SplineFace, extrude, spline_body};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

/// The section's control points but the last, which is the first: a quadratic span for each
/// half side and each rounded corner, from `(5, 2)`, where the right side meets the corner.
const SECTION: [[f64; 2]; 16] = [
    [5.0, 2.0],
    [5.0, 5.0],
    [2.0, 5.0],
    [0.0, 5.0],
    [-2.0, 5.0],
    [-5.0, 5.0],
    [-5.0, 2.0],
    [-5.0, 0.0],
    [-5.0, -2.0],
    [-5.0, -5.0],
    [-2.0, -5.0],
    [0.0, -5.0],
    [2.0, -5.0],
    [5.0, -5.0],
    [5.0, -2.0],
    [5.0, 0.0],
];
const HEIGHT: f64 = 10.0;

/// Eight quadratic spans.
fn around() -> KnotVector {
    let inner = (1..8).flat_map(|k| [f64::from(k); 2]);
    let knots = [0.0; 3].into_iter().chain(inner).chain([8.0; 3]);
    KnotVector::new(2, knots.collect()).unwrap()
}

/// The section's points from the `from`th round to it again.
fn ring(from: usize) -> impl Iterator<Item = [f64; 2]> {
    (0..=16).map(move |k| SECTION[(from + k) % 16])
}

/// The barrel, cut at the section's start, periodic in `u`, turned a half turn about `z`
/// where `turn` is -1 (every `x` and `y` times `turn`).
fn barrel(turn: f64) -> NurbsSurface<3> {
    let pts = ring(0).flat_map(|[x, y]| [[turn * x, turn * y, 0.0], [turn * x, turn * y, HEIGHT]]);
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(around(), up, Net::new(17, 2, pts.collect()).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
}

/// The prism from `(5, -2)` up the right side, round the corner to `(2, 5)` and back along
/// the chord: area 9 (the triangle 6 and the corner's parabolic segment 3), volume 90; turned
/// a half turn about `z` where `turn` is -1, as [`barrel`].
fn prism(turn: f64) -> Brep {
    let (a, b) = ([5.0, -2.0], [2.0, 5.0]);
    let at = |[x, y]: [f64; 2], z: f64| Point3::new(turn * x, turn * y, z);
    let arc = |z: f64| {
        let pts = ring(14).map(|[x, y]| [turn * x, turn * y, z]).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(around(), pts, None).unwrap()))
    };
    let line = |p: Point3, q: Point3| Curve::Line(Line::new(p, q - p).unwrap());
    let edge = |curve, to: f64, ends| SplineEdge {
        curve,
        interval: Extent1d::new(0.0, to).unwrap(),
        ends,
        accuracy: None,
    };
    let points = vec![at(a, 0.0), at(b, 0.0), at(b, HEIGHT), at(a, HEIGHT)];
    let edges = vec![
        edge(arc(0.0), 2.0, [0, 1]),
        edge(line(points[1], points[2]), 1.0, [1, 2]),
        edge(arc(HEIGHT), 2.0, [3, 2]),
        edge(line(points[0], points[3]), 1.0, [0, 3]),
        edge(line(points[1], points[0]), 1.0, [1, 0]),
        edge(line(points[2], points[3]), 1.0, [2, 3]),
    ];
    let plane =
        |o: Point3, z: Vec3, x: Vec3| Surface::Plane(Plane::new(Frame::new(o, z, x).unwrap()));
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let face = |surface, loops| SplineFace {
        surface,
        front: f,
        loops: vec![loops],
        pcurves: Vec::new(),
    };
    let out = Vec3::new(-7.0 * turn, -3.0 * turn, 0.0);
    let east = Vec3::new(turn, 0.0, 0.0);
    let body = SplineBody {
        collapsed: Vec::new(),
        faces: vec![
            face(
                Surface::Nurbs(Arc::new(barrel(turn))),
                vec![(0, f), (1, f), (2, r), (3, r)],
            ),
            face(
                plane(points[0], Vec3::new(0.0, 0.0, -1.0), east),
                vec![(4, r), (0, r)],
            ),
            face(
                plane(points[3], Vec3::new(0.0, 0.0, 1.0), east),
                vec![(2, f), (5, f)],
            ),
            face(
                plane(points[1], out, Vec3::new(3.0 * turn, -7.0 * turn, 0.0)),
                vec![(4, f), (3, f), (5, r), (1, r)],
            ),
        ],
        points,
        edges,
        kind: BodyKind::Solid,
    };
    let doc = Document::default();
    spline_body(&body, &PlainCx::new().cx(&doc)).unwrap().body
}

/// Where the block starts in `x`: right of the chord, which is at `x = 4.57` at `y = -1`.
const X0: f64 = 4.8;

/// The block `x` in `[X0, 6]`, `y` in `ys`, `z` in `[3, 7]`.
fn block(ys: [f64; 2]) -> Brep {
    boxed([X0, 6.0], ys, 1.0)
}

/// The block `x` in `xs`, `y` in `ys`, `z` in `[3, 7]`, turned a half turn about `z` where
/// `turn` is -1.
fn boxed(xs: [f64; 2], ys: [f64; 2], turn: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(turn * x, turn * y);
    let c = [
        p(xs[0], ys[0]),
        p(xs[1], ys[0]),
        p(xs[1], ys[1]),
        p(xs[0], ys[1]),
    ];
    let outer = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(3.0), Length::from_mm(7.0));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A solid, clean under the full check.
fn solid(body: &Brep) {
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    scx_check::contract(body, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{got}, want {want}");
}

/// The prism's curved face runs across the net's cut: the face's box is two spans wide, one
/// each side of a whole period (`[7, 9]` as built).
#[test]
fn the_prisms_curved_face_runs_across_the_nets_cut() {
    let body = prism(1.0);
    solid(&body);
    near(volume(&body), 90.0);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap();
    let uv = wall.uv_box().unwrap();
    let period = |x: f64| (x / 8.0).floor();
    assert!(period(uv.min().x) < period(uv.max().x), "{uv:?}");
}

/// The area of the corner's part with `x >= X0` and `y <= 3`: on the corner
/// `(x, y) = (5 - 3 s^2, 2 + 6 s - 3 s^2)`, `y = 3` at `s1 = 1 - sqrt(2/3)` (where
/// `x = 4.9 > X0`), and the area is the integral of `(x - X0) dy` from 0 to `s1`.
fn corner_part() -> f64 {
    let (s, c) = (1.0 - (2.0_f64 / 3.0).sqrt(), 5.0 - X0);
    6.0 * c * s - 3.0 * c * s * s - 6.0 * s.powi(3) + 4.5 * s.powi(4)
}

/// A block through the side below the cut is cut out of the prism: `(5 - X0) x 2 x 4` of it is
/// inside. One across the cut too (`y` in `[-1, 3]`, the cut at `y = 2`): the side's
/// `(5 - X0) x 3` and the corner's part, 4 high.
#[test]
fn a_block_through_the_face_below_the_nets_cut_is_cut_out() {
    let body = prism(1.0);
    let side = 5.0 - X0;
    for (ys, inside) in [
        ([-1.0, 1.0], side * 2.0 * 4.0),
        ([-1.0, 3.0], 4.0 * (side * 3.0 + corner_part())),
    ] {
        let doc = Document::default();
        let cut = boolean(
            &body,
            &block(ys),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_or_else(|e| panic!("{ys:?}: {e:?}"))
        .body;
        solid(&cut);
        near(volume(&cut), 90.0 - inside);
    }
}

/// A block wholly inside the prism, beside its curved face, is absorbed by a union: the prism
/// comes back whole, one lump of volume 90 (row `PF4297`). Beside the right side (`y` in
/// `[-1, 1]`, the face's span inside the net's domain) and in the corner (`y` in `[2.2, 2.8]`,
/// the span past the domain's end, the net's first span again), each as built and turned a half
/// turn about `z`, so the point test's rays leave through other faces. No section bounds the
/// block, so the union classifies it by a point test against the prism; where the edge-face
/// search read only the face's part inside the net's domain, a ray out through the corner span
/// met nothing, the block read as outside, and the union kept it as a second lump with its skin
/// in the outside region. An aircraft's fuselage skin did this to the pads joined beside it
/// (SolidCraft's -y pad boxes, absorbed only on the +y side); `PF3595` fixed the search.
#[test]
fn a_block_inside_beside_the_face_across_the_nets_cut_is_absorbed() {
    for turn in [1.0, -1.0] {
        let body = prism(turn);
        for (xs, ys) in [([4.6, 4.95], [-1.0, 1.0]), ([4.6, 4.8], [2.2, 2.8])] {
            let doc = Document::default();
            let joined = boolean(
                &body,
                &boxed(xs, ys, turn),
                BooleanOp::Union,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap_or_else(|e| panic!("{turn} {ys:?}: {e:?}"))
            .body;
            assert_eq!(
                joined.faces().count(),
                body.faces().count(),
                "{turn} {ys:?}"
            );
            let solids = joined.regions().filter(|r| r.is_solid()).count();
            assert_eq!((solids, joined.shells().count()), (1, 2), "{turn} {ys:?}");
            solid(&joined);
            near(volume(&joined), 90.0);
        }
    }
}
