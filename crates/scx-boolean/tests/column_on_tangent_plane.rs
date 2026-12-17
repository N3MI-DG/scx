// Written for solidcorex. Apache-2.0.
//! A column standing on the plane tangent to a large cylinder's side, cut into the cylinder's
//! solid, then taken out of a countersink's tool (SolidCraft's countersunk hole on a plane
//! tangent to a cylinder, its hole run on clearing: PF5141). The column's front rim lies in the
//! plane and touches the side at its two points on the tangent line; its seam is beside them.
//! The rounding of the side at radius 1000 leaves a dip `1.7e-13` deep at each touch, so the
//! section of the column's wall with the side runs on past the rim's touch by `1.84e-5` either
//! way. Before PF5141 one piece of that section ended at the touch, recording the spread, and
//! the other ended at points of its own `1.84e-5` the other way: the rim's piece between them
//! was an edge inside its own end's record, which the countersink then refused
//! (`VerticesWithinCoincidence`). The point made within the touch's spread is now the touch.
#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::cos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cone, cylinder, extrude};

/// The column's and the countersink's radius at the plane, the column's depth, the
/// countersink's depth (90 degrees: its radius shrinks by its depth) and the length of its
/// opening past the plane.
const R: f64 = 6.2;
const COLUMN: f64 = 3.346;
const DEPTH: f64 = 3.23;
const OPEN: f64 = 3.432_325_144_182_856;

/// The side's outward normal at -60.95 degrees (`cos`, `sin`), and the touch point at z -20.
const U: Vec3 = Vec3::new(0.485_572_685_227_275_2, -0.874_196_297_956_685_2, 0.0);
const AT: Point3 = Point3::new(485.572_685_227_275_2, -874.196_297_956_685_2, -20.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The ring sector between radii 988 and 1000 from -63 to -45 degrees, z -85 to 5.
fn sector(doc: Document) -> Brep {
    let (ro, ri) = (1000.0, 988.0);
    let (c0, s0) = (0.453_990_499_739_546_86_f64, -0.891_006_524_188_367_9_f64);
    let (c1, s1) = (FRAC_1_SQRT_2, -FRAC_1_SQRT_2);
    let p = Point2::new;
    let o = p(0.0, 0.0);
    let segs = vec![
        Segment::arc(o, p(ro * c0, ro * s0), p(ro * c1, ro * s1), Sense::Forward),
        Segment::line(p(ro * c1, ro * s1), p(ri * c1, ri * s1)),
        Segment::arc(o, p(ri * c1, ri * s1), p(ri * c0, ri * s0), Sense::Reversed),
        Segment::line(p(ri * c0, ri * s0), p(ro * c0, ro * s0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(-85.0), mm(5.0)), &doc)
        .unwrap()
        .body
}

/// The column: a disc of radius `R` on the tangent plane, `COLUMN` deep into the sector, its
/// seam across the tangent line.
fn column(doc: Document) -> Brep {
    let across = Vec3::new(U.y, -U.x, 0.0);
    cylinder(
        &Frame::new(AT, -U, across).unwrap(),
        mm(R),
        mm(COLUMN),
        &doc,
    )
    .unwrap()
    .body
}

/// The countersink's tool at the touch: the cone into the sector, and its opening out of it.
fn countersink(doc: Document) -> Brep {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let head = cone(
        &Frame::new(AT, -U, z).unwrap(),
        [mm(R), mm(R - DEPTH)],
        mm(DEPTH),
        &doc,
    )
    .unwrap()
    .body;
    let open = cylinder(&Frame::new(AT, U, z).unwrap(), mm(R), mm(OPEN), &doc)
        .unwrap()
        .body;
    boolean(&head, &open, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Over the disc of radius `R` on the plane, by the midpoint rule in polar coordinates: the
/// integral of `depth(rho)` less the side's depth under the plane at `y` across the tangent
/// line, `1000 - sqrt(1000^2 - y^2)`, where positive.
fn under_the_side(depth: impl Fn(f64) -> f64) -> f64 {
    let n = 600;
    let (dr, dt) = (R / f64::from(n), TAU / f64::from(n));
    let mut sum = 0.0;
    for i in 0..n {
        let rho = (f64::from(i) + 0.5) * dr;
        for j in 0..n {
            let y = rho * cos((f64::from(j) + 0.5) * dt);
            let under = 1000.0 - (1000.0_f64 * 1000.0 - y * y).sqrt();
            sum += (depth(rho) - under).max(0.0) * rho * dr * dt;
        }
    }
    sum
}

fn full_clean(body: &Brep, doc: Document, what: &str) {
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

#[test]
fn a_column_on_a_plane_tangent_to_a_large_cylinder_leaves_no_vertex_inside_another() {
    let doc = Document::default();
    let piece = boolean(
        &sector(doc),
        &column(doc),
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    full_clean(&piece, doc, "the piece");
    // No vertex stands within another's record (and the zone): the rim's piece between the
    // touch and a point made in its spread is gone.
    let zone = doc.resolution().zone().mm();
    let acc = |v: &scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |a| a.acc.length().mm());
    let vs: Vec<_> = piece.vertices().collect();
    for (i, v) in vs.iter().enumerate() {
        for w in vs.iter().skip(i + 1) {
            let d = v.point().distance(w.point());
            assert!(
                d > zone + acc(v).max(acc(w)),
                "{:?} and {:?} {d} apart",
                v.id(),
                w.id()
            );
        }
    }
    let truth = under_the_side(|_| COLUMN);
    let v = volume(&piece);
    assert!(
        (v - truth).abs() < 1e-3,
        "piece {v}, the column less the sliver {truth}"
    );
    // The countersink less the piece: the tool less the part of its frustum under the side.
    let tool = countersink(doc);
    let cut = boolean(
        &tool,
        &piece,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    full_clean(&cut, doc, "the cut");
    let frustum = PI * DEPTH / 3.0 * (R * R + R * (R - DEPTH) + (R - DEPTH) * (R - DEPTH));
    let open = PI * R * R * OPEN;
    let truth = frustum + open - under_the_side(|rho| (R - rho).min(DEPTH));
    let v = volume(&cut);
    assert!(
        (v - truth).abs() < 1e-3,
        "cut {v}, the tool less the frustum under the side {truth}"
    );
}
