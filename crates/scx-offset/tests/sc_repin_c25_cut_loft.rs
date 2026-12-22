// Written for solidcorex. Apache-2.0.
//! A lofted sheet cut along its sides thickens as the uncut one does (the pin's
//! `a_loft_cut_along_its_sides_thickens_with_the_uncut_ones_edge_tolerances`, solidcore
//! #33288): the cut adds edges but no error, since both sides of a cut edge move by the one
//! distance along the one normal.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_make::loft::{Leave, loft_sheet};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, thicken};
use scx_surface::{Plane, Surface};

/// The dome's sections (the pin's #23139 body): each the control points of a closed uniform
/// cubic spline, `[x, z]` on the plane at its y.
const DOME_SECTIONS: [(f64, [[f64; 2]; 16]); 4] = [
    (
        0.0,
        [
            [190.0, 0.0],
            [178.7738, 45.3765],
            [145.5368, 72.7684],
            [90.753, 89.3869],
            [0.0, 95.0],
            [-90.753, 89.3869],
            [-145.5368, 72.7684],
            [-178.7738, 45.3765],
            [-190.0, 0.0],
            [-178.7738, -35.8236],
            [-145.5368, -57.4487],
            [-90.753, -70.5686],
            [0.0, -75.0],
            [90.753, -70.5686],
            [145.5368, -57.4487],
            [178.7738, -35.8236],
        ],
    ),
    (
        66.0,
        [
            [200.0, 0.0],
            [188.1829, 47.7647],
            [153.1966, 76.5983],
            [95.5295, 94.0915],
            [0.0, 100.0],
            [-95.5295, 94.0915],
            [-153.1966, 76.5983],
            [-188.1829, 47.7647],
            [-200.0, 0.0],
            [-188.1829, -50.153],
            [-153.1966, -80.4282],
            [-95.5295, -98.796],
            [0.0, -105.0],
            [95.5295, -98.796],
            [153.1966, -80.4282],
            [188.1829, -50.153],
        ],
    ),
    (
        160.0,
        [
            [190.0, 0.0],
            [178.7738, 42.9883],
            [145.5368, 68.9385],
            [90.753, 84.6823],
            [0.0, 90.0],
            [-90.753, 84.6823],
            [-145.5368, 68.9385],
            [-178.7738, 42.9883],
            [-190.0, 0.0],
            [-178.7738, -47.7647],
            [-145.5368, -76.5983],
            [-90.753, -94.0915],
            [0.0, -100.0],
            [90.753, -94.0915],
            [145.5368, -76.5983],
            [178.7738, -47.7647],
        ],
    ),
    (
        240.0,
        [
            [150.0, 0.0],
            [141.1372, 33.4353],
            [114.8975, 53.6188],
            [71.6471, 65.864],
            [0.0, 70.0],
            [-71.6471, 65.864],
            [-114.8975, 53.6188],
            [-141.1372, 33.4353],
            [-150.0, 0.0],
            [-141.1372, -38.2118],
            [-114.8975, -61.2787],
            [-71.6471, -75.2732],
            [0.0, -80.0],
            [71.6471, -75.2732],
            [114.8975, -61.2787],
            [141.1372, -38.2118],
        ],
    ),
];

/// The closed uniform cubic spline of the control points `cvs` on the plane at `y`, as one
/// curve of its 16 Bezier pieces, each inner knot triple. It starts at the spline's point at
/// control point 2 and runs towards control point 1.
fn closed_spline(cvs: &[[f64; 2]; 16], y: f64) -> Vec<PatchSide> {
    let q = |j: usize| cvs[(18 - j % 16) % 16];
    let mix = |w: [f64; 3], p: [[f64; 2]; 3]| {
        let s = w[0] + w[1] + w[2];
        let c = |i: usize| (w[0] * p[0][i] + w[1] * p[1][i] + w[2] * p[2][i]) / s;
        [c(0), y, c(1)]
    };
    let mut points = Vec::new();
    for j in 0..16 {
        let p = [q(j + 15), q(j), q(j + 1)];
        points.push(mix([1.0, 4.0, 1.0], p));
        points.push(mix([0.0, 2.0, 1.0], p));
        points.push(mix([0.0, 1.0, 2.0], p));
    }
    points.push(points[0]);
    let mut knots = vec![0.0; 4];
    for i in 1..16 {
        knots.extend([f64::from(i); 3]);
    }
    knots.extend([16.0; 4]);
    let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    vec![PatchSide::new(
        Curve::Nurbs(curve.into()),
        Extent1d::new(0.0, 16.0).unwrap(),
    )]
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `sheet` (named `what`) thickened 3.2 inwards, a clean solid.
fn thickened(what: &str, sheet: &Brep) -> Brep {
    let how = Thicken::Toward {
        point: Point3::new(0.0, 120.0, 60.0),
        thickness: Length::from_mm(3.2),
    };
    let body = with_cx(|cx| thicken(sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    body
}

fn volume_of(b: &Brep) -> f64 {
    let (accuracy, mut budget) = (RelAccuracy::new(1e-8).unwrap(), Budget::unlimited());
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn area_of(b: &Brep) -> f64 {
    let (accuracy, mut budget) = (RelAccuracy::new(1e-8).unwrap(), Budget::unlimited());
    area(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How loosely `b`'s edges are held, in millimetres: the largest recorded edge accuracy, no
/// less than the document's resolution.
fn largest_edge_tolerance(b: &Brep) -> f64 {
    let zone = b.resolution().zone().mm();
    b.edges()
        .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
        .fold(zone, f64::max)
}

/// The dome cut by the plane z = 10, which follows no line of its net and ends on the sheet's
/// two free edges, both pieces kept. Thickened 3.2 inwards it is the uncut dome's wall: the
/// volumes agree within an edge tolerance over the sheet's area, and no edge is held more
/// loosely than the uncut dome's.
#[test]
#[ignore = "PF6545: the cut sheet is refused at an edge (Unsupported(Sheet(Edge))); the uncut one builds"]
fn a_loft_cut_along_its_sides_thickens_as_the_uncut_one() {
    let sections = DOME_SECTIONS.map(|(y, cvs)| closed_spline(&cvs, y));
    let dome = with_cx(|cx| loft_sheet(&sections, 3, [Leave::default(); 2], cx))
        .unwrap()
        .body;
    let level = Frame::new(
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plane = Surface::Plane(Plane::new(level));
    let faces: Vec<FaceId> = dome.faces().map(scx_brep::Face::id).collect();
    let cut = with_cx(|cx| split_faces(&dome, &faces, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body;
    assert!(cut.faces().len() > faces.len(), "the plane cuts the dome");

    let (uncut, parts) = (thickened("uncut", &dome), thickened("cut", &cut));
    let (loose, split) = (
        largest_edge_tolerance(&uncut),
        largest_edge_tolerance(&parts),
    );
    assert!(
        split <= 1.05 * loose,
        "edges held to {split:e} mm cut, {loose:e} mm uncut"
    );
    let (v, want) = (volume_of(&parts), volume_of(&uncut));
    let bound = split.max(loose) * area_of(&dome) + 2e-8 * want;
    assert!((v - want).abs() <= bound, "{v} vs {want}, bound {bound}");
}
