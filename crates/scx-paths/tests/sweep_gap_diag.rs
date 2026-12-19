// Written for solidcorex. Apache-2.0.
//! Row `PF5847` (diagnosis of PF5846 gap 2, the start check on chord chains): a quarter circle of
//! radius 10 swept by a circle of radius 0.5, as 32 `Piece::Line` chords and as one NURBS arc
//! read by `curve_segs` (the core of `edge_segs`), through both entry points (`scx_make::sweep`
//! direct, `scx_paths::sweep_point_path` the feature route).
//!
//! What it records (the chords turn `pi / 64` at each of 31 corners, so the first chord leaves the
//! arc's tangent at the start by `pi / 128`):
//!
//! - The check is `Refusal::Placement`'s `tilt`, the length of the difference of two unit
//!   vectors, `2 sin(pi / 256) = 0.02454307657`, not the angle `pi / 128 = 0.02454369261`.
//! - A plain sweep (`Shape::PLAIN`) carries a profile at any lean rigidly (PF2693): both frames
//!   build on both entry points, the lean only scaling the section square to the path by
//!   `cos(pi / 128)`.
//! - A twist is a shape law. Direct, the chord chain is `NeedsKind::ProceduralSweep` for both
//!   frames. By the feature route a frame square to the first chord builds on the skin (33
//!   stations, sampled `Owed::PathSkin`), and a frame square to the true tangent is
//!   `Refusal::Placement` with that tilt: the profile is square to the spline, not to the path
//!   that was passed. The same quarter as one arc (`PathSeg::Arc`, which `curve_segs` reads
//!   from the NURBS) builds either way, exactly, on the procedural walls.
//!
//! The frame law of each case is named in its test; the route is read from `stations` and
//! `basis` of what was made.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{
    Made, MakeError, Orientation, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, Unsupported,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};

const R: f64 = 10.0;
const CHORDS: usize = 32;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn profile() -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 0.5, Sense::Forward)],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap()
}

/// The quarter circle of radius 10 about the origin from (10, 0, 0) to (0, 10, 0) as 32 chords.
fn chord_points() -> Vec<Point3> {
    (0..=CHORDS)
        .map(|i| {
            let a = FRAC_PI_2 * i as f64 / CHORDS as f64;
            Point3::new(R * fmath::cos(a), R * fmath::sin(a), 0.0)
        })
        .collect()
}

fn chord_pieces() -> Vec<Piece> {
    chord_points()
        .windows(2)
        .map(|w| Piece::Line {
            from: w[0],
            to: w[1],
        })
        .collect()
}

fn plane_at_start(z: Vec3) -> Frame {
    Frame::new(Point3::new(R, 0.0, 0.0), z, Vec3::Z).unwrap()
}

fn nurbs_quarter() -> scx_curve::Curve {
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let wire = NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        vec![[R, 0.0, 0.0], [R, R, 0.0], [0.0, R, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    scx_curve::Curve::Nurbs(Arc::new(wire))
}

/// `2 sin(pi / 256)`: the length of the difference of the unit tangents of the first chord and
/// of the arc at the start, half a chord's turn `pi / 64` apart.
fn half_turn_tilt() -> f64 {
    2.0 * fmath::sin(PI / 256.0)
}

fn twist() -> Shape {
    Shape {
        orientation: Orientation::Perpendicular,
        twist: 0.1,
        end_scale: 1.0,
    }
}

fn chord_length() -> f64 {
    CHORDS as f64 * 2.0 * R * fmath::sin(PI / 128.0)
}

fn first_chord() -> Vec3 {
    *(chord_points()[1] - chord_points()[0])
        .normalized()
        .unwrap()
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn chord_path() -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Exact(chord_pieces())],
    }
}

fn feature(path: &PointPath, z: Vec3, shape: Shape) -> Result<Made<PathSwept>, PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            &profile(),
            &plane_at_start(z),
            path,
            &PathFrame::Shaped(shape),
            cx,
            &mut Budget::unlimited(),
        )
    })
}

fn direct(z: Vec3, shape: Shape) -> Result<Made<SweepFaces>, MakeError> {
    let path = Path::new(&chord_pieces(), Document::default().resolution()).unwrap();
    run(|cx| {
        scx_make::sweep(
            &profile(),
            &plane_at_start(z),
            &path,
            &PathFrame::Shaped(shape),
            cx,
        )
    })
}

/// Frame law: plain (perpendicular, no twist, scale 1). Route: both entry points sweep the chain
/// exactly, a wall per chord (`walls` has 32 entries, no stations, no sampled basis), mitred at
/// the 31 corners: 32 walls and 2 caps. A frame square to the first chord gives `A L`
/// (`A = pi r^2`, `L` the chain's length; each mitred chord is a cylinder cut by planes, whose
/// volume is its area times its axis length). A frame square to the true tangent leans by
/// `pi / 128` from every chord's section, which scales the section square to the path by
/// `cos(pi / 128)`: `A L cos(pi / 128)`.
#[test]
fn a_plain_sweep_of_chords_builds_with_either_frame() {
    let area = PI * 0.25;
    for (what, z, lean) in [
        ("square to the first chord", first_chord(), 1.0),
        (
            "square to the true tangent",
            Vec3::Y,
            fmath::cos(PI / 128.0),
        ),
    ] {
        let want = area * chord_length() * lean;
        let made = direct(z, Shape::PLAIN).unwrap_or_else(|e| panic!("direct, {what}: {e:?}"));
        assert_eq!(made.faces.walls.len(), CHORDS, "direct, {what}");
        assert_eq!(made.faces.basis, None, "direct, {what}");
        assert_eq!(made.body.faces().len(), CHORDS + 2, "direct, {what}");
        near(volume(&made.body), want, 1e-9, &format!("direct, {what}"));
        let made = feature(&chord_path(), z, Shape::PLAIN)
            .unwrap_or_else(|e| panic!("feature, {what}: {e:?}"));
        assert_eq!(made.faces.stations, 0, "feature, {what}");
        assert_eq!(made.faces.basis, None, "feature, {what}");
        assert_eq!(made.body.faces().len(), CHORDS + 2, "feature, {what}");
        near(volume(&made.body), want, 1e-9, &format!("feature, {what}"));
    }
}

/// Frame law: perpendicular with a twist of 0.1 rad. Direct: `NeedsKind` (procedural sweep) for
/// both frames, the lower route's refusal. Feature: the frame from the first chord builds on the
/// skin (33 stations, `Basis::Sampled` `Owed::PathSkin`, 32 walls and 2 caps, volume within 1e-5
/// of `A L`: nothing bounds a sampled skin, so this is a sanity bound); the frame square to the
/// true tangent is `Refusal::Placement` with `tilt = 2 sin(pi / 256)`, not `pi / 128`.
#[test]
fn a_twist_on_chords_starts_from_the_first_chord_not_the_true_tangent() {
    for z in [first_chord(), Vec3::Y] {
        let e = direct(z, twist()).unwrap_err();
        assert!(
            matches!(&e, MakeError::Unsupported(Unsupported::NeedsKind { .. })),
            "{e:?}"
        );
        assert!(format!("{e:?}").contains("ProceduralSweep"), "{e:?}");
    }
    let made = feature(&chord_path(), first_chord(), twist()).unwrap();
    assert_eq!(made.faces.stations, CHORDS + 1);
    assert_eq!(
        made.faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    assert_eq!(made.body.faces().len(), CHORDS + 2);
    near(
        volume(&made.body),
        PI * 0.25 * chord_length(),
        1e-5,
        "skin of the chord chain",
    );
    let e = feature(&chord_path(), Vec3::Y, twist()).unwrap_err();
    let PathSweepCause::Make(MakeError::Refused(Refusal::Placement { offset, tilt })) = e else {
        panic!("{e:?}");
    };
    assert!(offset <= 1e-9, "offset {offset}");
    assert!(
        (tilt - half_turn_tilt()).abs() <= 1e-12,
        "tilt {tilt} against 2 sin(pi / 256) = {}",
        half_turn_tilt()
    );
    assert!(
        (tilt - PI / 128.0).abs() > 1e-7,
        "the tilt is a unit-vector distance, not the angle pi / 128"
    );
}

/// The quarter as one NURBS arc: `curve_segs` reads the rational quadratic as one `PathSeg::Arc`
/// of a quarter turn about z through the origin, and a profile square to its true tangent builds
/// by the feature route, plain or twisted, exactly (no stations, no sampled basis) on the
/// procedural walls: 1 wall and 2 caps, `V = pi r^2 pi R / 2` (Pappus).
#[test]
fn the_same_quarter_as_one_arc_builds_with_the_true_tangent() {
    let res = Document::default().resolution();
    let segs = scx_paths::curve_segs(&nurbs_quarter(), [0.0, 1.0], res).unwrap();
    let [
        PathSeg::Arc {
            a,
            centre,
            axis,
            angle,
        },
    ] = segs.as_slice()
    else {
        panic!("not one arc: {segs:?}");
    };
    assert!(a.distance(Point3::new(R, 0.0, 0.0)) <= 1e-9, "{a:?}");
    assert!(centre.distance(Point3::ORIGIN) <= 1e-9, "{centre:?}");
    assert!(axis.cross(Vec3::Z).length() <= 1e-12, "{axis:?}");
    assert!((angle - FRAC_PI_2).abs() <= 1e-12, "{angle}");
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    for (what, shape) in [("plain", Shape::PLAIN), ("twist 0.1", twist())] {
        let made = feature(&path, Vec3::Y, shape).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(made.faces.stations, 0, "{what}");
        assert_eq!(made.faces.basis, None, "{what}");
        assert_eq!(made.body.faces().len(), 3, "{what}");
        near(volume(&made.body), PI * 0.25 * (PI * R / 2.0), 1e-9, what);
    }
}

/// Row `PF5849` (from this row's cases): the same circle tilted `pi / 128` from the path's start
/// tangent under an end scale of 0.8 (no twist), was refused `PathSweepCause::Segment` on the
/// feature route both ways: the chord chain with the frame square to the true tangent, and the
/// arc with the frame square to the first chord. The end scale sizes only the part of the
/// profile square to the start tangent (the pin's `controlled_stations`), so the sections are
/// the circle's affine images, ellipses, which the skin holds as halves. The volume is the
/// untilted one times `cos(pi / 128)` (the section square to the path is the circle's
/// projection, scaled by `k` every way; the centroid stays on the path): `A L cos(pi / 128)
/// (1 + k + k^2) / 3`, `A = pi r^2`, with the chain's length or the arc's. The pin (KS
/// `sweep_with`, app fixes on) builds the arc at 10.031075723155972 (this law's 10.0310757251)
/// and fails the chord chain in its corner boolean (`SMLib sweep corner`, a radial sector
/// search finding no face use); untilted it builds the chain at 10.033090426667147.
#[test]
fn a_tilted_circle_under_an_end_scale_keeps_its_lean() {
    let k = 0.8;
    let scaled = Shape {
        orientation: Orientation::Perpendicular,
        twist: 0.0,
        end_scale: k,
    };
    let law = fmath::cos(PI / 128.0) * (1.0 + k + k * k) / 3.0;
    let made = feature(&chord_path(), Vec3::Y, scaled).unwrap();
    assert_eq!(made.faces.stations, CHORDS + 1);
    assert_eq!(
        made.faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    near(
        volume(&made.body),
        PI * 0.25 * chord_length() * law,
        1e-5,
        "the chord chain, square to the true tangent",
    );
    let res = Document::default().resolution();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(
            scx_paths::curve_segs(&nurbs_quarter(), [0.0, 1.0], res).unwrap(),
        )],
    };
    let made = feature(&path, first_chord(), scaled).unwrap();
    assert_eq!(made.faces.stations, 0);
    assert_eq!(made.faces.basis, None);
    assert_eq!(made.body.faces().len(), 3);
    near(
        volume(&made.body),
        PI * 0.25 * (PI * R / 2.0) * law,
        1e-9,
        "the arc, square to the first chord",
    );
}
