// Written for solidcorex. Apache-2.0.
//! The free-form path skin's two station rules (PF3626): Prove (and Defer) place one station
//! per degree of the tangent's turn plus every joint; Sample takes the pin's own stations
//! (`create_sweep_scale`: a station at every joint, each span halved to half the zone, ten
//! times coarser past the pin's 1000 points, a retry recorded owing `PinRetry`, RD90). Both
//! skins are sampled (`Owed::PathSkin`); each is held here to the closed-form volume.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PathSwept, PointPath, SpaceBezier, sweep_point_path};
use scx_planar::{Region, Segment};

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

/// An S-shaped path of `n` cubic spans, each a 30 degree turn of radius 1 (the cubic arc's
/// handles), alternating left and right, joined G1 in the plane z = 0; and its length.
fn s_path(n: usize) -> (Vec<PathSeg>, f64) {
    let turn = PI / 6.0;
    let h = 4.0 / 3.0 * fmath::tan(turn / 4.0);
    let (mut p, mut dir) = (Point3::ORIGIN, Vec3::X);
    let mut segs = Vec::new();
    let mut length = 0.0;
    for i in 0..n {
        let side = if i % 2 == 0 { 1.0 } else { -1.0 };
        let normal = Vec3::new(-dir.y, dir.x, 0.0) * side;
        let centre = p + normal;
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        let out = Vec3::new(
            dir.x * c - side * dir.y * s,
            side * dir.x * s + dir.y * c,
            0.0,
        );
        let q = centre + Vec3::new(out.y, -out.x, 0.0) * side;
        let span = SpaceBezier::cubic([p, p + dir * h, q - out * h, q]).unwrap();
        length += span.length().unwrap();
        segs.push(PathSeg::Bezier(span));
        (p, dir) = (q, out);
    }
    (segs, length)
}

fn sweep(segs: &[PathSeg], r: f64, proofs: Proofs) -> (Brep, PathSwept, Vec<Owed>) {
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs.to_vec())],
    };
    let plane = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    sweep_along(&path, &plane, r, proofs)
}

fn sweep_along(
    path: &PointPath,
    plane: &Frame,
    r: f64,
    proofs: Proofs,
) -> (Brep, PathSwept, Vec<Owed>) {
    let made = sweep_framed(path, plane, r, &PathFrame::Shaped(Shape::PLAIN), proofs);
    assert_eq!(made.1.basis, Some(skin()));
    made
}

fn skin() -> Basis {
    Basis::Sampled {
        owed: Owed::PathSkin,
    }
}

fn sweep_framed(
    path: &PointPath,
    plane: &Frame,
    r: f64,
    frame: &PathFrame,
    proofs: Proofs,
) -> (Brep, PathSwept, Vec<Owed>) {
    let disk = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mark = scratch.owed_mark();
    let made = {
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        sweep_point_path(&disk, plane, path, frame, &mut cx, &mut Budget::unlimited()).unwrap()
    };
    let owed = scratch.take_owed(mark).iter().map(|n| n.owed).collect();
    (made.body, made.faces, owed)
}

#[test]
fn sample_takes_the_pins_stations_and_prove_keeps_the_turn_rule() {
    // two spans, 60 degrees of turn: the turn rule's 16 stations at least, the pin's a
    // station at each joint and its halvings to 5e-6 of each span's chord
    let (segs, length) = s_path(2);
    let r = 0.2;
    let (pb, prove, powed) = sweep(&segs, r, Proofs::Prove);
    let (db, defer, _) = sweep(&segs, r, Proofs::Defer);
    let (sb, sample, sowed) = sweep(&segs, r, Proofs::Sample);
    assert_eq!(
        defer.stations, prove.stations,
        "Defer keeps Prove's stations"
    );
    assert_ne!(sample.stations, prove.stations);
    assert_eq!((prove.retried, sample.retried), (None, None));
    assert!(!powed.contains(&Owed::PinRetry) && !sowed.contains(&Owed::PinRetry));
    // Pappus: the disk stays square to a planar path below its least radius of curvature
    let want = PI * r * r * length;
    for (b, what) in [(&pb, "prove"), (&db, "defer"), (&sb, "sample")] {
        let v = volume(b);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "{what}: {v} against {want}"
        );
    }
}

/// PF3626: the pin's stations are the Sample arm of the decision site `PathStations`. Under
/// Prove and Defer the turn rule's stations run and nothing is owed for them; under Sample the
/// pin's run, and the body owes the decision (`Owed::PathStations`, noted before the arm
/// runs). Both tubes keep Pappus' volume to 1e-6.
#[test]
fn the_pins_stations_are_a_decision_marked_on_the_body() {
    let (segs, length) = s_path(2);
    let r = 0.2;
    let want = PI * r * r * length;
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let (b, _, owed) = sweep(&segs, r, proofs);
        let marked = owed.contains(&Owed::PathStations);
        assert_eq!(marked, proofs == Proofs::Sample, "{proofs:?}: {owed:?}");
        let v = volume(&b);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "{proofs:?}: {v} against {want}"
        );
    }
}

/// PF3626: the decision is the body's only where the pin's rule really places the stations
/// (a free-form span by laws with no twist and no end scale). A twisted free-form sweep, and
/// a lines-and-arcs sweep by shape laws through a corner (both on the skin, neither on the
/// pin's stations), carry no `PathStations` mark under Sample, though the sampled skin
/// (`PathSkin`) is marked as ever.
#[test]
fn the_decision_is_not_marked_where_the_pins_rule_does_not_place_the_stations() {
    let (segs, length) = s_path(2);
    let r = 0.2;
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let plane = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let twisted = PathFrame::Shaped(Shape {
        twist: 0.5,
        ..Shape::PLAIN
    });
    // two lines at a right angle by a profile turned about a fixed direction (shape laws
    // through a corner take the skin)
    let corner = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            PathSeg::Line {
                a: Point3::ORIGIN,
                b: Point3::new(4.0, 0.0, 0.0),
            },
            PathSeg::Line {
                a: Point3::new(4.0, 0.0, 0.0),
                b: Point3::new(4.0, 4.0, 0.0),
            },
        ])],
    };
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let directed = PathFrame::Shaped(Shape {
        orientation: scx_make::Orientation::Direction {
            along: scx_num::vector3d::UnitVec3::checked(Vec3::new(h, 0.0, h)).unwrap(),
            least_sine: 1e-3,
        },
        ..Shape::PLAIN
    });
    for (path, frame, length) in [(&path, &twisted, length), (&corner, &directed, 8.0)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (b, swept, owed) = sweep_framed(path, &plane, r, frame, proofs);
            assert_eq!(swept.basis, Some(skin()), "{proofs:?}: on the skin");
            assert!(!owed.contains(&Owed::PathStations), "{proofs:?}: {owed:?}");
            let want = PI * r * r * length;
            let v = volume(&b);
            assert!(
                (v - want).abs() <= 1e-6 * want,
                "{proofs:?}: {v} against {want}"
            );
        }
    }
}

#[test]
fn past_the_pins_thousand_points_sample_coarsens_and_owes_the_retry() {
    // twelve 30 degree spans of radius 1: at 5e-6 each takes about 128 chords (past the
    // pin's 1000 points), at ten times that about 40
    let (segs, length) = s_path(12);
    let r = 0.2;
    let (_, prove, powed) = sweep(&segs, r, Proofs::Prove);
    let (sb, sample, sowed) = sweep(&segs, r, Proofs::Sample);
    assert_eq!(prove.retried, None);
    assert!(!powed.contains(&Owed::PinRetry));
    assert_eq!(sample.retried, Some(Owed::PinRetry));
    assert!(sowed.contains(&Owed::PinRetry), "{sowed:?}");
    assert!(sample.stations <= 1001, "{}", sample.stations);
    let want = PI * r * r * length;
    let v = volume(&sb);
    assert!((v - want).abs() <= 1e-6 * want, "{v} against {want}");
}

/// PF3665: the pin skins each of its straight and curved runs on its own (`sweep_scale`), so
/// its walls are cut where a line runs on into an arc; one skin through its stations there (a
/// few long chords beside many short ones) strayed from the sweep by -1.2e-5 of the volume. A
/// disc of radius 1.54 square to a line of 3 run on into a quarter arc of radius 5 (each a
/// cubic span) under Sample has Pappus' volume to 1e-8, its wall one face per run as the pin's
/// (two walls and two caps; the pin's volume 80.876895045672, -3e-8); Prove's one skin
/// through its even stations keeps one wall, its volume within 1.2e-7 (unchanged here).
#[test]
fn sample_cuts_the_wall_where_the_pins_runs_meet() {
    let (rho, h) = (5.0, 4.0 / 3.0 * fmath::tan(PI / 8.0) * 5.0);
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let segs = vec![
        PathSeg::Bezier(
            SpaceBezier::cubic([p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0), p(3.0, 0.0)]).unwrap(),
        ),
        PathSeg::Bezier(
            SpaceBezier::cubic([
                p(3.0, 0.0),
                p(3.0 + h, 0.0),
                p(3.0 + rho, rho - h),
                p(3.0 + rho, rho),
            ])
            .unwrap(),
        ),
    ];
    let length: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
    let r = 1.54;
    let want = PI * r * r * length;
    let (sb, sample, _) = sweep(&segs, r, Proofs::Sample);
    let (pb, prove, _) = sweep(&segs, r, Proofs::Prove);
    assert_ne!(sample.stations, prove.stations);
    assert_eq!((sb.faces().len(), pb.faces().len()), (4, 3));
    for (b, what, within) in [(&sb, "sample", 1e-8), (&pb, "prove", 2e-7)] {
        let v = volume(b);
        assert!(
            (v - want).abs() <= within * want,
            "{what}: {v} against {want}"
        );
    }
}

/// PF3665: a closed path that closes on a corner (up a line of 10, then a cubic over and back
/// to its start) is one run from the closing mitre round to it, whose skin cannot be cut where
/// it comes back onto its first section; under Sample it is split at the pin's run joint
/// into two runs stitched there, as at a corner. A disc of radius 0.5 keeps the volume
/// `pi r^2 L` to 1e-6 (one skin through the pin's stations: +3.7e-6). The pin refuses this
/// sweep (`NotSolid`).
#[test]
fn sample_splits_a_run_closing_on_its_corner_at_the_pins_run_joint() {
    let back = SpaceBezier::cubic([
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(0.0, 0.0, 20.0),
        Point3::new(12.0, 0.0, 0.0),
        Point3::ORIGIN,
    ])
    .unwrap();
    let up = PathSeg::Line {
        a: Point3::ORIGIN,
        b: Point3::new(0.0, 0.0, 10.0),
    };
    let length = 10.0 + PathSeg::Bezier(back).length().unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![up, PathSeg::Bezier(back)])],
    };
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let r = 0.5;
    let want = PI * r * r * length;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (b, _, _) = sweep_along(&path, &plane, r, proofs);
        let v = volume(&b);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "{proofs:?}: {v} against {want}"
        );
    }
}
