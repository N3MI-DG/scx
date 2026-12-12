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
    let h = 4.0 / 3.0 * (turn / 4.0).tan();
    let (mut p, mut dir) = (Point3::ORIGIN, Vec3::X);
    let mut segs = Vec::new();
    let mut length = 0.0;
    for i in 0..n {
        let side = if i % 2 == 0 { 1.0 } else { -1.0 };
        let normal = Vec3::new(-dir.y, dir.x, 0.0) * side;
        let centre = p + normal;
        let (c, s) = (turn.cos(), turn.sin());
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
        sweep_point_path(
            &disk,
            &plane,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut cx,
            &mut Budget::unlimited(),
        )
        .unwrap()
    };
    let owed = scratch.take_owed(mark).iter().map(|n| n.owed).collect();
    assert_eq!(
        made.faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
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
