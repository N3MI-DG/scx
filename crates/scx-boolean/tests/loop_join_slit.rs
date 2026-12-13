// Written for solidcorex. Apache-2.0.
//! A face whose two loops are joined across its surface's seam keeps no slit (row `PF3805`).
//!
//! A ball (radius 4 about `(11.5, 2.3, 6.2)`) through which a torus's tube (major 5, minor
//! 1.5 about `(5, 5, 5)`, the algebra suite's pool) passes whole: the tube's piece inside the
//! ball is a band round the tube, crossing the torus's seam along `u` (the tube's circle at
//! `+x`) and along `v` (its outer equator). The Boolean's trace leaves that piece as two
//! loops in the torus's uv, joined across two pieces of the `u` seam. The join at a shared
//! vertex (`one_loop`) moved the second loop by a period, which brought one seam piece's two
//! uses to one place: the band then lay on both sides of an edge that bounds nothing (a
//! `Slit`, with `VertexNotManifold` at its free end). The piece is now taken out, the other
//! seam piece staying as the band's cut, a period apart.
//!
//! Truth: the intersection and the difference are Feature and Full clean, no face uses an
//! edge twice at one place, and their volumes add up to the ball's. The same join made the
//! slits of the algebra suite's torus absorption cases: the torus united with its own
//! intersection with a box is the torus again, its volume `2 pi^2 R r^2`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn ball() -> Brep {
    made::sphere(
        &at([11.5, 2.3, 6.2]),
        Length::from_mm(4.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn torus() -> Brep {
    made::torus(
        &at([5.0, 5.0, 5.0]),
        Length::from_mm(5.0),
        Length::from_mm(1.5),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&at(o), size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn findings(b: &Brep, scope: Scope) -> Vec<Finding> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, scope).unwrap().list
}

fn clean(b: &Brep, what: &str) {
    for scope in [Scope::Feature, Scope::Full] {
        let found = findings(b, scope);
        assert!(found.is_empty(), "{what} {scope:?}: {found:?}");
    }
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

/// The ball's intersection with the torus and its difference, both orders of the
/// intersection: clean (no `Slit`, no `VertexNotManifold`), and the two pieces of the ball
/// add up to it.
#[test]
fn a_tube_band_joined_across_the_torus_seam_keeps_no_slit() {
    let (s, t) = (ball(), torus());
    let inside = run(&s, &t, BooleanOp::Intersect);
    clean(&inside, "ball ^ torus");
    let turned = run(&t, &s, BooleanOp::Intersect);
    clean(&turned, "torus ^ ball");
    let outside = run(&s, &t, BooleanOp::Subtract);
    clean(&outside, "ball - torus");
    let ball = 4.0 / 3.0 * PI * 64.0;
    let (vi, vt, vo) = (volume(&inside), volume(&turned), volume(&outside));
    assert!((vi - vt).abs() <= 1e-9 * ball, "{vi} vs {vt}");
    assert!(
        (vi + vo - ball).abs() <= 1e-9 * ball,
        "{vi} + {vo} vs {ball}"
    );
    // The band (the torus's piece) uses its `v` seam's piece twice a period apart and one
    // `u` seam piece as its cut; the other `u` seam piece is gone.
    assert_eq!(inside.faces().count(), 3);
    assert_eq!(inside.edges().count(), 6);
}

/// The torus united with its intersection with a box (the algebra suite's absorption), for
/// a box over the torus's `+x` side and one beside it on `x = 10`: the torus again, clean.
#[test]
fn a_torus_absorbing_its_own_piece_keeps_no_slit() {
    let t = torus();
    let torus = 2.0 * PI * PI * 5.0 * 1.5 * 1.5;
    for (what, b) in [
        ("boxA", block([0.0; 3], [10.0; 3])),
        ("abut", block([10.0, 0.0, 0.0], [5.0, 10.0, 10.0])),
    ] {
        let piece = run(&t, &b, BooleanOp::Intersect);
        let whole = run(&t, &piece, BooleanOp::Union);
        clean(&whole, &format!("torus u (torus ^ {what})"));
        let v = volume(&whole);
        assert!((v - torus).abs() <= 1e-9 * torus, "{what}: {v} vs {torus}");
        let again = run(&t, &run(&t, &b, BooleanOp::Union), BooleanOp::Intersect);
        clean(&again, &format!("torus ^ (torus u {what})"));
        let v = volume(&again);
        assert!((v - torus).abs() <= 1e-9 * torus, "{what}: {v} vs {torus}");
    }
}

/// A ball whose centre is on `x = 10` (the algebra suite's `sphereOnFace`).
fn ball_on_face() -> Brep {
    made::sphere(
        &at([10.0, 2.0, 6.0]),
        Length::from_mm(4.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The torus absorbing its piece with a box whose sides `x = 5` and `y = 5` run through the
/// torus's axis (the algebra suite's `flush`) and with `sphereOnFace`, both operand orders
/// of the outer union and intersection: the torus again, clean (row `PF3838`).
///
/// The piece's and the torus's faces lie on one surface, so the result is the torus's one
/// face with two loops: the piece's and the rest's, each across the `v` seam, sharing the
/// tube's circles at their ends. Joined at a corner of one and the diagonal corner of the
/// other, the face ran from one piece to the other through that vertex alone
/// (`VertexNotManifold`); joined along a shared circle, that circle goes and the face is
/// whole. The pin builds both clean, `2 pi^2 R r^2`.
#[test]
fn a_torus_absorbing_a_piece_across_both_seams_keeps_no_pinched_vertex() {
    let t = torus();
    let torus = 2.0 * PI * PI * 5.0 * 1.5 * 1.5;
    for (what, b) in [
        ("flush", block([5.0, 5.0, 0.0], [10.0; 3])),
        ("sphereOnFace", ball_on_face()),
    ] {
        let piece = run(&t, &b, BooleanOp::Intersect);
        let both = run(&t, &b, BooleanOp::Union);
        for (label, whole) in [
            ("torus u (torus ^ X)", run(&t, &piece, BooleanOp::Union)),
            ("(torus ^ X) u torus", run(&piece, &t, BooleanOp::Union)),
            ("torus ^ (torus u X)", run(&t, &both, BooleanOp::Intersect)),
            ("(torus u X) ^ torus", run(&both, &t, BooleanOp::Intersect)),
        ] {
            let label = label.replace('X', what);
            clean(&whole, &label);
            assert_eq!(whole.faces().count(), 1, "{label}");
            let v = volume(&whole);
            assert!((v - torus).abs() <= 1e-9 * torus, "{label}: {v} vs {torus}");
        }
    }
}
