// Written for solidcorex. Apache-2.0.
//! Offset Face at corners of three curved faces, and of a pin through a ball (the pin's
//! #33543 tests, `solidcore-ops` `offset/tests.rs`; row PF4853): three balls that overlap,
//! a pin, a ball and a ring that overlap, a pin whose seam a ball moves across, and a pin
//! that parts a ball's face. Each is moved and checked against the part made again at its
//! new radius (the pin's volume bound), and the checker's `Solid`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's `rel`: the difference over the larger of `b` and 1.
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

/// A frame at `o` with axis `z` and seam direction `x`.
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The pin's default frame: axis +Z, seam +X.
fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&at(o), mm(r), cx).unwrap().body)
}

fn ring(o: [f64; 3], major: f64, minor: f64) -> Brep {
    with_cx(|cx| {
        scx_make::torus(&at(o), mm(major), mm(minor), cx)
            .unwrap()
            .body
    })
}

fn pin(f: &Frame, r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(f, mm(r), mm(h), cx).unwrap().body)
}

fn join(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

/// The faces of `b` whose surface `pick` takes; at least one.
fn faces(b: &Brep, what: &str, pick: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| pick(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    assert!(!found.is_empty(), "no {what} face");
    found
}

/// The faces of `b` on a sphere of radius `r` (the pin's `ball_faces`).
fn ball_faces(b: &Brep, r: f64) -> Vec<FaceId> {
    faces(
        b,
        "ball",
        |s| matches!(s, Surface::Sphere(x) if (x.radius().mm() - r).abs() < 1e-9),
    )
}

/// The faces of `b` on a torus of tube radius `minor` (the pin's `ring_faces`).
fn ring_faces(b: &Brep, minor: f64) -> Vec<FaceId> {
    faces(
        b,
        "ring",
        |s| matches!(s, Surface::Torus(x) if (x.minor().mm() - minor).abs() < 1e-9),
    )
}

/// The faces of `b` on a cylinder.
fn side_faces(b: &Brep) -> Vec<FaceId> {
    faces(b, "cylinder", |s| matches!(s, Surface::Cylinder(_)))
}

fn moved(b: &Brep, picked: &[FaceId], d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<(FaceId, Length)> = picked.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|m| m.body)
}

fn solid(what: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
}

/// `b` moved: a solid whose volume is `want`'s within `bound` (the pin's).
fn built(what: &str, b: &Brep, want: &Brep, bound: f64) {
    solid(what, b);
    let (actual, want) = (vol(b), vol(want));
    assert!(
        rel(actual, want) < bound,
        "{what}: {actual:.12} against {want:.12}"
    );
}

/// Three balls that overlap, r `first` about the origin, r 9 about (12, 0, 0) and r 8 about
/// (6, 10, 0).
fn balls(first: f64) -> Brep {
    join(
        &join(&ball([0.0; 3], first), &ball([12.0, 0.0, 0.0], 9.0)),
        &ball([6.0, 10.0, 0.0], 8.0),
    )
}

/// A pin r 5 along z from (-3, 0, 0), a ball r `b` about (3, 0.5, 10.5) and a ring of
/// radii 4.5 and `tube` about (0, 4, 10.5).
fn mixed(b: f64, tube: f64) -> Brep {
    join(
        &join(
            &pin(&at([-3.0, 0.0, 0.0]), 5.0, 20.0),
            &ball([3.0, 0.5, 10.5], b),
        ),
        &ring([0.0, 4.0, 10.5], 4.5, tube),
    )
}

/// The pin's `a_corner_of_three_curved_faces_offsets_to_the_part_made_at_its_new_radius`,
/// its balls and its ring: three balls meet at two corners of three spheres; a pin, a ball and
/// a ring at corners of a cylinder, a sphere and a torus. A ball or the ring moved by `d`
/// builds the part made again at its new radius. The pin read "no certified bound" there
/// before #33543 (its `reach::corner` for three curved surfaces); scx bounds no reach for an
/// analytic face's continuation, and built both on main.
#[test]
fn a_corner_of_three_curved_faces_offsets_to_the_part_made_at_its_new_radius() {
    for d in [0.5, -0.5] {
        let body = balls(10.0);
        let out = moved(&body, &ball_faces(&body, 10.0), d)
            .unwrap_or_else(|e| panic!("balls, d {d}: {e:?}"));
        built(&format!("balls, d {d}"), &out, &balls(10.0 + d), 1e-8);

        let body = mixed(6.0, 1.8);
        let out = moved(&body, &ring_faces(&body, 1.8), d)
            .unwrap_or_else(|e| panic!("ring of three, d {d}: {e:?}"));
        built(
            &format!("ring of three, d {d}"),
            &out,
            &mixed(6.0, 1.8 + d),
            1e-8,
        );
    }
}

/// The same test's ball of three: the ball of the pin, ball and ring moved by `d` builds the
/// part made again at its new radius, as at the pin. The closed edge where the ball meets the
/// ring is traced, and the sphere's seam cuts the trace off its vertex; the edge's lone vertex
/// is placed at the trace's start and the trace taken whole (the pin's
/// `whole_standalone_closed_edge`, row PF4886).
#[test]
fn a_ball_among_three_curved_faces_offsets_to_the_part_made_at_its_new_radius() {
    for d in [0.5, -0.5] {
        let body = mixed(6.0, 1.8);
        let out = moved(&body, &ball_faces(&body, 6.0), d)
            .unwrap_or_else(|e| panic!("ball of three, d {d}: {e:?}"));
        built(
            &format!("ball of three, d {d}"),
            &out,
            &mixed(6.0 + d, 1.8),
            1e-8,
        );
    }
}

/// A pin of radius `r` along +Y, 44 long from the origin, its seam 145 degrees round from +X
/// to +Z, with a ball of r 7.14 about (3.56, 24.14, 1.84) and, if `ring`, a ring of radii
/// 8.26 and 2.5 about (-1.42, 30.3, -3.36).
fn seam_part(r: f64, ring_on: bool) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(145.0_f64.to_radians());
    let mut b = pin(&frame([0.0; 3], [0.0, 1.0, 0.0], [c, 0.0, s]), r, 44.0);
    b = join(&b, &ball([3.56, 24.14, 1.84], 7.14));
    if ring_on {
        b = join(&b, &ring([-1.42, 30.3, -3.36], 8.26, 2.5));
    }
    b
}

/// The pin's `a_pin_whose_seam_a_ball_moves_across_offsets_to_the_part_made_at_its_new_radius`
/// without the ring: the ball covers more than half of the pin's side round, the pin's seam 5
/// degrees inside the gap it leaves; moved in by 0.25 or more, the side meets the ball across
/// that seam. The pin lost the solid before #33543. At 0.2 the closed edge of the pin and the
/// ball is a trace whose lone vertex is placed at its start (as the ball of three); from 0.25
/// the side's seam cuts the trace in two, and the side is tried again with its seam turned
/// clear of the ball (the pin's `SeamsTurnedClear`, owing `Owed::PinRetry`; row PF4886).
#[test]
fn a_pin_whose_seam_a_ball_moves_across_offsets_to_the_part_made_at_its_new_radius() {
    for d in [-0.2, -0.25, -0.5] {
        let what = format!("d {d}");
        let body = seam_part(4.57, false);
        let out = moved(&body, &side_faces(&body), d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        built(&what, &out, &seam_part(4.57 + d, false), 1e-8);
    }
}

/// Row PF4905: the gate of the pin moved in by 0.2 asks the side and the ball across their
/// traced edge, whose band reads how far each trim lies from the edge. Under `Proofs::Sample`
/// those lifts are read at the pin's trim samples (decision site `GateLiftSampled`, marked on
/// the result); under Prove and Defer they are searched as before (unmarked; the search to a
/// quarter of the zone was most of the move's work). Every mode builds the part made again at
/// the new radius, with the same faces, edges and vertices.
#[test]
fn the_seam_pin_gate_reads_trim_lifts_by_samples_under_sample_only() {
    let body = seam_part(4.57, false);
    let asks: Vec<(FaceId, Length)> = side_faces(&body).iter().map(|&f| (f, mm(-0.2))).collect();
    let want = seam_part(4.37, false);
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let what = format!("{proofs:?}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = offset_faces(&body, &asks, Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        built(&what, &out, &want, 1e-8);
        assert_eq!(
            [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ],
            [4, 7, 5],
            "{what}"
        );
        let marked = scx_brep::op::decided(&out)
            .iter()
            .any(|&(_, o)| o == Owed::GateLiftSampled);
        assert_eq!(marked, proofs == Proofs::Sample, "{what}");
    }
}

/// The same pin with the ring of radii 8.26 and 2.5 about (-1.42, 30.3, -3.36): the pin was
/// 543 mm3 too large before #33543 and builds the part made again since, as scx does (row
/// PF4887): the section of the side and the ring is cut at the side's seam, and its long piece,
/// which holds both of the edge's ends but runs the other arc between them, is no candidate
/// (the pin's `goes_on_at_both_ends` and `runs_the_other_arc`); the section of the side and
/// the ball closes on itself inside the edge's arc, which is then read on it started again in
/// the other arc (the pin's `restarted_curves`). From 0.25 the side and the ball's section is
/// cut by the side's seam too and builds with the seam turned clear (PF4886's retry).
#[test]
fn a_pin_whose_seam_a_ball_and_a_ring_move_across_offsets_to_the_part_made_at_its_new_radius() {
    for d in [-0.2, -0.25, -0.29] {
        let what = format!("ring, d {d}");
        let body = seam_part(4.57, true);
        let out = moved(&body, &side_faces(&body), d).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        built(&what, &out, &seam_part(4.57 + d, true), 1e-8);
    }
}

/// A pin of radius `r` along +X, 44 long from the origin (the pin's turned about +Y), with a
/// ball of r 6.63 about (22.71, 2.26, -4.59) and a ring of radii 5.32 and 2.54 about
/// (21.97, 0.37, -6.14).
fn parted_part(r: f64) -> Brep {
    let p = pin(&frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]), r, 44.0);
    join(
        &join(&p, &ball([22.71, 2.26, -4.59], 6.63)),
        &ring([21.97, 0.37, -6.14], 5.32, 2.54),
    )
}

/// The pin's `a_pin_that_parts_a_ball_face_is_built_right_or_refused`: moved out by 0.15 or
/// more, the pin's side meets the ring across a narrow face of the ball, whose loop crosses
/// itself twice. Built right or refused, never a defect; 0.1 builds. The pin refuses from
/// 0.15 (`LoopsCross`); scx builds 0.15 and 0.2 (below) and refuses 0.38 and 0.42, where a
/// lens runs along more than two stretches (`TopologyChanges`).
#[test]
fn a_pin_that_parts_a_ball_face_is_built_right_or_refused() {
    parts_a_ball_face(&[0.1, 0.38, 0.42]);
}

/// The same at 0.15 and 0.2, where the ball's face parts into two between the crossings: it
/// is built, the part made again at its new radius (PF4888). The ball's face holds its south
/// pole, and its seam runs from the loop to that pole; the rebuilt face once dropped the seam,
/// left the pole on a face of its own and wound round the sphere (`Pcurves(Winds)`, a defect).
/// The pin refuses these (`LoopsCross`), beyond the pin (docs/12).
#[test]
fn a_pin_that_parts_a_ball_face_close_to_its_rim_builds_the_part_made_at_its_new_radius() {
    for d in [0.15, 0.2] {
        let body = parted_part(3.94);
        let out = moved(&body, &side_faces(&body), d).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        built(&format!("d {d}"), &out, &parted_part(3.94 + d), 1e-9);
        assert_eq!(out.faces().count(), 6, "d {d}: the ball's face in two");
    }
}

/// [`parted_part`] moved out by each of `ds`: built right, or (past 0.1) refused.
fn parts_a_ball_face(ds: &[f64]) {
    for &d in ds {
        let body = parted_part(3.94);
        match moved(&body, &side_faces(&body), d) {
            Ok(out) => built(&format!("d {d}"), &out, &parted_part(3.94 + d), 1e-9),
            Err(e) => assert!(
                d > 0.1 && !matches!(e.kind(), ErrorKind::Defect),
                "d {d}: {e:?}"
            ),
        }
    }
}
