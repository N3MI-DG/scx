// Written for solidcorex. Apache-2.0.
//! Offset Face and Move Face on tori whose seams lie on a moved rim: the pin's tests for the
//! torus arms of its `local_operation` retry (`Attempt::SeamsTurnedClear`:
//! `clear_torus_gap_seams` round the axis, `clear_torus_rim_seams` round the tube; row
//! PF4897). The pin's elbow end face in the plane of the torus's `u` seam, moved outward, and
//! its ring whose middle plane is the block's top, its outer rim along the tube's seam, build
//! only on that retry. scx builds both on its first try: the kept torus's seam is turned clear
//! of its loops before the replacement (`scx_local::seams::clear`), and a traced section that
//! closes on a point is read across its closure. Each result is checked against the part made
//! again (the pin's volume bound) and the checker's `Solid`. The same pin test's rings that
//! cross in a plate (PF4927), and the pin's ball on the side of a block shelled, its rim moved
//! past the ball's poles (`runs_round_same_side`, `Clearance::SpherePoles`; PF4928), are
//! here ignored on their rows.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, offset_faces, shell};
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

/// The pin's default frame at `o`: axis +Z, seam +X.
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_make::block(&at(o), [mm(s[0]), mm(s[1]), mm(s[2])], cx)
            .unwrap()
            .body
    })
}

fn ring(o: [f64; 3], major: f64, minor: f64) -> Brep {
    with_cx(|cx| {
        scx_make::torus(&at(o), mm(major), mm(minor), cx)
            .unwrap()
            .body
    })
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx).unwrap().body)
}

/// The faces of `b` whose surface and surface box (`[lo x, lo y, lo z, hi x, hi y, hi z]`)
/// `pick` takes; at least one.
fn faces(b: &Brep, what: &str, pick: impl Fn(&Surface, [f64; 6]) -> bool) -> Vec<FaceId> {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let bx = f.surface_box().unwrap();
            let (lo, hi) = (bx.min(), bx.max());
            pick(f.surface(), [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z])
        })
        .map(scx_brep::Face::id)
        .collect();
    assert!(!found.is_empty(), "no {what} face");
    found
}

/// The faces of `b` on a torus of tube radius `minor` (the pin's `ring_faces`).
fn ring_faces(b: &Brep, minor: f64) -> Vec<FaceId> {
    faces(
        b,
        "ring",
        |s, _| matches!(s, Surface::Torus(x) if (x.minor().mm() - minor).abs() < 1e-9),
    )
}

fn solid(what: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
}

/// `b`: a solid of volume `want` within the pin's bound `1e-8`.
fn holds(what: &str, b: &Brep, want: f64) {
    solid(what, b);
    let actual = vol(b);
    assert!(
        rel(actual, want) < 1e-8,
        "{what}: {actual:.12} against {want:.12}"
    );
}

/// The pin's pipe elbow: the quarter of the ring R 30, r 8 over x >= 0 and y >= 0, its two end
/// faces in the planes x = 0 and y = 0 through the ring's axis.
fn elbow() -> Brep {
    op(
        &ring([0.0; 3], 30.0, 8.0),
        &block([0.0, 0.0, -10.0], [40.0, 40.0, 20.0]),
        BooleanOp::Intersect,
    )
}

/// The elbow's end in the plane x = 0, or in y = 0, the half plane the torus's `u` seam lies in.
fn end(b: &Brep, on_seam: bool) -> Vec<FaceId> {
    faces(b, "end", |s, x| {
        matches!(s, Surface::Plane(_))
            && if on_seam {
                x[1].abs() < 1e-6 && x[4].abs() < 1e-6
            } else {
                x[0].abs() < 1e-6 && x[3].abs() < 1e-6
            }
    })
}

/// The pin's `an_elbows_end_face_moves_along_the_pipe_and_turns_about_the_bend`
/// (`solidcore-ops` `offset/tests.rs`). Moved `d` out, the elbow is the ring's part over
/// x >= -d, y >= 0 (or x >= 0, y >= -d for the end on the seam); turned `a` about the ring's
/// axis it is the bend of a quarter turn and `a`, `pi R r^2 (pi/2 + a)` (Pappus). The end in
/// y = 0 lies on the torus's `u` seam: the pin builds it moved outward only on its retry with
/// that seam in the middle of the gap the face leaves round the axis
/// (`clear_torus_gap_seams`, `TorusWay::Axis`).
#[test]
fn an_elbows_end_face_moves_along_the_pipe_and_turns_about_the_bend() {
    for on_seam in [false, true] {
        for d in [1.0, 4.0, -1.0, -4.0] {
            let what = format!("on the seam {on_seam}, d {d}");
            let b = elbow();
            let asks: Vec<(FaceId, Length)> =
                end(&b, on_seam).into_iter().map(|f| (f, mm(d))).collect();
            let out = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let (x, y) = if on_seam { (0.0, d) } else { (d, 0.0) };
            let want = vol(&op(
                &ring([0.0; 3], 30.0, 8.0),
                &block([-x, -y, -10.0], [40.0 + x, 40.0 + y, 20.0]),
                BooleanOp::Intersect,
            ));
            holds(&what, &out, want);
        }
        for a in [0.2, 0.5, -0.2, -0.5] {
            let what = format!("on the seam {on_seam}, a {a}");
            let b = elbow();
            let picked = end(&b, on_seam);
            let by = Motion::Rotate {
                point: Point3::new(0.0, 0.0, 0.0),
                axis: UnitVec3::Z,
                angle: if on_seam { -a } else { a },
            };
            let out = with_cx(|cx| move_faces(&b, &picked, by, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            holds(&what, &out, PI * 30.0 * 64.0 * (PI / 2.0 + a));
        }
    }
}

/// The pin's `ring_through_an_edge`: a ring R 30 about z through the origin, its tube of
/// radius `minor`, joined to the block x <= `side`, z <= `top`; with `top` 0 the block's top
/// is the ring's middle plane and the ring's outer rim lies along the tube's seam.
fn ring_through_an_edge(minor: f64, side: f64, top: f64) -> Brep {
    op(
        &block([-50.0, -50.0, -20.0], [50.0 + side, 100.0, 20.0 + top]),
        &ring([0.0; 3], 30.0, minor),
        BooleanOp::Union,
    )
}

/// The pin's `a_ring_offsets_with_its_corners_on_two_planes_and_on_a_plane_and_a_ring`, its
/// block cases: the ring moved by `d` is the part made with the tube `8 + d`. With the top at
/// the ring's middle, the pin builds it only on its retry with the tube's seam taken off that
/// rim (`clear_torus_rim_seams`).
#[test]
fn a_ring_through_a_blocks_edge_offsets_to_the_part_made_with_its_new_tube() {
    for (side, top) in [(3.0, 2.0), (0.0, 0.0), (3.0, 0.0)] {
        for d in [0.5, -0.5, 2.0] {
            let what = format!("edge {side} {top}, d {d}");
            let b = ring_through_an_edge(8.0, side, top);
            let asks: Vec<(FaceId, Length)> = ring_faces(&b, 8.0)
                .into_iter()
                .map(|f| (f, mm(d)))
                .collect();
            let out = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            holds(&what, &out, vol(&ring_through_an_edge(8.0 + d, side, top)));
        }
    }
}

/// The pin's plate with two rings that cross: R 30 about z through the origin, tube `first`,
/// and R 30 about (20, 0, 1), tube `second`, joined to the plate 12 thick whose top is z = 0.
fn crossed(first: f64, second: f64) -> Brep {
    let plate = block([-60.0, -50.0, -12.0], [140.0, 100.0, 12.0]);
    let a = op(&plate, &ring([0.0; 3], 30.0, first), BooleanOp::Union);
    op(&a, &ring([20.0, 0.0, 1.0], 30.0, second), BooleanOp::Union)
}

/// The second half of the pin's
/// `a_ring_offsets_with_its_corners_on_two_planes_and_on_a_plane_and_a_ring`: the faces of
/// tube 8 moved by `d` give the part made with that tube `8 + d`. The pin builds all three;
/// scx refuses (`TopologyChanges`) with the plate's top on the rings' seams or moved off them,
/// so not a seam's cause.
#[test]
#[ignore = "PF4927: two rings that cross in a plate refuse (TopologyChanges)"]
fn two_rings_that_cross_in_a_plate_offset_to_the_part_made_with_the_new_tube() {
    for (first, second, d) in [(8.0, 6.0, 0.5), (8.0, 6.0, -0.5), (6.0, 8.0, 0.5)] {
        let what = format!("rings {first} {second}, d {d}");
        let b = crossed(first, second);
        let asks: Vec<(FaceId, Length)> = ring_faces(&b, 8.0)
            .into_iter()
            .map(|f| (f, mm(d)))
            .collect();
        let out = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let g = |m: f64| if (m - 8.0).abs() < 1e-9 { m + d } else { m };
        holds(&what, &out, vol(&crossed(g(first), g(second))));
    }
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&at(o), mm(r), cx).unwrap().body)
}

/// The pin's ball r 5 on the side of the block 60 by 40 by 30, its centre `s` outside the side
/// y = -20 (or x = 30 for `on_x`), joined or cut, shelled inward `w` with the top open or
/// closed: the volume is the block's and the cap's, less the room and the cap's offset.
fn ball_on_the_side(union: bool, on_x: bool, s: f64, w: f64, open: bool) {
    let what = format!("union {union}, on x {on_x}, s {s}, w {w}, open {open}");
    let r: f64 = 5.0;
    let cap = |r: f64, h: f64| PI * h * h * (3.0 * r - h) / 3.0;
    let centre = if on_x {
        [30.0 + s, 0.0, 15.0]
    } else {
        [5.0, -20.0 - s, 15.0]
    };
    let how = if union {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let b = op(
        &block([-30.0, -20.0, 0.0], [60.0, 40.0, 30.0]),
        &ball(centre, r),
        how,
    );
    let opened = if open {
        faces(&b, "top", |s, x| {
            matches!(s, Surface::Plane(_)) && (x[2] - 30.0).abs() < 1e-6
        })
    } else {
        Vec::new()
    };
    let floors = if open { 1.0 } else { 2.0 };
    let room = (60.0 - 2.0 * w) * (40.0 - 2.0 * w) * (30.0 - floors * w);
    let want = if union {
        72000.0 + cap(r, r + s) - room - cap(r - w, r + s)
    } else {
        72000.0 - cap(r, r - s) - room + cap(r + w, r - s)
    };
    let out = with_cx(|cx| shell(&b, &opened, mm(-w), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    holds(&what, &out, want);
}

/// The pin's `a_ball_on_the_side_of_a_block_shells_to_its_closed_form` (#31454) and
/// `a_shell_moves_a_balls_rim_past_its_poles`: the pin builds each, the ball placed about its
/// rim's axis (`Clearance::SpherePoles`) where its rim runs through a pole, and the moved rim
/// not kept whole where it runs round the other side (`runs_round_same_side`). scx refuses
/// (`Collapsed`) or leaves a loop the wrong way round (a defect).
#[test]
#[ignore = "PF4928: a ball on a block's side does not shell (Clearance::SpherePoles unported)"]
fn a_ball_on_the_side_of_a_block_shells_to_its_closed_form() {
    for union in [true, false] {
        for (on_x, s, w, open) in [
            (false, 0.0, 1.0, false),
            (true, 0.0, 1.0, false),
            (false, 0.0, 1.0, true),
            (false, -4.0, 1.0, false),
            (false, -0.1, 1.0, false),
            (false, -0.5, 1.0, false),
            (false, -0.5, 2.0, true),
            (false, -0.01, 1.0, true),
            (false, -0.01, 2.0, false),
        ] {
            ball_on_the_side(union, on_x, s, w, open);
        }
    }
}
