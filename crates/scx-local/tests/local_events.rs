// Written for solidcorex. Apache-2.0.
//! `local_events` (PF5831, the pin's #33272): the topology events of moving planar faces,
//! read before anything is built, on boxes, a pyramid, wedges, an L block and bodies cut by a
//! Boolean, each against its closed-form fraction of the move (the pin's tests, its kernel
//! `local_events` tests and its ops-level `local_events_*` tests).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common::{doc, mm, plain, with_cx};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_local::{
    Decision, EventKind, LocalError, LocalEvent, LocalEvents, LocalRefusal, Motion, MoveRefusal,
    Unclassified, local_events,
};
use scx_num::budget::Stop;
use scx_num::fmath::atan;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

fn events(b: &Brep, faces: &[FaceId], by: Motion) -> LocalEvents {
    local_events(b, faces, by, &Stop::new()).unwrap()
}

fn lift(dz: f64) -> Motion {
    Motion::Translate(Vec3::new(0.0, 0.0, dz))
}

/// The block `[lo, lo + size]`.
fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&frame, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The 10 x 10 x 15 box at the origin.
fn tall_box() -> Brep {
    block([0.0; 3], [10.0, 10.0, 15.0])
}

/// The wedge of the pin's `create_wedge`: the block `[0, size]` with its face on `y = size y`
/// spanning `top_x` and `top_z`.
fn wedge(size: [f64; 3], top_x: [f64; 2], top_z: [f64; 2]) -> Brep {
    scx_make::wedge(
        &plain(),
        size.map(mm),
        top_x.map(mm),
        top_z.map(mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn polyhedron(corners: &[[f64; 3]], rings: &[Vec<usize>]) -> Brep {
    let corners: Vec<Point3> = corners
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    scx_make::polyhedron(&corners, rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// An L block 20 by 10 (x by y) with a lower step at z = 10 over x in [10, 20] and an upper
/// top at z = 15 over x in [0, 10], the riser between them at x = 10 (the pin's linear sweep
/// of that section along y).
fn l_block() -> Brep {
    let section = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 15.0),
        (0.0, 15.0),
    ];
    let mut corners: Vec<[f64; 3]> = section.iter().map(|&(x, z)| [x, 0.0, z]).collect();
    corners.extend(section.iter().map(|&(x, z)| [x, 10.0, z]));
    let mut rings: Vec<Vec<usize>> = vec![(0..6).collect(), (6..12).rev().collect()];
    rings.extend((0..6).map(|i| vec![i, i + 6, (i + 1) % 6 + 6, (i + 1) % 6]));
    polyhedron(&corners, &rings)
}

/// The corners of `f`, each once.
fn corners(b: &Brep, f: FaceId) -> Vec<Point3> {
    let mut seen = Vec::new();
    for u in b.face(f).unwrap().uses() {
        let v = u.start();
        if !seen.iter().any(|&(id, _)| id == v.id()) {
            seen.push((v.id(), v.point()));
        }
    }
    seen.into_iter().map(|(_, p)| p).collect()
}

/// The plane face of `b` whose plane holds `at`, with `at` inside the box of its corners.
fn face_at(b: &Brep, at: [f64; 3]) -> FaceId {
    let at = Point3::new(at[0], at[1], at[2]);
    b.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec();
            if n.dot(at - p.frame().origin()).abs() >= 1e-9 {
                return false;
            }
            let ps = corners(b, f.id());
            let inside = |g: fn(&Point3) -> f64| {
                let lo = ps.iter().map(g).fold(f64::INFINITY, f64::min) - 1e-9;
                let hi = ps.iter().map(g).fold(f64::NEG_INFINITY, f64::max) + 1e-9;
                (lo..=hi).contains(&g(&at))
            };
            inside(|p| p.x) && inside(|p| p.y) && inside(|p| p.z)
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The edges of `b` whose two ends agree in `coord`, sorted; of face `f` only, when given.
fn edges_level(b: &Brep, f: Option<FaceId>, coord: fn(&Point3) -> f64) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = b
        .edges()
        .filter(|e| f.is_none_or(|f| e.fins().any(|fin| fin.face == f)))
        .filter(|e| coord(&e.start().point()) == coord(&e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    out.sort();
    out.dedup();
    out
}

/// The box's four vertical edges (both ends at one x and one y).
fn vertical_edges(b: &Brep) -> Vec<EdgeId> {
    let x = edges_level(b, None, |p| p.x);
    edges_level(b, None, |p| p.y)
        .into_iter()
        .filter(|e| x.contains(e))
        .collect()
}

fn vanishing(r: &LocalEvents) -> Vec<(EdgeId, Ivl, Decision)> {
    let mut out: Vec<_> = r
        .events
        .iter()
        .filter_map(|e| match e.kind {
            EventKind::EdgeVanishes { edge } => Some((edge, e.at, e.decided)),
            _ => None,
        })
        .collect();
    out.sort_by_key(|x| x.0);
    out
}

fn closing_to_edges(r: &LocalEvents) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = r
        .events
        .iter()
        .filter_map(|e| match e.kind {
            EventKind::FaceToEdge { face } => Some(face),
            _ => None,
        })
        .collect();
    out.sort();
    out
}

fn assert_vanish_at(r: &LocalEvents, edges: &[EdgeId], t: f64) {
    let got: Vec<EdgeId> = vanishing(r).into_iter().map(|x| x.0).collect();
    assert_eq!(got, edges, "{r:?}");
    assert_all_exact_at(r, t);
}

/// Every event is exactly at `t` and decided exactly.
fn assert_all_exact_at(r: &LocalEvents, t: f64) {
    for e in &r.events {
        assert!(
            e.at.lo <= t && t <= e.at.hi && e.at.hi - e.at.lo <= 1e-12,
            "{e:?} misses {t}"
        );
        assert_eq!(e.decided, Decision::Exact, "{e:?}");
    }
}

/// The box's four sides, sorted.
fn box_sides(b: &Brep) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = [(10.0, 5.0), (0.0, 5.0), (5.0, 0.0), (5.0, 10.0)]
        .into_iter()
        .map(|(x, y)| face_at(b, [x, y, 7.5]))
        .collect();
    out.sort();
    out
}

fn kinds(r: &LocalEvents) -> Vec<EventKind> {
    let mut out: Vec<EventKind> = r.events.iter().map(|e| e.kind).collect();
    out.sort_by_key(|k| match *k {
        EventKind::EdgeVanishes { edge } => (0, Some(edge), None),
        EventKind::FaceToEdge { face } => (1, None, Some(face)),
        EventKind::FaceToPoint { face } => (2, None, Some(face)),
        EventKind::Cosurface { faces } => (3, None, Some(faces[0])),
    });
    out
}

fn box_top_moved(dz: f64) -> (Brep, LocalEvents) {
    let b = tall_box();
    let top = face_at(&b, [5.0, 5.0, 15.0]);
    let r = events(&b, &[top], lift(dz));
    (b, r)
}

/// The top of the 15 box moved down 20 passes its bottom three quarters of the way: its four
/// vertical edges shrink to points there, and each side closes to an edge (its top edge meets
/// its bottom edge). (Also the pin's doc example and its ops-level
/// `local_events_names_the_box_side_edges_by_record_index`.)
#[test]
fn a_box_top_moved_past_the_bottom_makes_its_side_edges_vanish() {
    let (b, r) = box_top_moved(-20.0);
    assert_vanish_at(&r, &vertical_edges(&b), 0.75);
    assert!(r.unclassified.is_empty(), "{r:?}");
    assert_eq!(closing_to_edges(&r), box_sides(&b), "{r:?}");
    assert_eq!(r.events.len(), 8, "{r:?}");
}

/// A plate and its two square holes share twelve walls between the lids.
/// Moving one lid closes all twelve at once. Moving both keeps their distance.
#[test]
fn the_two_lids_share_the_walls_of_the_holes() {
    let mut b = tall_box();
    for x in [1.0, 6.0] {
        b = subtract(&b, &block([x, 4.0, -1.0], [2.0, 2.0, 17.0]));
    }
    let top = face_at(&b, [5.0, 5.0, 15.0]);
    let bottom = face_at(&b, [5.0, 5.0, 0.0]);
    let mut walls: Vec<_> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| *f != top && *f != bottom)
        .collect();
    walls.sort();
    assert_eq!(walls.len(), 12);
    let by = lift(-20.0);
    let one = events(&b, &[top], by);
    assert!(one.unclassified.is_empty(), "{one:?}");
    let verticals = vertical_edges(&b);
    assert_eq!(one.events.len(), verticals.len() + walls.len());
    assert_vanish_at(&one, &verticals, 0.75);
    assert_eq!(closing_to_edges(&one), walls);
    let both = events(&b, &[top, bottom], by);
    assert_eq!(both, events(&b, &[bottom, top], by));
    assert!(
        both.events.is_empty() && both.unclassified.is_empty(),
        "{both:?}"
    );
}

#[test]
fn a_box_top_moved_less_than_its_height_has_no_event() {
    let (_, r) = box_top_moved(-10.0);
    assert!(r.events.is_empty() && r.unclassified.is_empty(), "{r:?}");
}

#[test]
fn an_event_at_the_end_of_the_move_is_reported() {
    let (b, r) = box_top_moved(-15.0);
    assert_vanish_at(&r, &vertical_edges(&b), 1.0);
    assert_eq!(closing_to_edges(&r), box_sides(&b), "{r:?}");
}

/// The pin's `create_pyramid` at the origin, base 10 and height 10: its base moved down has
/// no event; its side moved out meets the apex, where four faces meet: named.
#[test]
fn a_vertex_of_four_faces_is_unclassified() {
    let b = polyhedron(
        &[
            [-5.0, -5.0, 0.0],
            [5.0, -5.0, 0.0],
            [5.0, 5.0, 0.0],
            [-5.0, 5.0, 0.0],
            [0.0, 0.0, 10.0],
        ],
        &[
            vec![0, 3, 2, 1],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    let base = face_at(&b, [0.0, 0.0, 0.0]);
    let r = events(&b, &[base], lift(-1.0));
    assert!(r.events.is_empty() && r.unclassified.is_empty(), "{r:?}");

    // the side through (5, 0, 0) and the apex: its middle is the triangle's centroid
    let side = face_at(&b, [10.0 / 3.0, 0.0, 10.0 / 3.0]);
    let n = Vec3::new(2.0 / 5.0_f64.sqrt(), 0.0, 1.0 / 5.0_f64.sqrt());
    let r = events(&b, &[side], Motion::Translate(n));
    assert!(
        r.unclassified
            .iter()
            .any(|u| matches!(u, Unclassified::VertexDegree { degree: 4, .. })),
        "{r:?}"
    );
}

/// The report of turning the box's top by `angle` about the line `x = 0, z = 15`.
fn box_top_turned(angle: f64) -> (Brep, LocalEvents) {
    let b = tall_box();
    let top = face_at(&b, [5.0, 5.0, 15.0]);
    let by = Motion::Rotate {
        point: Point3::new(0.0, 0.0, 15.0),
        axis: UnitVec3::Y,
        angle,
    };
    let r = events(&b, &[top], by);
    (b, r)
}

/// The box's vertical edges at `x = 10`.
fn far_vertical_edges(b: &Brep) -> Vec<EdgeId> {
    vertical_edges(b)
        .into_iter()
        .filter(|&e| b.edge(e).unwrap().start().point().x == 10.0)
        .collect()
}

/// Turned by atan 3 about its edge at x = 0, the top's far edge comes down 10 tan(phi): onto
/// the bottom at tan(phi) = 1.5, a fraction atan(1.5) / atan(3) of the turn.
#[test]
fn a_box_top_turned_about_an_edge_drops_its_far_side_edges() {
    let angle = atan(3.0);
    let (b, r) = box_top_turned(angle);
    let want = atan(1.5) / angle;
    let got = vanishing(&r);
    assert_eq!(
        got.iter().map(|x| x.0).collect::<Vec<_>>(),
        far_vertical_edges(&b),
        "{r:?}"
    );
    // the turned top's own four edges have a line that turns: no closed form here
    let not_closed = r
        .unclassified
        .iter()
        .filter(|u| matches!(u, Unclassified::NotClosedForm { .. }))
        .count();
    assert_eq!(not_closed, 4, "{r:?}");
    for (_, at, decided) in got {
        assert!(
            at.lo <= want && want <= at.hi && at.hi - at.lo <= 1e-12,
            "{at:?} misses {want}"
        );
        assert_eq!(decided, Decision::Certified);
    }
    // the side at x = 10 loses both its vertical edges at one fraction (their scaled lengths
    // are the same wave): its top edge comes down onto its bottom edge. That top edge is the
    // turned top's own, whose length is not followed, so the closure is not decided
    let east = face_at(&b, [10.0, 5.0, 7.5]);
    assert_eq!(closing_to_edges(&r), vec![east], "{r:?}");
    for e in r
        .events
        .iter()
        .filter(|e| e.kind == (EventKind::FaceToEdge { face: east }))
    {
        assert!(
            e.at.lo <= want && want <= e.at.hi && e.at.hi - e.at.lo <= 1e-12,
            "{e:?}"
        );
        assert_eq!(e.decided, Decision::Ambiguous, "{e:?}");
    }
}

#[test]
fn a_turn_short_of_the_event_has_none() {
    let (_, r) = box_top_turned(atan(1.0));
    assert!(r.events.is_empty(), "{r:?}");
    assert!(
        !r.unclassified
            .iter()
            .any(|u| matches!(u, Unclassified::Degenerate { .. })),
        "{r:?}"
    );
}

/// Turned by 0.6 pi, the top passes upright at the quarter turn: its far corners leave for
/// infinity there (named), after its far edges vanished at atan(1.5).
#[test]
fn planes_that_become_parallel_are_unclassified() {
    let angle = 0.6 * core::f64::consts::PI;
    let (b, r) = box_top_turned(angle);
    let want = atan(1.5) / angle;
    let got = vanishing(&r);
    assert_eq!(
        got.iter().map(|x| x.0).collect::<Vec<_>>(),
        far_vertical_edges(&b),
        "{r:?}"
    );
    for (_, at, _) in &got {
        assert!(at.lo <= want && want <= at.hi, "{at:?} misses {want}");
        assert!(at.lo.is_finite() && at.hi.is_finite());
    }
    for e in far_vertical_edges(&b) {
        let edge = b.edge(e).unwrap();
        let far_top = [edge.start(), edge.end()]
            .into_iter()
            .find(|v| v.point().z == 15.0)
            .unwrap()
            .id();
        assert!(
            r.unclassified
                .contains(&Unclassified::Degenerate { vertex: far_top }),
            "{r:?}"
        );
    }
}

#[test]
fn a_turn_of_many_turns_answers_at_once() {
    let (send, receive) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let r = box_top_turned(1e17).1;
        send.send(r).unwrap();
    });
    let r = receive
        .recv_timeout(std::time::Duration::from_secs(10))
        .expect("a turn of 1e17 rad is answered within 10 s");
    assert!(r.events.is_empty(), "{r:?}");
    assert_eq!(r.unclassified, vec![Unclassified::Motion]);
}

/// The top's z rounds: 0.1 + 1.0 is 1.1000000000000000888, so the top moved down 1.0 lands at
/// 0.10000000000000009, within rounding of the bottom at 0.1, short of it.
#[test]
fn an_edge_that_ends_within_tolerance_of_zero_is_an_event() {
    let b = block([0.0, 0.0, 0.1], [1.0, 1.0, 1.0]);
    let top = face_at(&b, [0.5, 0.5, 1.1]);
    let r = events(&b, &[top], lift(-1.0));
    assert_eq!(vanishing(&r).len(), 4, "{r:?}");
    // the four sides close to an edge with them, as undecided as their edges
    assert_eq!(closing_to_edges(&r).len(), 4, "{r:?}");
    for e in &r.events {
        assert!(e.at.hi >= 1.0 - 1e-9, "{e:?}");
    }
}

/// A prism 20 long in z whose section is the trapezoid with base x in [0, 10] at y = 0 and top
/// x in [4, 6] at y = 4: its band at y = 4 is 2 wide, between sides at 45 degrees. The right
/// side moved 4 in -x moves the band's right edge 4 in -x, so its two long edges meet half
/// way: the band closes to an edge, and its two short edges vanish.
#[test]
fn a_wedge_band_closes_to_an_edge() {
    let b = wedge([10.0, 4.0, 20.0], [4.0, 6.0], [0.0, 20.0]);
    let band = face_at(&b, [5.0, 4.0, 10.0]);
    let right = face_at(&b, [8.0, 2.0, 10.0]);
    let r = events(&b, &[right], Motion::Translate(Vec3::new(-4.0, 0.0, 0.0)));
    let short = edges_level(&b, Some(band), |p| p.z);
    assert_eq!(short.len(), 2);
    let mut want: Vec<EventKind> = short
        .iter()
        .map(|&edge| EventKind::EdgeVanishes { edge })
        .collect();
    want.push(EventKind::FaceToEdge { face: band });
    assert_eq!(kinds(&r), want, "{r:?}");
    assert_all_exact_at(&r, 0.5);
    assert!(r.unclassified.is_empty(), "{r:?}");
}

/// The frustum with base x and z in [0, 10] at y = 0 and top x and z in [4, 6] at y = 4: its
/// sides are at 45 degrees, so each unit of rise takes 1 off the top's half width. The top
/// moved up 2 closes to a point half way. (Also the pin's ops-level
/// `local_events_names_a_frustum_top_that_closes_to_a_point`.)
#[test]
fn a_pyramid_frustum_top_closes_to_a_point() {
    let b = wedge([10.0, 4.0, 10.0], [4.0, 6.0], [4.0, 6.0]);
    let top = face_at(&b, [5.0, 4.0, 5.0]);
    let r = events(&b, &[top], Motion::Translate(Vec3::new(0.0, 2.0, 0.0)));
    let mut want: Vec<EventKind> = edges_level(&b, Some(top), |p| p.y)
        .into_iter()
        .map(|edge| EventKind::EdgeVanishes { edge })
        .collect();
    assert_eq!(want.len(), 4);
    want.push(EventKind::FaceToPoint { face: top });
    assert_eq!(kinds(&r), want, "{r:?}");
    assert_eq!(r.events.len(), 5, "{r:?}");
    assert_all_exact_at(&r, 0.5);
    assert!(r.unclassified.is_empty(), "{r:?}");
}

/// The lower step of [`l_block`] moved up 5 lies on the upper top's plane at the end of the
/// move; the riser between them closes to an edge there.
#[test]
fn a_step_face_moved_flush_becomes_one_plane_with_its_neighbour() {
    let b = l_block();
    let step = face_at(&b, [15.0, 5.0, 10.0]);
    let upper = face_at(&b, [5.0, 5.0, 15.0]);
    let riser = face_at(&b, [10.0, 5.0, 12.5]);
    let r = events(&b, &[step], lift(5.0));
    // the riser's two edges along x (its ends at one y)
    let mut want: Vec<EventKind> = edges_level(&b, Some(riser), |p| p.y)
        .into_iter()
        .map(|edge| EventKind::EdgeVanishes { edge })
        .collect();
    assert_eq!(want.len(), 2);
    want.push(EventKind::FaceToEdge { face: riser });
    want.push(EventKind::Cosurface {
        faces: [step, upper],
    });
    assert_eq!(kinds(&r), want, "{r:?}");
    assert_all_exact_at(&r, 1.0);
    assert!(r.unclassified.is_empty(), "{r:?}");
}

fn cosurfaces(r: &LocalEvents) -> Vec<&LocalEvent> {
    r.events
        .iter()
        .filter(|e| matches!(e.kind, EventKind::Cosurface { .. }))
        .collect()
}

/// The L block's riser turned by -2 about the line x = 10, z = 10 (along y), where it meets the
/// step. Its normal +x turns to (cos phi, 0, -sin phi), and its plane holds the line, as the
/// step's plane z = 10 does: the gap between the planes is 10 cos phi, zero at phi = -pi / 2,
/// a fraction pi / 4 of the turn, the normals both +z there. Two conditions at once under a
/// turn are not certified by one sign change: the event is ambiguous.
#[test]
fn a_riser_turned_onto_its_step_becomes_one_plane_with_it() {
    let b = l_block();
    let step = face_at(&b, [15.0, 5.0, 10.0]);
    let riser = face_at(&b, [10.0, 5.0, 12.5]);
    let by = Motion::Rotate {
        point: Point3::new(10.0, 0.0, 10.0),
        axis: UnitVec3::Y,
        angle: -2.0,
    };
    let r = events(&b, &[riser], by);
    let want = core::f64::consts::FRAC_PI_4;
    let found = cosurfaces(&r);
    assert_eq!(found.len(), 1, "{r:?}");
    for e in found {
        assert_eq!(
            e.kind,
            EventKind::Cosurface {
                faces: [riser, step]
            }
        );
        assert!(
            e.at.lo <= want && want <= e.at.hi && e.at.hi - e.at.lo <= 1e-9,
            "{e:?}"
        );
        assert_eq!(e.decided, Decision::Ambiguous, "{e:?}");
    }
}

/// The L block made by cutting the box 20 x 10 x 15 with a box over the step: the step's face
/// lies on the tool's bottom, so its outward side is the material's, not its plane's own
/// normal. Moved up 5 it lies on the upper top's plane at the end of the move, both facing +z.
#[test]
fn a_step_face_cut_by_a_boolean_moved_flush_becomes_one_plane_with_its_neighbour() {
    let b = subtract(
        &block([0.0; 3], [20.0, 10.0, 15.0]),
        &block([10.0, -1.0, 10.0], [11.0, 12.0, 6.0]),
    );
    let step = face_at(&b, [15.0, 5.0, 10.0]);
    let upper = face_at(&b, [5.0, 5.0, 15.0]);
    let r = events(&b, &[step], lift(5.0));
    let found = cosurfaces(&r);
    assert_eq!(found.len(), 1, "{r:?}");
    for e in found {
        assert_eq!(
            e.kind,
            EventKind::Cosurface {
                faces: [step, upper]
            }
        );
        assert_eq!(
            (e.at.lo, e.at.hi, e.decided),
            (1.0, 1.0, Decision::Exact),
            "{e:?}"
        );
    }
}

/// The step moved up 4.999999999999999 stops short of the upper top by the rounding of that
/// number: its plane is within tolerance of the upper top's at the end of the move, so they
/// are one plane there, undecided.
#[test]
fn a_step_face_moved_within_rounding_of_its_neighbour_is_an_ambiguous_event() {
    let b = l_block();
    let step = face_at(&b, [15.0, 5.0, 10.0]);
    let upper = face_at(&b, [5.0, 5.0, 15.0]);
    let r = events(&b, &[step], lift(4.999_999_999_999_999));
    let found = cosurfaces(&r);
    assert_eq!(found.len(), 1, "{r:?}");
    for e in found {
        assert_eq!(
            e.kind,
            EventKind::Cosurface {
                faces: [step, upper]
            }
        );
        assert_eq!(
            (e.at.lo, e.at.hi, e.decided),
            (1.0, 1.0, Decision::Ambiguous),
            "{e:?}"
        );
    }
}

/// Two unit cubes stacked, each its own solid, sharing the face z = 1, which has solid on both
/// sides: no known outward side. The lower cube's sides at x = 1 and y = 0 moved together are
/// both beside it: it is named once, not once for each. (The pin's test marks a box side's face
/// use unknown; a face between two solids is scx's face with no known side.)
#[test]
fn a_neighbour_of_two_moved_faces_is_named_once() {
    let b = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Stack, 0, 1)
        .unwrap()
        .draft
        .finish(&doc())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let shared = face_at(&b, [0.5, 0.5, 1.0]);
    let east = face_at(&b, [1.0, 0.5, 0.5]);
    let south = face_at(&b, [0.5, 0.0, 0.5]);
    let r = events(
        &b,
        &[east, south],
        Motion::Translate(Vec3::new(0.0, 0.0, -0.1)),
    );
    let named = r
        .unclassified
        .iter()
        .filter(|u| **u == Unclassified::Orientation { face: shared })
        .count();
    assert_eq!(named, 1, "{r:?}");
}

/// The box's side at x = 10 with a pocket cut into it has two loops: the top moved down past
/// the bottom takes its vertical edges, but a face of two loops is not followed, so it is
/// named, not passed over. The other three sides close to an edge.
#[test]
fn a_face_of_two_loops_is_named_not_passed_over() {
    let b = subtract(&tall_box(), &block([9.0, 4.0, 6.0], [2.0, 2.0, 2.0]));
    let top = face_at(&b, [5.0, 5.0, 15.0]);
    let east = face_at(&b, [10.0, 1.0, 1.0]);
    let r = events(&b, &[top], lift(-20.0));
    assert!(
        r.unclassified.contains(&Unclassified::Loops { face: east }),
        "{r:?}"
    );
    let closing = closing_to_edges(&r);
    assert_eq!(closing.len(), 3, "{r:?}");
    assert!(!closing.contains(&east), "{r:?}");
}

/// The pin's ops-level `local_events_refuses_hostile_motion`: a motion that is not finite or a
/// face not in the body is refused; a huge but finite move is answered (the top reaches the
/// bottom 15 / 1e308 of the way). The pin's turn with no axis cannot be written: an axis is a
/// unit vector.
#[test]
fn local_events_refuses_hostile_motion() {
    let b = tall_box();
    let top = face_at(&b, [5.0, 5.0, 15.0]);
    let refused =
        |faces: &[FaceId], by: Motion| local_events(&b, faces, by, &Stop::new()).unwrap_err();
    let not_finite = |e: LocalError| {
        assert!(
            matches!(
                e,
                LocalError::Refused(LocalRefusal::Move(MoveRefusal::NotFinite))
            ),
            "{e:?}"
        );
    };
    not_finite(refused(&[top], lift(f64::NAN)));
    not_finite(refused(
        &[top],
        Motion::Rotate {
            point: Point3::ORIGIN,
            axis: UnitVec3::Z,
            angle: f64::INFINITY,
        },
    ));
    // a face of the L block (eight faces) past the box's six
    let stranger = l_block().faces().map(scx_brep::Face::id).max().unwrap();
    assert!(b.face(stranger).is_none());
    assert!(
        matches!(
            refused(&[stranger], lift(-20.0)),
            LocalError::Refused(LocalRefusal::NoFace(f)) if f == stranger
        ),
        "{stranger:?}"
    );

    let sideways = events(&b, &[top], Motion::Translate(Vec3::new(1e308, 0.0, 0.0)));
    assert!(
        sideways.events.is_empty() && sideways.unclassified.is_empty(),
        "{sideways:?}"
    );
    // the four side edges, and the four sides that close to an edge with them. scx's exact
    // products of coefficients near 1e308 stay exact, so the sides' closures are proven at one
    // fraction (the pin, whose products leave the doubles there, leaves them ambiguous; docs/12
    // local-events-closure-past-the-doubles)
    let r = events(&b, &[top], lift(-1e308));
    assert_eq!(r.events.len(), 8, "{r:?}");
    for e in &r.events {
        assert!(
            e.at.lo >= 0.0
                && e.at.lo <= 1.5e-307
                && 1.5e-307 <= e.at.hi
                && e.at.hi < 1e-290
                && e.decided == Decision::Exact,
            "{e:?}"
        );
    }
    assert_eq!(events(&b, &[], lift(-20.0)), LocalEvents::default());
}

/// A cylinder's wall meets its caps at vertices of two faces: no closed-form path, named and not
/// guessed at.
#[test]
fn local_events_names_what_it_cannot_follow() {
    let m =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = m
        .body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let r = events(&m.body, &[wall], lift(1.0));
    assert!(r.events.is_empty(), "{r:?}");
    assert!(!r.unclassified.is_empty(), "{r:?}");
    assert!(
        r.unclassified
            .iter()
            .all(|u| matches!(u, Unclassified::VertexDegree { degree: 2, .. })),
        "{r:?}"
    );
}
