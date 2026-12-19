// Written for solidcorex. Apache-2.0.
//! The pin's `local_events` unit tests of its private pieces: a vertex's track, the turn's root
//! finder and a closure resting on an edge not measured. The rest are in `tests/local_events.rs`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::*;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;

#[test]
fn a_box_corner_follows_its_moved_top() {
    // the 10 x 10 x 15 box's corner (10, 10, 15): the top z = 15 against the sides x = 10 and
    // y = 10, the top moved down 20
    let top = (Vec3::Z, Vec3::new(0.0, 0.0, 15.0));
    let east = (Vec3::X, Vec3::new(10.0, 0.0, 0.0));
    let north = (Vec3::Y, Vec3::new(0.0, 10.0, 0.0));
    let by = Motion::Translate(Vec3::new(0.0, 0.0, -20.0));
    let (track, basis) = vertex_track(top, [east, north], by).unwrap();
    for t in [0.0, 0.25, 0.75, 1.0] {
        let p = track.at(basis, Ivl::from(t)).unwrap();
        for (got, want) in p.iter().zip([10.0, 10.0, 15.0 - 20.0 * t]) {
            assert!(
                got.lo <= want && want <= got.hi,
                "t = {t}: {got:?} misses {want}"
            );
            assert!(got.hi - got.lo <= 1e-12, "t = {t}: {got:?} is too wide");
        }
    }
}

#[test]
fn trig_roots_lists_each_root_in_order() {
    let tau = core::f64::consts::TAU;
    let roots = trig_roots([Ivl::from(0.0), Ivl::from(1.0), Ivl::from(0.0)], tau);
    assert_eq!(roots.len(), 2, "{roots:?}");
    for ((at, decided), want) in roots.iter().zip([0.25, 0.75]) {
        assert!(
            at.lo <= want && want <= at.hi && at.hi - at.lo <= 1e-12,
            "{at:?} misses {want}"
        );
        assert_eq!(*decided, Decision::Certified);
    }
}

#[test]
fn trig_roots_certifies_a_root_of_a_small_turn() {
    // 0.3 cos(phi) + 1.1 sin(phi) less its value at 5e-4, over a turn of 1e-3: a root half way
    let angle = 1e-3;
    let (sh, ch) = fmath::sin_cos(0.5 * angle);
    let c0 = -(0.3 * ch + 1.1 * sh);
    let roots = trig_roots([Ivl::from(c0), Ivl::from(0.3), Ivl::from(1.1)], angle);
    assert_eq!(roots.len(), 1, "{roots:?}");
    let (at, decided) = roots[0];
    assert!(
        at.lo <= 0.5 && 0.5 <= at.hi && at.hi - at.lo <= 1e-9,
        "{at:?}"
    );
    assert_eq!(decided, Decision::Certified);
}

/// The band of the wedge whose right side moves 4 in -x (`a_wedge_band_closes_to_an_edge` in
/// `tests/local_events.rs`), with one of its long edges taken as not measured: what that edge
/// does is unknown, so the closure is not exact.
#[test]
fn a_closure_resting_on_an_edge_not_measured_is_ambiguous() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let made = scx_make::wedge(
        &frame,
        [mm(10.0), mm(4.0), mm(20.0)],
        [mm(4.0), mm(6.0)],
        [mm(0.0), mm(20.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let b = made.body;
    let band = made.faces.top.unwrap();
    let right = made.faces.sides[3];
    let by = Motion::Translate(Vec3::new(-4.0, 0.0, 0.0));
    let report = classify_planar(&b, &[right], by, &Stop::new()).unwrap();
    let edges: Vec<LocalEvent> = report
        .events
        .iter()
        .filter(|e| matches!(e.kind, EventKind::EdgeVanishes { .. }))
        .cloned()
        .collect();
    assert_eq!(edges.len(), 2, "{report:?}");
    // a long edge of the band: both its ends at one x
    let one_long = face_edges(b.face(band).unwrap())
        .into_iter()
        .find(|&e| {
            let e = b.edge(e).unwrap();
            e.start().point().x == e.end().point().x
        })
        .unwrap();
    // both short edges as the one length -1 + 2t: proven to vanish together at 1/2
    let half = Wave([
        Expansion::of(-1.0),
        Expansion::of(2.0),
        Expansion::default(),
    ]);
    let roots: Vec<Option<Wave>> = vec![Some(half); edges.len()];
    let unmeasured: BTreeSet<EdgeId> = [one_long].into_iter().collect();
    let closures = face_closures(&b, &edges, &roots, Basis::Translation, &unmeasured).unwrap();
    let band_closures: Vec<&LocalEvent> = closures
        .iter()
        .filter(|e| e.kind == (EventKind::FaceToEdge { face: band }))
        .collect();
    assert_eq!(band_closures.len(), 1, "{closures:?}");
    for e in band_closures {
        assert_eq!(e.decided, Decision::Ambiguous, "{e:?}");
    }
}
