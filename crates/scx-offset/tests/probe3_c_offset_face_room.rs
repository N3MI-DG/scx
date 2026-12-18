// Written for solidcorex. Apache-2.0.
//! Pin PR #30961 (solidcore#3667), pin tests in `solidcore-ops/src/offset/tests.rs`:
//! `a_thin_plate_end_moves_inward_along_its_length`,
//! `a_planar_cap_with_a_large_uv_domain_moves_inward` and
//! `a_planar_cap_with_narrow_arms_moves_inward`. A planar face moved inward finds room behind
//! a thin or trimmed face. Each pin result is one shell, manifold, with the counts
//! [faces, edges, vertices] below, the volume to a relative 1e-9 and the moved face a plane
//! with its outward normal.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::Surface;

use crate::sc_b11::{
    block, cut, cylinder, face_at, inside, mm, rel, solid_shells, sound, vol, with_cx,
};

fn counts(b: &scx_brep::Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The face of `b` at `p` is a plane.
fn assert_plane_at(b: &scx_brep::Brep, p: [f64; 3]) {
    let f = face_at(b, p);
    assert!(
        matches!(b.face(f).unwrap().surface(), Surface::Plane(_)),
        "{p:?}"
    );
}

/// The face of `b` at `p` is a plane whose normal out of the material is +X.
fn assert_plane_out_x_at(b: &scx_brep::Brep, p: [f64; 3]) {
    assert_plane_at(b, p);
    let out = scx_bodyq::outward_plane(b, face_at(b, p)).unwrap().outward;
    assert!(
        (out - scx_num::vector3d::Vec3::X).length() < 1e-12,
        "{p:?}: {out:?}"
    );
}

/// The thin-ring C of pin #32309 (radii 25 and 23, height 15, cut at x = 15), its end at
/// y > 0 and the middle of the annulus at `x`.
fn thin_ring_c() -> (scx_brep::Brep, impl Fn(f64) -> f64) {
    let (outer, inner, height, at) = (25.0_f64, 23.0_f64, 15.0, 15.0);
    let ring = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], outer, height),
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], inner, height),
    );
    // the pin splits the ring by the plane x = 15 and keeps the side x < 15: the same C as
    // the ring less a block past the plane
    let body = cut(&ring, &block([at, -30.0, -1.0], [20.0, 60.0, height + 2.0]));
    let mid = move |x: f64| 0.5 * ((outer * outer - x * x).sqrt() + (inner * inner - x * x).sqrt());
    (body, mid)
}

/// Pin #30961: a 30 x 0.008 x 20 plate, its end face x = 30 moved in 0.02 (more than the
/// plate's thickness). Pin: [6, 12, 8], volume 29.98 * 0.008 * 20, the end a plane at x = 29.98.
#[test]
fn probe3_thin_plate_end_moves_inward_along_its_length() {
    let b = block([0.0; 3], [30.0, 0.008, 20.0]);
    let end = face_at(&b, [30.0, 0.004, 10.0]);
    let moved = with_cx(|cx| offset_faces(&b, &[(end, mm(-0.02))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    sound("thin plate", &moved);
    assert_eq!(counts(&moved), [6, 12, 8]);
    let want = 29.98 * 0.008 * 20.0;
    assert!(rel(vol(&moved), want) < 1e-9, "{} vs {want}", vol(&moved));
    assert_plane_at(&moved, [29.98, 0.004, 10.0]);
    assert!(inside(&moved, [29.97, 0.004, 10.0]));
    assert!(!inside(&moved, [29.99, 0.004, 10.0]));
}

/// Pin #30961: the 30 x 20 x 10 block's lid moved in 0.02 (closed contract). The pin first
/// widens the top face's uv domain by 10000 in its record, which scx's faces have no counterpart
/// of; this is the same move on the block as it is. Pin: [6, 12, 8], volume 30 * 20 * 9.98.
#[test]
fn probe3_planar_cap_moves_inward() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let lid = face_at(&b, [15.0, 10.0, 10.0]);
    let moved = with_cx(|cx| offset_faces(&b, &[(lid, mm(-0.02))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    sound("cap", &moved);
    assert_eq!(counts(&moved), [6, 12, 8]);
    let want = 30.0 * 20.0 * 9.98;
    assert!(rel(vol(&moved), want) < 1e-9, "{} vs {want}", vol(&moved));
    assert_plane_at(&moved, [15.0, 10.0, 9.98]);
}

/// Pin #30961: a 100 x 100 x 10 block less the box from (1, 1, -1) of 100 x 100 x 12 is an L
/// whose arms are 1 wide; its lid moved in 0.02. Pin: [8, 18, 12], volume
/// (100 * 100 - 99 * 99) * 9.98, the lid a plane at z = 9.98.
#[test]
fn probe3_planar_cap_with_narrow_arms_moves_inward() {
    let b = cut(
        &block([0.0; 3], [100.0, 100.0, 10.0]),
        &block([1.0, 1.0, -1.0], [100.0, 100.0, 12.0]),
    );
    let lid = face_at(&b, [0.5, 50.0, 10.0]);
    let moved = with_cx(|cx| offset_faces(&b, &[(lid, mm(-0.02))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    sound("L cap", &moved);
    assert_eq!(counts(&moved), [8, 18, 12]);
    let want = (100.0 * 100.0 - 99.0 * 99.0) * 9.98;
    assert!(rel(vol(&moved), want) < 1e-9, "{} vs {want}", vol(&moved));
    assert_plane_at(&moved, [0.5, 50.0, 9.98]);
}

/// The area of the disc of radius `r` beyond the chord at `x` (0 <= x <= r).
fn disc_segment(r: f64, x: f64) -> f64 {
    r * r * scx_num::fmath::acos(x / r) - x * (r * r - x * x).sqrt()
}

/// Pin #32309 (solidcore#3711), `a_planar_cut_moves_inward_along_a_thin_ring`: a ring (radii 25
/// and 23, height 15) cut by the plane x = 15 keeps a C whose two ends are planes x = 15, each
/// across a 2.56 mm strip of the annulus. The end at y > 0 moved in by 3.5 to 10 goes along the
/// ring: a straight inward ray from it leaves through the bore before the depth asked, so the
/// pin's room climb steers round the bore (its `planar_climb_direction`; scx builds the move
/// directly, its room search running only on a move already refused). Pin: [6, 12, 8], the
/// moved end the plane x = 15 - d, the other end unchanged, and the volume in closed form: the
/// annulus less half the annular segment beyond each end's chord,
/// `H (pi (R^2 - r^2) - (seg(15) + seg(15 - d)) / 2)`, `seg(x) = disc_segment(R, x) -
/// disc_segment(r, x)`.
#[test]
fn probe3_planar_cut_moves_inward_along_a_thin_ring() {
    let (outer, inner, height, at) = (25.0_f64, 23.0_f64, 15.0, 15.0);
    let (body, mid) = thin_ring_c();
    let ring_segment = |x: f64| disc_segment(outer, x) - disc_segment(inner, x);
    for (distance, moved) in [(3.5, 11.5), (4.0, 11.0), (6.0, 9.0), (10.0, 5.0)] {
        let end = face_at(&body, [at, mid(at), height / 2.0]);
        let out = with_cx(|cx| offset_faces(&body, &[(end, mm(-distance))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("moved in {distance}: {e:?}"))
            .body;
        sound("thin ring", &out);
        assert_eq!(solid_shells(&out), 1, "moved in {distance}");
        assert_eq!(counts(&out), [6, 12, 8], "moved in {distance}");
        let want = height
            * (std::f64::consts::PI * (outer * outer - inner * inner)
                - 0.5 * (ring_segment(at) + ring_segment(moved)));
        assert!(
            rel(vol(&out), want) < 1e-9,
            "{distance}: {} vs {want}",
            vol(&out)
        );
        assert_plane_out_x_at(&out, [moved, mid(moved), height / 2.0]);
        assert_plane_out_x_at(&out, [at, -mid(at), height / 2.0]);
        assert!(inside(&out, [moved - 0.01, mid(moved), height / 2.0]));
        assert!(!inside(&out, [moved + 0.01, mid(moved), height / 2.0]));
    }
}

/// Row PF5561 (review 1218zx): the thin-ring C's end at y > 0 moved in by 26 and by 39. At 26
/// scx builds the move directly (the end past the bore at x = -11; beyond the pin, which
/// refuses `NoRoom`), [6, 12, 8], one shell, Full clean, the volume in closed form as above
/// (`disc_segment` holds for x < 0), both ends planes with +X normals. At 39 the move is
/// refused and the room search runs: `NoRoom`, its climb steered round the bore by the pin's
/// `planar_climb_direction` (pin: deepest 26.445376). A straight inward climb meets the bore
/// about 1.3 in (the annulus's inner circle at y = mid(15) is at x = 13.7) and stalled at
/// 3.2 before the port; reaching past 20 in (x < -5) shows the climb went round the bore. The
/// deepest is sampled progress, so only that and its staying short of the wall are asserted.
#[test]
fn probe3_thin_ring_builds_at_26_and_its_room_search_climbs_round_the_bore_at_39() {
    let (outer, inner, height, at) = (25.0_f64, 23.0_f64, 15.0, 15.0);
    let (body, mid) = thin_ring_c();
    let end = face_at(&body, [at, mid(at), height / 2.0]);
    let ring_segment = |x: f64| disc_segment(outer, x) - disc_segment(inner, x);
    let (distance, moved) = (26.0, -11.0);
    let out = with_cx(|cx| offset_faces(&body, &[(end, mm(-distance))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("moved in {distance}: {e:?}"))
        .body;
    sound("thin ring 26", &out);
    assert_eq!(solid_shells(&out), 1);
    assert_eq!(counts(&out), [6, 12, 8]);
    let want = height
        * (std::f64::consts::PI * (outer * outer - inner * inner)
            - 0.5 * (ring_segment(at) + ring_segment(moved)));
    assert!(rel(vol(&out), want) < 1e-9, "{} vs {want}", vol(&out));
    assert_plane_out_x_at(&out, [moved, mid(moved), height / 2.0]);
    assert_plane_out_x_at(&out, [at, -mid(at), height / 2.0]);
    assert!(inside(&out, [moved - 0.01, mid(moved), height / 2.0]));
    assert!(!inside(&out, [moved + 0.01, mid(moved), height / 2.0]));

    let wall = 39.0;
    match with_cx(|cx| offset_faces(&body, &[(end, mm(-wall))], Join::Extend, cx)) {
        Err(OffsetError::NoRoom {
            deepest: Some(deepest),
            ..
        }) => {
            let deepest = deepest.mm();
            assert!(deepest > 20.0 && deepest < wall, "{deepest}");
        }
        other => panic!(
            "moved in {wall}: not NoRoom: {:?}",
            other.map(|r| r.report.work)
        ),
    }
}
