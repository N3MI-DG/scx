// Written for solidcorex. Apache-2.0.
//! `delete_faces` where every neighbour of the gap loses its whole outer loop, from plain values.
//!
//! - The cube of 40 less what lies past a ball of 25 about its middle: the ball's one face holds
//!   the six flats apart, each a disc of radius `sqrt(25^2 - 20^2) = 15`. Deleted, the flats run
//!   on to the cube again, 13.28 past the disc at a corner and 5 at a side's middle. A caller's
//!   limit on any flat holds: the closure measures no growth, so it is refused.
//! - The cube of 40 with every edge cut back by 8 at 45 degrees. Deleted, the cube again; a
//!   post that ends in the corner the cuts took off, away from every new edge, is met.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
use std::collections::BTreeMap;

use common::{mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_faces, delete_faces_within};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
}

/// The block from `lo` to `hi`.
fn between(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(|cx| scx_make::block(&at, size, cx)).unwrap().body
}

fn of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn within(b: &Brep, faces: &[FaceId], given: &[(FaceId, f64)]) -> Result<Brep, LocalError> {
    let reach: BTreeMap<_, _> = given.iter().map(|&(f, l)| (f, mm(l))).collect();
    with_cx(|cx| delete_faces_within(b, faces, &reach, cx)).map(|d| d.body)
}

fn ball_and_flats() -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let ball = with_cx(|cx| scx_make::sphere(&Frame::WORLD, mm(25.0), cx))
        .unwrap()
        .body;
    let b = of(&between([-20.0; 3], [20.0; 3]), &ball, BooleanOp::Intersect);
    let round = faces_where(&b, |s| matches!(s, Surface::Sphere(_)));
    let flats = faces_where(&b, |s| matches!(s, Surface::Plane(_)));
    assert_eq!((round.len(), flats.len()), (1, 6));
    (b, round, flats)
}

#[test]
fn a_ball_off_a_cube_gives_the_cube() {
    let (b, round, _) = ball_and_flats();
    let out = with_cx(|cx| delete_faces(&b, &round, cx)).unwrap().body;
    full_clean(&out);
    assert_eq!(out.faces().count(), 6);
    assert!(rel(vol(&out), 64_000.0) <= 1e-9);
    // No limit given is no limit.
    assert!(rel(vol(&within(&b, &round, &[]).unwrap()), 64_000.0) <= 1e-9);
}

/// Every flat held to 0.1, and each of them alone.
#[test]
fn a_ball_off_a_cube_keeps_to_the_reach_given() {
    let (b, round, flats) = ball_and_flats();
    let all: Vec<_> = flats.iter().map(|&f| (f, 0.1)).collect();
    let mut asks = vec![all.clone()];
    asks.extend(all.iter().map(|&x| vec![x]));
    for given in asks {
        let e = within(&b, &round, &given).unwrap_err();
        assert!(
            matches!(
                e,
                LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose { .. }))
            ),
            "{given:?}: {e:?}"
        );
    }
}

/// The cube of 40 from the origin with its twelve edges cut back by 8, and a gallows on its far
/// side whose post comes down to height `z` over the cut at `x = 0`, `z = 40`: `x` 1.5 to 3.5,
/// where the cut face is at most 35.5 high. Its parts differ in width, so no face spans two.
fn cut_cube_under_a_post(z: f64) -> (Brep, Vec<FaceId>) {
    let mut b = between([0.0; 3], [40.0; 3]);
    let half = 32.0 * FRAC_1_SQRT_2;
    for (z, x, y) in [
        (Vec3::Z, Vec3::X, Vec3::Y),
        (Vec3::X, Vec3::Y, Vec3::Z),
        (Vec3::Y, Vec3::Z, Vec3::X),
    ] {
        // |x| + |y| <= 32 about the middle: a square prism turned by 45 degrees.
        let (p, q) = ((x + y) * FRAC_1_SQRT_2, (y - x) * FRAC_1_SQRT_2);
        let corner = Point3::new(20.0, 20.0, 20.0) - p * half - q * half - z * 30.0;
        let at = Frame::new(corner, z, p).unwrap();
        let size = [32.0 * SQRT_2, 32.0 * SQRT_2, 60.0].map(mm);
        let prism = with_cx(|cx| scx_make::block(&at, size, cx)).unwrap().body;
        b = of(&b, &prism, BooleanOp::Intersect);
    }
    for (lo, hi) in [
        ([35.0, 18.0, 18.0], [60.0, 22.0, 22.0]),
        ([56.0, 17.0, 18.0], [60.0, 23.0, 60.0]),
        ([1.5, 18.0, 56.0], [60.0, 22.0, 60.0]),
        ([1.5, 19.0, z], [3.5, 21.0, 60.0]),
    ] {
        b = of(&b, &between(lo, hi), BooleanOp::Union);
    }
    let cuts = faces_where(&b, |s| match s {
        Surface::Plane(p) => {
            let n = p.frame().z();
            [n.x, n.y, n.z].iter().all(|c| c.abs() < 0.9)
        }
        _ => false,
    });
    assert_eq!(cuts.len(), 12);
    (b, cuts)
}

#[test]
fn a_post_in_the_corner_a_cut_took_off_is_met() {
    // Clear of the cube by 1: the cube, and the gallows past it.
    let (b, cuts) = cut_cube_under_a_post(41.0);
    let out = with_cx(|cx| delete_faces(&b, &cuts, cx)).unwrap().body;
    full_clean(&out);
    let gallows = 20.0 * 16.0 + (4.0 * 6.0 * 42.0 - 64.0) + 54.5 * 16.0 + 2.0 * 2.0 * 15.0;
    assert!(rel(vol(&out), 64_000.0 + gallows) <= 1e-9, "{}", vol(&out));
    // Three into the cube's corner, over the cut and 1.5 from the new edge.
    let (b, cuts) = cut_cube_under_a_post(37.0);
    let e = with_cx(|cx| delete_faces(&b, &cuts, cx)).unwrap_err();
    let said = format!("{e:?}");
    assert!(
        said.contains("PatchIntersectsFace") || said.contains("MeetsOtherFaces"),
        "{said}"
    );
}
