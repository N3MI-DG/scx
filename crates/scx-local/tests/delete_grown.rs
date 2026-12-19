// Written for solidcorex. Apache-2.0.
//! The grown pick's queries (row PF4915): what SolidCraft's Delete Face takes along when the
//! plain pick refuses (`delete_faces_grown`, kernel `delete_face.rs`). Each pin test is
//! restated on the queries: the faces each rule adds, and the plain pick with them deleted
//! held to the closed form (the plate back: 60 x 40 x 10 = 24000, six faces) and the check.
//! The retry itself is the app's.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::FRAC_PI_3;

use crate::common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    DeleteRefusal, LocalError, LocalRefusal, delete_faces, emptied_rounds, fallen_lump,
    stranded_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// SolidCraft's `box_solid(lo, hi)`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(p3(lo), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// An upright cylinder of radius `r`, `h` tall, from `base`.
fn cylinder(base: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(p3(base), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The convex polyhedron of `corners` with `rings` as its faces (SolidCraft's
/// `convex_polyhedron` from the half-spaces those faces bound): each ring turned to face away
/// from the corners' centroid.
fn hull(corners: &[[f64; 3]], rings: &[&[usize]]) -> Brep {
    let pts: Vec<Point3> = corners.iter().map(|&c| p3(c)).collect();
    let mid = pts
        .iter()
        .fold(Vec3::ZERO, |s, p| s + (*p - Point3::ORIGIN))
        / pts.len() as f64;
    let rings: Vec<Vec<usize>> = rings
        .iter()
        .map(|r| {
            let (a, b, c) = (pts[r[0]], pts[r[1]], pts[r[2]]);
            if (b - a).cross(c - a).dot((a - Point3::ORIGIN) - mid) < 0.0 {
                r.iter().rev().copied().collect()
            } else {
                r.to_vec()
            }
        })
        .collect();
    with_cx(|cx| scx_make::polyhedron(&pts, &rings, cx))
        .unwrap()
        .body
}

/// A triangular prism's rings: ends 0-1-2 and 3-4-5, sides between.
const PRISM: [&[usize]; 5] = [
    &[0, 1, 2],
    &[3, 4, 5],
    &[0, 1, 4, 3],
    &[1, 2, 5, 4],
    &[2, 0, 3, 5],
];

/// A box's rings: bottom 0-3, top 4-7, sides between.
const BOX: [&[usize]; 6] = [
    &[0, 1, 2, 3],
    &[4, 5, 6, 7],
    &[0, 1, 5, 4],
    &[1, 2, 6, 5],
    &[2, 3, 7, 6],
    &[3, 0, 4, 7],
];

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

fn plate() -> Brep {
    block([0.0; 3], [60.0, 40.0, 10.0])
}

fn on_plate(b: &Brep) -> Brep {
    op(&plate(), b, BooleanOp::Union)
}

/// The face SolidCraft's pick at `p` names: the face `p` lies on.
fn picked(b: &Brep, p: [f64; 3]) -> FaceId {
    match scx_bodyq::classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        scx_bodyq::PointClass::On(Entity::Face(f)) => f,
        other => panic!("{p:?} is not on one face: {other:?}"),
    }
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plain pick is refused, its gap not closing.
fn refused(what: &str, b: &Brep, faces: &[FaceId]) {
    match with_cx(|cx| delete_faces(b, faces, cx)) {
        Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            ..
        }))) => {}
        other => panic!("{what}: {:?}", other.map(|d| d.body.faces().count())),
    }
}

/// `pick` with `added` deleted gives a solid of volume `want` (relatively within 1e-9) and
/// `faces` faces, clean under the full check (SolidCraft's `sound`).
fn heals_to(what: &str, b: &Brep, pick: FaceId, added: &[FaceId], want: f64, faces: usize) {
    let all: Vec<FaceId> = core::iter::once(pick)
        .chain(added.iter().copied())
        .collect();
    heals_all(what, b, &all, want, faces);
}

/// [`heals_to`] for every face of `all` deleted at once.
fn heals_all(what: &str, b: &Brep, all: &[FaceId], want: f64, faces: usize) {
    let done = with_cx(|cx| delete_faces(b, all, cx)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
    assert_eq!(done.body.faces().count(), faces, "{what}");
    let r = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The emptied rule's first round for `pick`.
fn emptied(b: &Brep, pick: FaceId) -> Vec<FaceId> {
    let rounds = with_cx(|cx| emptied_rounds(b, &[pick], cx)).unwrap();
    rounds.into_iter().next().unwrap_or_default()
}

/// A tetra on the plate: base (20, 10), (40, 10), (30, 30) on the plate's top (its planes run
/// on to z = 9, into the plate) and apex (30, 17, 20). The points on its three sloped faces.
fn tetra_on_a_plate() -> (Brep, [[f64; 3]; 3]) {
    let apex = [30.0, 17.0, 20.0];
    let at = |p: [f64; 3], s: f64| [0, 1, 2].map(|d| apex[d] + s * (p[d] - apex[d]));
    let base = [[20.0, 10.0, 10.0], [40.0, 10.0, 10.0], [30.0, 30.0, 10.0]];
    let low = base.map(|p| at(p, 1.1));
    let tetra = hull(
        &[low[0], low[1], low[2], apex],
        &[&[0, 1, 2], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]],
    );
    let mid = |i: usize, j: usize| [0, 1, 2].map(|d| (base[i][d] + base[j][d] + apex[d]) / 3.0);
    (on_plate(&tetra), [mid(0, 1), mid(1, 2), mid(2, 0)])
}

/// The ramp of SolidCraft's tests: z <= x / 2 over x <= 40, 10 <= y <= 30, z >= 9.
fn ramp() -> Brep {
    on_plate(&hull(
        &[
            [18.0, 10.0, 9.0],
            [40.0, 10.0, 9.0],
            [40.0, 10.0, 20.0],
            [18.0, 30.0, 9.0],
            [40.0, 30.0, 9.0],
            [40.0, 30.0, 20.0],
        ],
        &PRISM,
    ))
}

/// `one_face_of_a_tetra_or_a_ramp_takes_the_faces_the_heal_empties` (kernel
/// `delete_face.rs`): one face of a tetra on a plate, or a ramp's slope, is refused; the
/// closure would shrink the other two sloped faces (the ramp's two sides and its back) to
/// nothing, and with them the plate comes back.
#[test]
fn one_face_of_a_tetra_or_a_ramp_empties_the_rest_and_with_them_gives_the_plate() {
    let (tetra, sides) = tetra_on_a_plate();
    for p in sides {
        let face = picked(&tetra, p);
        refused("tetra", &tetra, &[face]);
        let added = emptied(&tetra, face);
        let want: Vec<FaceId> = sides
            .iter()
            .filter(|&&q| q != p)
            .map(|&q| picked(&tetra, q))
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect();
        assert_eq!(added, want, "{p:?}");
        heals_to("tetra", &tetra, face, &added, 24000.0, 6);
    }
    let ramp = ramp();
    let slope = picked(&ramp, [30.0, 20.0, 15.0]);
    refused("ramp", &ramp, &[slope]);
    let added = emptied(&ramp, slope);
    let mut want: Vec<FaceId> = [[30.0, 10.0, 12.0], [30.0, 30.0, 12.0], [40.0, 20.0, 15.0]]
        .iter()
        .map(|&p| picked(&ramp, p))
        .collect();
    want.sort_unstable();
    assert_eq!(added, want);
    heals_to("ramp", &ramp, slope, &added, 24000.0, 6);
}

/// `one_wall_of_a_notch_takes_the_other_wall_along` (kernel `delete_face.rs`): one wall of a
/// V notch through a block's front, or of an arrow notched in a plate's back edge, is
/// refused; the closure shrinks the other wall to its mouth edge, and with it the block
/// (8000) or the plate (24000) comes back.
#[test]
fn one_wall_of_a_notch_empties_the_other_and_with_it_gives_the_block() {
    let notch = hull(
        &[
            [14.0, -1.0, -1.0],
            [26.0, -1.0, -1.0],
            [20.0, 5.0, -1.0],
            [14.0, -1.0, 11.0],
            [26.0, -1.0, 11.0],
            [20.0, 5.0, 11.0],
        ],
        &PRISM,
    );
    let notched = op(
        &block([0.0; 3], [40.0, 20.0, 10.0]),
        &notch,
        BooleanOp::Subtract,
    );
    let arrow = hull(
        &[
            [24.0, 41.0, -1.0],
            [36.0, 41.0, -1.0],
            [30.0, 35.0, -1.0],
            [24.0, 41.0, 11.0],
            [36.0, 41.0, 11.0],
            [30.0, 35.0, 11.0],
        ],
        &PRISM,
    );
    let arrowed = op(&plate(), &arrow, BooleanOp::Subtract);
    for (body, wall, other, whole) in [
        (&notched, [17.5, 2.5, 5.0], [22.5, 2.5, 5.0], 8000.0),
        (&arrowed, [27.5, 37.5, 5.0], [32.5, 37.5, 5.0], 24000.0),
    ] {
        let face = picked(body, wall);
        refused("notch", body, &[face]);
        let added = emptied(body, face);
        assert_eq!(added, [picked(body, other)], "{wall:?}");
        heals_to("notch", body, face, &added, whole, 6);
    }
}

/// `a_round_loop_face_is_never_taken_as_emptied` (kernel `delete_face.rs`): a counterbore's
/// wall or a stepped pin's lower wall picked: the ring beside it (a counterbore's floor, the
/// pin's shoulder) has round loops only, fewer than three corners before any move, and is
/// never emptied.
#[test]
fn a_round_loop_face_is_never_emptied() {
    let counterbored = op(
        &op(
            &plate(),
            &cylinder([30.0, 20.0, 7.0], 6.0, 4.0),
            BooleanOp::Subtract,
        ),
        &cylinder([30.0, 20.0, -1.0], 3.0, 12.0),
        BooleanOp::Subtract,
    );
    let stepped = op(
        &on_plate(&cylinder([30.0, 20.0, 10.0], 5.0, 5.0)),
        &cylinder([30.0, 20.0, 15.0], 3.0, 5.0),
        BooleanOp::Union,
    );
    for (body, at) in [
        (&counterbored, [30.0, 26.0, 8.5]),
        (&stepped, [30.0, 25.0, 12.5]),
    ] {
        let wall = picked(body, at);
        let rounds = with_cx(|cx| emptied_rounds(body, &[wall], cx)).unwrap();
        assert!(rounds.is_empty(), "{at:?}: {rounds:?}");
    }
}

/// `a_boss_or_pocket_that_cannot_stand_goes_whole` (kernel `delete_face.rs`): what is left of
/// a boss or pocket that no longer closes round goes whole: a box boss short of a side or its
/// top, a ramp short of a side, a truncated pyramid short of a side, a pin short of its top, a
/// pocket short of a wall or its floor. The plain pick is refused; with the rest of the lump
/// the plate comes back.
#[test]
fn a_boss_or_pocket_that_cannot_stand_goes_whole() {
    let boss = on_plate(&block([20.0, 10.0, 10.0], [40.0, 30.0, 20.0]));
    let frustum = on_plate(&hull(
        &[
            [19.0, 9.0, 9.0],
            [41.0, 9.0, 9.0],
            [41.0, 31.0, 9.0],
            [19.0, 31.0, 9.0],
            [25.0, 15.0, 15.0],
            [35.0, 15.0, 15.0],
            [35.0, 25.0, 15.0],
            [25.0, 25.0, 15.0],
        ],
        &BOX,
    ));
    let pin = on_plate(&cylinder([30.0, 20.0, 10.0], 5.0, 10.0));
    let pocket = op(
        &plate(),
        &block([20.0, 10.0, 5.0], [40.0, 30.0, 11.0]),
        BooleanOp::Subtract,
    );
    let ramp = ramp();
    let cases = [
        ("box boss side", &boss, [20.0, 20.0, 15.0], 4),
        ("box boss top", &boss, [30.0, 20.0, 20.0], 4),
        ("ramp side", &ramp, [35.0, 10.0, 12.0], 3),
        ("truncated pyramid side", &frustum, [22.0, 20.0, 12.0], 4),
        ("pin top", &pin, [30.0, 20.0, 20.0], 1),
        ("pocket wall", &pocket, [20.0, 20.0, 7.0], 4),
        ("pocket floor", &pocket, [30.0, 20.0, 5.0], 4),
    ];
    for (name, body, at, count) in cases {
        let face = picked(body, at);
        refused(name, body, &[face]);
        let added = fallen_lump(body, &[face]).unwrap_or_else(|| panic!("{name}"));
        assert_eq!(added.len(), count, "{name}: {added:?}");
        assert!(!added.contains(&face), "{name}");
        heals_to(name, body, face, &added, 24000.0, 6);
    }
}

/// `a_lump_past_the_bounds_keeps_the_plain_refusal` (kernel `delete_face.rs`): a lump that
/// still closes round, or is not a lump on a base, adds nothing: a boss flush with the
/// plate's edge (no footprint loop), a boss and a low wide disc over half the body's span. A
/// truncated pyramid's top and a hex boss's side, which heal plain in the pin, grow nothing
/// either. The hex side heals plain here too; the pyramid's top (all four sides closing to one
/// apex) is refused plain here, a gap of the closure itself, not of these queries.
#[test]
fn a_lump_past_the_bounds_adds_nothing() {
    let flush = on_plate(&block([0.0, 10.0, 10.0], [20.0, 30.0, 20.0]));
    let big = on_plate(&block([5.0, 5.0, 10.0], [55.0, 35.0, 40.0]));
    let disc = on_plate(&cylinder([30.0, 20.0, 10.0], 19.0, 5.0));
    for (name, body, at) in [
        ("flush side", &flush, [20.0, 20.0, 15.0]),
        ("flush top", &flush, [10.0, 20.0, 20.0]),
        ("big side", &big, [5.0, 20.0, 25.0]),
        ("wide disc top", &disc, [30.0, 20.0, 15.0]),
    ] {
        let face = picked(body, at);
        assert_eq!(fallen_lump(body, &[face]), None, "{name}");
    }
    let frustum = on_plate(&hull(
        &[
            [19.0, 9.0, 9.0],
            [41.0, 9.0, 9.0],
            [41.0, 31.0, 9.0],
            [19.0, 31.0, 9.0],
            [25.0, 15.0, 15.0],
            [35.0, 15.0, 15.0],
            [35.0, 25.0, 15.0],
            [25.0, 25.0, 15.0],
        ],
        &BOX,
    ));
    // A hexagon of apothem 8 about (30, 20), from z = 9 to 20; corners at radius 8 / cos 30°.
    let r = 8.0 / fmath::cos(FRAC_PI_3 / 2.0);
    let corner = |k: usize, z: f64| {
        let t = (k as f64 + 0.5) * FRAC_PI_3;
        [30.0 + r * fmath::cos(t), 20.0 + r * fmath::sin(t), z]
    };
    let corners: Vec<[f64; 3]> = (0..6)
        .map(|k| corner(k, 9.0))
        .chain((0..6).map(|k| corner(k, 20.0)))
        .collect();
    let sides: Vec<[usize; 4]> = (0..6)
        .map(|k| [k, (k + 1) % 6, (k + 1) % 6 + 6, k + 6])
        .collect();
    let mut rings: Vec<&[usize]> = vec![&[0, 1, 2, 3, 4, 5], &[6, 7, 8, 9, 10, 11]];
    rings.extend(sides.iter().map(|s| &s[..]));
    let hex = on_plate(&hull(&corners, &rings));
    for (name, body, at) in [
        ("frustum top", &frustum, [30.0, 20.0, 15.0]),
        ("hex side", &hex, [38.0, 20.0, 15.0]),
    ] {
        let face = picked(body, at);
        assert_eq!(fallen_lump(body, &[face]), None, "{name}");
        let rounds = with_cx(|cx| emptied_rounds(body, &[face], cx)).unwrap();
        assert!(rounds.is_empty(), "{name}: {rounds:?}");
    }
    let side = picked(&hex, [38.0, 20.0, 15.0]);
    with_cx(|cx| delete_faces(&hex, &[side], cx)).unwrap_or_else(|e| panic!("hex side: {e:?}"));
}

/// `the_grown_entry_takes_the_wall_side_left_standing` (kernel `delete_face.rs`, #23699): a
/// wall 40 x 120 x 80 on a 400 x 200 x 40 plate, its top, ends and one side picked, leaves
/// the other side stranded: it is the one face added, and with it the plate comes back
/// (3,200,000, six faces).
#[test]
fn the_wall_side_left_standing_is_stranded_and_with_it_gives_the_plate() {
    let body = op(
        &block([0.0; 3], [400.0, 200.0, 40.0]),
        &block([180.0, 40.0, 40.0], [220.0, 160.0, 120.0]),
        BooleanOp::Union,
    );
    let picks: Vec<FaceId> = [
        [200.0, 100.0, 120.0],
        [220.0, 100.0, 80.0],
        [200.0, 40.0, 80.0],
        [200.0, 160.0, 80.0],
    ]
    .iter()
    .map(|&p| picked(&body, p))
    .collect();
    refused("one side left", &body, &picks);
    let other = picked(&body, [180.0, 100.0, 80.0]);
    assert_eq!(stranded_faces(&body, &picks), [other]);
    let all: Vec<FaceId> = picks.iter().copied().chain([other]).collect();
    let done = with_cx(|cx| delete_faces(&body, &all, cx)).unwrap();
    let v = vol(&done.body);
    assert!((v - 3_200_000.0).abs() <= 1e-9 * 3_200_000.0, "{v}");
    assert_eq!(done.body.faces().count(), 6);
}

/// t2's hull (review 1218zzB6): its top's gap has two collapses, the four corners to
/// (+-10, 0, 0) (shrinking the triangle at (6, 0, 4) to its tip) and to (0, +-10, 10), which
/// the closure chooses. The top alone heals (five faces, volume 664: the wedge
/// 20 x 20 x 10 / 2 = 2000 less the corners cut by the two end faces, by the divergence
/// theorem over the healed faces), so the emptied rule names nothing of the losing collapse.
fn clipped_hull() -> Brep {
    hull(
        &[
            [-8.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [-2.0, -8.0, 8.0],
            [2.0, -8.0, 8.0],
            [2.0, 8.0, 8.0],
            [-2.0, 8.0, 8.0],
            [-8.0, -2.0, 2.0],
            [-8.0, 2.0, 2.0],
        ],
        &[
            &[2, 3, 4, 5],
            &[0, 1, 3, 2, 6],
            &[1, 3, 4],
            &[1, 0, 7, 5, 4],
            &[2, 5, 7, 6],
            &[0, 6, 7],
        ],
    )
}

/// The losing collapse of a gap that closes is not read: the hull's top heals alone and its
/// triangle (6, 0, 4), which only the discarded collapse empties, is never named.
#[test]
fn a_collapse_the_closure_discards_empties_nothing() {
    let hull = clipped_hull();
    let top = picked(&hull, [0.0, 0.0, 8.0]);
    let tri = picked(&hull, [6.0, 0.0, 4.0]);
    heals_all("hull top", &hull, &[top], 664.0, 5);
    let rounds = with_cx(|cx| emptied_rounds(&hull, &[top], cx)).unwrap();
    assert!(rounds.iter().all(|r| !r.contains(&tri)), "{rounds:?}");
}

/// The hull beside a block [12, 50] x [0, 20] x [0, 10] with a V notch through its front at
/// x = 30: the hull's top and the notch's left wall picked. The top closes, the wall does
/// not; the emptied rule adds the notch's other wall alone (not the hull's triangle), and
/// with it both heal: 11 faces, 664 + 38 x 20 x 10 = 8264.
#[test]
fn an_independent_refusal_adds_only_its_own_emptied_face() {
    let notch = hull(
        &[
            [24.0, -1.0, -1.0],
            [36.0, -1.0, -1.0],
            [30.0, 5.0, -1.0],
            [24.0, -1.0, 11.0],
            [36.0, -1.0, 11.0],
            [30.0, 5.0, 11.0],
        ],
        &PRISM,
    );
    let notched = op(
        &block([12.0, 0.0, 0.0], [50.0, 20.0, 10.0]),
        &notch,
        BooleanOp::Subtract,
    );
    let both = op(&clipped_hull(), &notched, BooleanOp::Union);
    let top = picked(&both, [0.0, 0.0, 8.0]);
    let wall = picked(&both, [27.5, 2.5, 5.0]);
    let mate = picked(&both, [32.5, 2.5, 5.0]);
    refused("hull and notch", &both, &[top, wall]);
    let rounds = with_cx(|cx| emptied_rounds(&both, &[top, wall], cx)).unwrap();
    assert_eq!(
        rounds.first().map(Vec::as_slice),
        Some(&[mate][..]),
        "{rounds:?}"
    );
    heals_all("hull and notch", &both, &[top, wall, mate], 8264.0, 11);
}

/// Four V notches through the plate's front at x = 9, 23, 37, 51, one wall of each picked:
/// the gaps are independent, so one round names every other wall, and with them the plate
/// comes back (six faces, 24000).
#[test]
fn independent_gaps_are_emptied_in_one_round() {
    let (body, walls, mates) = four_notches();
    refused("four notches", &body, &walls);
    let rounds = with_cx(|cx| emptied_rounds(&body, &walls, cx)).unwrap();
    assert_eq!(rounds.first(), Some(&mates), "{rounds:?}");
    let all: Vec<FaceId> = walls.iter().chain(&mates).copied().collect();
    heals_all("four notches", &body, &all, 24000.0, 6);
}

/// The plate with four V notches through its front at x = 9, 23, 37, 51: the body, one wall
/// of each notch (the pick) and the other walls (its mates) in id order.
fn four_notches() -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let mut body = plate();
    let at = [9.0, 23.0, 37.0, 51.0];
    for x in at {
        let notch = hull(
            &[
                [x - 6.0, -1.0, -1.0],
                [x + 6.0, -1.0, -1.0],
                [x, 5.0, -1.0],
                [x - 6.0, -1.0, 11.0],
                [x + 6.0, -1.0, 11.0],
                [x, 5.0, 11.0],
            ],
            &PRISM,
        );
        body = op(&body, &notch, BooleanOp::Subtract);
    }
    let walls: Vec<FaceId> = at
        .iter()
        .map(|&x| picked(&body, [x - 2.5, 2.5, 5.0]))
        .collect();
    let mut mates: Vec<FaceId> = at
        .iter()
        .map(|&x| picked(&body, [x + 2.5, 2.5, 5.0]))
        .collect();
    mates.sort_unstable();
    (body, walls, mates)
}

/// The least budget limit under which `query` answers (doubling, then halving the gap).
fn least_limit<T>(mut query: impl FnMut(u64) -> Result<T, LocalError>) -> u64 {
    let mut hi = 1;
    while query(hi).is_err() {
        hi *= 2;
        assert!(hi < 1 << 30, "no limit answers");
    }
    let mut lo = 0;
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if query(mid).is_ok() {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

/// One budget for the whole query (t2 1218zzBM): the four-notch pick's rounds share it.
/// Round one closes the walls and names the mates; round two closes walls and mates and
/// finds nothing more, and is paid for too. Round two's cost is the least limit of the
/// query on walls and mates (its one round); a limit that covers round one but not both
/// rounds is exhausted in round two, an error with no partial answer, where a budget made
/// afresh per round would have answered. Round one's cost here is inferred (the whole less
/// round two), which assumes the rounds share the budget: the unit test of the same name in
/// `src/grown.rs` measures each round on the private `emptied` and fails with a budget made
/// afresh per round (t2 1218zzBY).
#[test]
fn a_budget_spent_in_a_later_round_is_exhausted_not_partial() {
    let (body, walls, mates) = four_notches();
    let d = doc();
    let query = |faces: &[FaceId], limit: u64| {
        let mut plain = PlainCx::with_budget(limit);
        emptied_rounds(&body, faces, &mut plain.cx(&d))
    };
    let all: Vec<FaceId> = walls.iter().chain(&mates).copied().collect();
    let second = least_limit(|limit| query(&all, limit));
    let whole = least_limit(|limit| query(&walls, limit));
    assert!(second > 0 && whole > second, "{second} {whole}");
    let first = whole - second;
    let answer = query(&walls, whole).unwrap();
    assert_eq!(answer, [mates], "{answer:?}");
    for limit in [first, whole - 1] {
        let spent = query(&walls, limit);
        assert!(
            matches!(&spent, Err(e) if format!("{e:?}").contains("Exhausted")),
            "limit {limit} of {whole} ({first} + {second}): {spent:?}"
        );
    }
}

/// A stop or an exhausted budget is the query's answer, not an empty one: the ramp's slope
/// read with the stop set, or with no budget, is an error.
#[test]
fn a_stop_or_an_exhausted_budget_is_not_an_empty_answer() {
    let ramp = ramp();
    let slope = picked(&ramp, [30.0, 20.0, 15.0]);
    let stop = Stop::new();
    stop.set();
    let d = doc();
    let mut plain = PlainCx::new();
    let stopped = emptied_rounds(&ramp, &[slope], &mut plain.cx_stopping(&d, &stop));
    assert!(matches!(stopped, Err(LocalError::Stopped)), "{stopped:?}");
    let mut none = PlainCx::with_budget(0);
    let spent = emptied_rounds(&ramp, &[slope], &mut none.cx(&d));
    assert!(spent.is_err(), "{spent:?}");
}
