// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_tack_tests.rs`: a tack is an ellipsoid, half its length along the joint and
//! `r` across it, centred midway between the two faces' nearest points in the joint's section,
//! less both parts, kept on the outer side of each flat face, its piece in the corner. Placing
//! tacks along a path and refusing a gap wider than `r` are the app's; the gap itself is read
//! here.

use core::f64::consts::PI;

use scx_bodyq::{SectionNearest, face_normal_at, faces_nearest_in_section};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use super::{along, moved, moving};
use crate::sc_b12::{
    block, common, cut, cylinder, extrude_in, face_at, frame, inside, near, p3, polygon, reach_box,
    sound, sphere, vol,
};

/// A 20 long tack's radius: its length over 2.25.
const R: f64 = 20.0 / 2.25;
const X: [f64; 3] = [1.0, 0.0, 0.0];

fn v3(v: [f64; 3]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}

/// A part and a point on its face at the joint.
type Side<'a> = (&'a Brep, [f64; 3]);

/// The two faces' nearest points in the section at `on` square to `t`, and their distance.
fn feet(sides: [Side<'_>; 2], on: [f64; 3], t: [f64; 3]) -> ([[f64; 3]; 2], f64) {
    let faces = sides.map(|(b, q)| (b, face_at(b, q)));
    let mut budget = Budget::unlimited();
    match faces_nearest_in_section(faces, p3(on), v3(t), 1e-7, &mut budget, &Stop::new()) {
        Ok(SectionNearest::Found { points, gap, .. }) => (points.map(Point3::to_array), gap),
        other => panic!("nearest in the section at {on:?}: {other:?}"),
    }
}

/// The tack `length` long and `r` across at `on` on a joint running along the unit `t` there,
/// and the gap it bridges. `flat` says which sides are flat.
fn tack(
    sides: [Side<'_>; 2],
    on: [f64; 3],
    t: [f64; 3],
    [length, r]: [f64; 2],
    flat: [bool; 2],
) -> (Brep, f64) {
    let (feet, gap) = feet(sides, on, t);
    let normals = [0, 1].map(|k| {
        let (b, q) = sides[k];
        let mut budget = Budget::unlimited();
        face_normal_at(b, face_at(b, q), p3(feet[k]), &mut budget, &Stop::new())
            .unwrap()
            .unwrap()
    });
    let p = [0, 1, 2].map(|k| 0.5 * (feet[0][k] + feet[1][k]));
    let t = v3(t);
    let across = normals[0] + normals[1];
    let into = (across - t * across.dot(t)).normalized().unwrap().as_vec();
    // the app's axes, a left-handed set
    let map = Affine::from_axes(t * (length / 2.0), into * r, into.cross(t) * r, p3(p));
    let doc = Document::default();
    let mut ball = sphere([0.0; 3], 1.0).edit();
    ball.transform(&map, &doc).unwrap();
    let mut body = ball.finish(&doc).unwrap().0;
    for (part, _) in sides {
        body = cut(&body, part);
    }
    for k in (0..2).filter(|&k| flat[k]) {
        let f = frame(feet[k], normals[k].to_array(), t.to_array());
        let square = polygon(&[[-50.0, -50.0], [50.0, -50.0], [50.0, 50.0], [-50.0, 50.0]]);
        body = common(&body, &extrude_in(&f, square, Vec::new(), 0.0, 50.0));
    }
    // the piece in the corner, not one through a thin wall
    let corner = along(p, into.to_array(), r / 2.0);
    let lump = body
        .lumps()
        .map(|l| body.part(&[l], &doc).unwrap().0)
        .find(|b| inside(b, corner));
    (lump.unwrap(), gap)
}

/// Half of the ellipsoid of semi-axes `a`, `r` and `r`, cut through its centre, on the side of a
/// plane square to the cut and `d` past its centre that holds the centre; `m` is how far the
/// ellipsoid reaches square to that plane.
fn half([a, r]: [f64; 2], d: f64, m: f64) -> f64 {
    let u = d / m;
    a * r * r * PI / 2.0 * (2.0 / 3.0 + u - u * u * u / 3.0)
}

/// A quarter of the ellipsoid of a tack `length` long and [`R`] across.
fn quarter(length: f64) -> f64 {
    PI * (length / 2.0) * R * R / 3.0
}

fn plate() -> Brep {
    block([-100.0, -30.0, -8.0], [200.0, 60.0, 8.0])
}

/// A stem `thick` across, its foot at `z`.
fn stem(thick: f64, z: f64) -> Brep {
    block([-100.0, -thick / 2.0, z], [200.0, thick, 40.0])
}

/// `tacks_on_a_t_joint_are_quarter_domes_and_leave_the_parts_alone`,
/// `a_thin_stem_does_not_let_the_tack_through_to_its_far_side`,
/// `a_point_off_the_joint_is_moved_onto_it_and_one_too_far_is_refused` (the tack cut to 15 long)
/// and `a_stem_sunk_into_its_plate_takes_the_tack_in_the_corner_it_shows`: a quarter of the
/// ellipsoid each time, through none of the parts.
#[test]
fn a_tack_in_a_t_joint_s_corner_is_a_quarter_of_an_ellipsoid() {
    let plate = plate();
    for (what, thick, z, length) in [
        ("a T joint", 8.0, 0.0, 20.0),
        ("a tack cut to 15", 8.0, 0.0, 15.0),
        ("a 2 thick stem", 2.0, 0.0, 20.0),
        ("a stem sunk 1", 8.0, -1.0, 20.0),
    ] {
        let stem = stem(thick, z);
        let y = -thick / 2.0;
        let sides = [(&plate, [0.0, -20.0, 0.0]), (&stem, [0.0, y, 20.0])];
        let (body, gap) = tack(sides, [30.0, y, 0.0], X, [length, R], [true; 2]);
        assert!(gap.abs() < 1e-9, "{what}: gap {gap}");
        sound(what, &body);
        near(what, vol(&body), quarter(length), 1e-9);
        let (lo, hi) = reach_box(&body);
        let want = (
            [30.0 - length / 2.0, y - R, 0.0],
            [30.0 + length / 2.0, y, R],
        );
        for k in 0..3 {
            let (l, h) = (lo[k] - want.0[k], hi[k] - want.1[k]);
            assert!(l.abs() < 1e-6 && h.abs() < 1e-6, "{what}: {lo:?} {hi:?}");
        }
    }
}

/// `a_tack_on_a_butt_joint_is_half_a_dome` and `a_tack_bridges_a_butt_joint_s_gap_evenly`: half
/// the ellipsoid, as far to either side, the plates touching or 1 apart.
#[test]
fn a_tack_across_a_butt_joint_is_half_an_ellipsoid() {
    for open in [0.0, 1.0] {
        let what = format!("plates {open} apart");
        let left = block([-50.0, -30.0, -8.0], [50.0 - open / 2.0, 60.0, 8.0]);
        let right = block([open / 2.0, -30.0, -8.0], [50.0 - open / 2.0, 60.0, 8.0]);
        let sides = [(&left, [-10.0, 0.0, 0.0]), (&right, [10.0, 0.0, 0.0])];
        let on = [-open / 2.0, 0.0, 0.0];
        let (body, gap) = tack(sides, on, [0.0, 1.0, 0.0], [20.0, R], [true; 2]);
        assert!((gap - open).abs() < 1e-6, "{what}: gap {gap}");
        sound(&what, &body);
        near(&what, vol(&body), 2.0 * quarter(20.0), 1e-9);
        let (lo, hi) = reach_box(&body);
        assert!(
            (lo[0] + R).abs() < 1e-6 && (hi[0] - R).abs() < 1e-6 && lo[2].abs() < 1e-9,
            "{what}: {lo:?} {hi:?}"
        );
    }
}

/// `tacks_bridge_a_gap_with_a_notice_whether_the_joint_is_found_or_drawn`,
/// `the_gap_is_the_parts_distance_wherever_the_path_is_drawn`, the gap of
/// `a_gap_wider_than_the_tack_or_a_part_reaching_into_the_other_is_refused` and
/// `tacks_across_a_gap_follow_the_parts_turned_and_read_back` (which holds for
/// `tacks_on_a_found_joint_follow_the_parts_turned_and_read_back` too): a stem lifted off its
/// plate. The tack stands on the plate and beside the stem, centred halfway up the gap.
#[test]
fn a_tack_bridges_the_gap_under_a_lifted_stem() {
    let plate = plate();
    for (lift, places) in [
        (1.0, [[0.0, -4.0, 1.0], [0.0, -4.0, 0.0]]),
        (7.0, [[0.0, -4.0, 0.0], [0.0, -10.0, 3.5]]),
    ] {
        let stem = stem(8.0, lift);
        let sides = [(&plate, [0.0, -20.0, 0.0]), (&stem, [0.0, -4.0, 20.0])];
        let want = half([10.0, R], lift / 2.0, R);
        for on in places {
            let what = format!("lifted {lift}, the path through {on:?}");
            let (body, gap) = tack(sides, on, X, [20.0, R], [true; 2]);
            assert!((gap - lift).abs() < 1e-6, "{what}: gap {gap}");
            sound(&what, &body);
            near(&what, vol(&body), want, 1e-9);
            assert!(inside(&body, [0.0, -4.5, 0.5]), "{what}: the gap's mouth");
            let hi = reach_box(&body).1;
            assert!((hi[1] + 4.0).abs() < 1e-6, "{what}: under the stem {hi:?}");
        }

        let map = moving();
        let there = [&plate, &stem].map(|b| moved(b, &map));
        let at = |p: [f64; 3]| map.apply(p3(p)).to_array();
        let what = format!("lifted {lift}, moved");
        let (body, gap) = tack(
            [
                (&there[0], at([0.0, -20.0, 0.0])),
                (&there[1], at([0.0, -4.0, 20.0])),
            ],
            at(places[0]),
            map.apply_vec(v3(X)).to_array(),
            [20.0, R],
            [true; 2],
        );
        assert!((gap - lift).abs() < 1e-6, "{what}: gap {gap}");
        sound(&what, &body);
        near(&what, vol(&body), want, 1e-9);
        assert!(inside(&body, at([0.0, -4.5, 0.5])), "{what}: its place");
    }
    let stem = stem(8.0, 10.0);
    let sides = [(&plate, [0.0, -20.0, 0.0]), (&stem, [0.0, -4.0, 30.0])];
    let (_, gap) = feet(sides, [0.0, -4.0, 10.0], X);
    assert!((gap - 10.0).abs() < 1e-6 && gap > R, "10 apart: {gap}");
}

/// `a_tack_stays_at_its_place_where_the_gap_widens_along_the_joint`, and the same 3 up: a stem
/// whose lower edge rises 1 in 4 along x, `up` over the plate at the tack's middle. In the section
/// there, square to that edge, the plate is `up sqrt(17) / 4` away, at `x = up / 4`; the tack is
/// centred halfway, `up / 2` over the plate, its own length leaning with the edge.
#[test]
fn a_tack_keeps_its_place_where_the_gap_widens() {
    let plate = plate();
    let root = 17.0_f64.sqrt();
    let (c, s) = (4.0 / root, 1.0 / root);
    for up in [3.0, 8.0] {
        let what = format!("{up} up");
        // the box's x along the slope, its z square to it
        let f = frame([0.0, 0.0, up], [-s, 0.0, c], [c, 0.0, s]);
        let foot = polygon(&[[-24.0, -4.0], [24.0, -4.0], [24.0, 4.0], [-24.0, 4.0]]);
        let stem = extrude_in(&f, foot, Vec::new(), 0.0, 40.0);
        let sides = [(&plate, [0.0, -20.0, 0.0]), (&stem, [0.0, -4.0, up + 12.0])];
        let (body, gap) = tack(sides, [0.0, -4.0, up], [c, 0.0, s], [20.0, R], [true; 2]);
        assert!((gap - up * root / 4.0).abs() < 1e-6, "{what}: gap {gap}");
        sound(&what, &body);
        let reach = fmath::hypot(10.0 * s, R * c);
        near(&what, vol(&body), half([10.0, R], up / 2.0, reach), 1e-9);
        assert!(inside(&body, [up / 8.0, -4.5, 0.5]), "{what}: its place");
    }
}

/// `tacks_follow_a_tube_standing_on_a_plate`: three tacks 10 long about a rod of radius 10, the
/// rod itself their inner side all along. Across the joint at `y` along it the ellipsoid is a half
/// disc on the plate, of radius `r sqrt(1 - y^2 / 25)`, and the rod's side stands
/// `10 - sqrt(100 - y^2)` back from its middle: the tack there is the disc's part past it.
#[test]
fn a_tack_by_a_tube_meets_the_tube_all_along() {
    let plate = block([-40.0, -40.0, -8.0], [80.0, 80.0, 8.0]);
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 30.0);
    let r = 10.0 / 2.25;
    let n = 20_000;
    let step = PI / f64::from(n);
    let want: f64 = (0..n)
        .map(|i| {
            let t = -PI / 2.0 + (f64::from(i) + 0.5) * step;
            let (y, q) = (5.0 * fmath::sin(t), r * fmath::cos(t));
            let x = ((100.0 - y * y).sqrt() - 10.0).max(-q);
            let part = q * q * fmath::acos(x / q) - x * (q * q - x * x).max(0.0).sqrt();
            0.5 * part * 5.0 * fmath::cos(t) * step
        })
        .sum();
    // three over a half circle: the outer two's middles 5 along it from its ends
    for turn in [0.5, PI / 2.0, PI - 0.5] {
        let what = format!("at {turn}");
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        let sides = [
            (&plate, [30.0, 30.0, 0.0]),
            (&rod, [10.0 * cos, 10.0 * sin, 15.0]),
        ];
        let on = [10.0 * cos, 10.0 * sin, 0.0];
        let (body, gap) = tack(sides, on, [-sin, cos, 0.0], [10.0, r], [true, false]);
        assert!(gap.abs() < 1e-9, "{what}: gap {gap}");
        sound(&what, &body);
        near(&what, vol(&body), want, 1e-7);
        for side in [-0.4, 0.4] {
            let (sin, cos) = (fmath::sin(turn + side), fmath::cos(turn + side));
            assert!(
                inside(&body, [10.05 * cos, 10.05 * sin, 1.0]),
                "{what}: by the tube"
            );
            // on its side against the rod
            face_at(&body, [10.0 * cos, 10.0 * sin, 1.0]);
        }
    }
}
