// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-forms/src/form_cage/pull.rs` (pin a04dce878a, #32523), which has no upstream.
// Changes: the pin's inline tests, places as `Point3` and directions as `Vec3`; `det::sin`/`cos`
// are `scx_num::fmath`. Every expected value is the pin's, worked out by hand in its comments.
//! The pin's tests of the pull walks.

use super::*;
use scx_num::fmath;

const ON: f64 = 1e-9;

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn close(a: Point3, b: Point3) -> bool {
    a.distance(b) < ON
}

fn close_v(a: Vec3, b: Vec3) -> bool {
    (a - b).length() < ON
}

/// A probe of a target whose nearest point is `foot`, facing `normal`, with the point `gap`
/// outside its material (negative: inside).
fn probe((foot, normal, gap): (Point3, Vec3, f64)) -> Probe {
    let side = match gap {
        gap if gap.abs() < 1e-12 => Side::On,
        gap if gap > 0.0 => Side::Outside,
        _ => Side::Inside,
    };
    let normal = Some(normal);
    Probe { foot, side, normal }
}

/// Lands one walk on a target given as [`probe`] takes it.
fn walk(
    point: Point3,
    aim: Aim,
    offset: f64,
    target: impl Fn(Point3) -> (Point3, Vec3, f64),
) -> Landing {
    let measure = |points: &[Point3]| points.iter().map(|&q| Some(probe(target(q)))).collect();
    land(&[Start { point, aim }], offset, ON, measure).unwrap()[0]
}

fn lands(landing: Landing, at: Point3) -> bool {
    matches!(landing, Landing::At(point) if close(point, at))
}

/// An L-shaped solid: the box -10..10 x -10..10 x -5..5 without the quadrant x > 0, y > 0.
/// Worked out here from its outline in XY: the nearest of the outline's segments (the first wins
/// a tie), or of the top and bottom faces.
fn l(q: Point3) -> (Point3, Vec3, f64) {
    const OUTLINE: [[f64; 2]; 6] = [
        [-10.0, -10.0],
        [10.0, -10.0],
        [10.0, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
        [-10.0, 10.0],
    ];
    let within = q.x.abs() <= 10.0 && q.y.abs() <= 10.0 && !(q.x > 0.0 && q.y > 0.0);
    let cap = v(0.0, 0.0, 1f64.copysign(q.z));
    let up = q.z.abs() - 5.0;
    let top = p(q.x, q.y, 5.0f64.copysign(q.z));
    if within && up > 0.0 {
        return (top, cap, up);
    }
    let mut best = (Point3::ORIGIN, Vec3::ZERO, f64::INFINITY);
    for (a, b) in OUTLINE.iter().zip(OUTLINE.iter().cycle().skip(1)) {
        let (a, b) = (p(a[0], a[1], 0.0), p(b[0], b[1], 0.0));
        let (along, off) = (b - a, p(q.x, q.y, 0.0) - a);
        let r = a + along * (off.dot(along) / along.length_squared()).clamp(0.0, 1.0);
        let foot = p(r.x, r.y, q.z.clamp(-5.0, 5.0));
        if q.distance(foot) < best.2 - 1e-12 {
            let normal = v(along.y, -along.x, 0.0) / along.length();
            best = (foot, normal, q.distance(foot));
        }
    }
    match within {
        true if best.2 > -up => (top, cap, up),
        true => (best.0, best.1, -best.2),
        false => best,
    }
}

/// Pulls `point` to its nearest point of the L the way the caller does: the foot, the side next
/// to it, the first guess, the walk.
fn pull_to_l(point: Point3, offset: f64) -> Landing {
    let Probe { foot, normal, .. } = probe(l(point));
    let side = side_probe(point, foot, ON).map_or(Side::On, |q| probe(l(q)).side);
    let guess = first_guess(point, foot, side, normal, offset, ON).unwrap();
    walk(guess, Aim::Nearest, offset, l)
}

/// Where a walk along `d` starts from its crossing with the L.
fn start_on_l(crossing: Point3, d: Vec3, offset: f64) -> Point3 {
    let [ahead, behind] = line_probes(crossing, d, ON).unwrap();
    let sides = [ahead, behind].map(|q| probe(l(q)).side);
    let start = line_start(crossing, d, sides[0], sides[1], offset, ON).unwrap();
    assert!(close(start, ahead));
    start
}

#[test]
fn without_offset_the_point_lands_on_its_foot() {
    let foot = p(10.0, 2.0, 3.0);
    let guess = first_guess(p(14.0, 2.0, 3.0), foot, Side::Outside, None, 0.0, 1e-6);
    assert_eq!(guess.unwrap(), foot);
    let landed = walk(foot, Aim::Nearest, 0.0, |_| panic!("nothing to measure"));
    assert_eq!(landed, Landing::At(foot));
}

#[test]
fn the_first_guess_keeps_the_side_the_point_lies_on() {
    // A box face at x = 10, outward +X; the point 4 mm outside, then 3 mm inside. Off a convex
    // edge (along Z at x = y = 10): 1 mm along (3, 4, 0) / 5, the rounded edge. On the target:
    // the (unitised) normal.
    let (face, edge, on) = (p(10.0, 2.0, 3.0), p(10.0, 10.0, 5.0), p(0.0, 0.0, 5.0));
    let (x, up) = (Some(Vec3::X), Some(v(0.0, 0.0, 2.0)));
    for (point, foot, side, normal, offset, at) in [
        (
            p(14.0, 2.0, 3.0),
            face,
            Side::Outside,
            x,
            1.0,
            p(11.0, 2.0, 3.0),
        ),
        (
            p(14.0, 2.0, 3.0),
            face,
            Side::Outside,
            x,
            -0.5,
            p(9.5, 2.0, 3.0),
        ),
        (
            p(7.0, 2.0, 3.0),
            face,
            Side::Inside,
            x,
            2.0,
            p(12.0, 2.0, 3.0),
        ),
        (
            p(13.0, 14.0, 5.0),
            edge,
            Side::Outside,
            x,
            1.0,
            p(10.6, 10.8, 5.0),
        ),
        (on, on, Side::On, up, 1.5, p(0.0, 0.0, 6.5)),
        (
            p(0.0, 0.0, 9.0),
            on,
            Side::Outside,
            None,
            1.0,
            p(0.0, 0.0, 6.0),
        ),
    ] {
        let q = first_guess(point, foot, side, normal, offset, 1e-6).unwrap();
        assert!(close(q, at), "{q:?} {at:?}");
    }
    // A point on the target needs a normal for an offset.
    assert!(first_guess(on, on, Side::On, None, 1.0, 1e-6).is_err());
}

#[test]
fn the_side_probe_sits_a_hair_off_the_foot_towards_the_point() {
    let foot = p(1.0, 2.0, 3.0);
    let up = |z: f64| foot + Vec3::Z * z;
    let found = side_probe(up(10.0), foot, 1e-6).unwrap();
    assert!(close(found, up(1.6e-5)), "{found:?}");
    // Nearer than that: the point itself. On the target: none.
    assert_eq!(side_probe(up(1e-5), foot, 1e-6), Some(up(1e-5)));
    assert_eq!(side_probe(up(1e-7), foot, 1e-6), None);
}

#[test]
fn signed_distance_is_negative_inside_and_its_gradient_points_out() {
    let foot = p(10.0, 0.0, 0.0);
    for (point, side, normal, value, gradient) in [
        (
            p(13.0, 4.0, 0.0),
            Side::Outside,
            None,
            5.0,
            v(0.6, 0.8, 0.0),
        ),
        (p(7.0, 0.0, 0.0), Side::Inside, None, -3.0, Vec3::X),
        (foot, Side::On, Some(Vec3::X * 2.0), 0.0, Vec3::X),
    ] {
        let found = signed_distance(point, Probe { foot, side, normal }).unwrap();
        assert!((found.value - value).abs() < 1e-12, "{found:?}");
        assert!(close_v(found.gradient, gradient), "{found:?}");
    }
    let (side, normal) = (Side::On, None);
    assert_eq!(signed_distance(foot, Probe { foot, side, normal }), None);
}

#[test]
fn at_the_inner_corner_of_an_l_points_land_the_offset_from_both_faces() {
    // Three points, 1 mm offset. By hand: at the inner corner (the edge x = y = 0) the only place
    // in the plane z = 0 that is 1 mm from both inner faces x = 0 and y = 0 (and farther from
    // every other face) is (1, 1, 0).
    let corner = p(1.0, 1.0, 0.0);
    // (-0.3, -0.4, 0) lies inside, 0.5 mm from the corner edge. The first guess goes 1 mm from
    // the edge, out the way it came: (0.6, 0.8, 0), only 0.6 mm from x = 0. The walk goes 0.4
    // along +X to (1, 0.8, 0), 0.8 from y = 0, then 0.2 along +Y to (1, 1, 0).
    assert!(lands(pull_to_l(p(-0.3, -0.4, 0.0), 1.0), corner));
    // (0.5, 0.3, 0) lies outside, nearest y = 0: first (0.5, 1, 0), 0.5 from x = 0; then
    // (1, 1, 0).
    assert!(lands(pull_to_l(p(0.5, 0.3, 0.0), 1.0), corner));
    // (0, -5, 0) lies inside, 5 mm from the corner edge and from the face y = -10. With its foot
    // at the edge, the first guess (0, 1, 0) lies on the face x = 0; its normal (+X) takes it to
    // (1, 1, 0).
    let below = p(0.0, -5.0, 0.0);
    let guess = first_guess(below, Point3::ORIGIN, Side::Inside, None, 1.0, ON).unwrap();
    assert!(close(guess, p(0.0, 1.0, 0.0)));
    assert!(lands(walk(guess, Aim::Nearest, 1.0, l), corner));
    // Into the material: -1 mm under the outer face y = -10 from (2, -7, 0): (2, -9, 0).
    assert!(lands(pull_to_l(p(2.0, -7.0, 0.0), -1.0), p(2.0, -9.0, 0.0)));
    // A point outside far from the corner keeps the plain offset: 1 mm off x = 10.
    assert!(lands(
        pull_to_l(p(14.0, -5.0, 0.0), 1.0),
        p(11.0, -5.0, 0.0)
    ));
}

#[test]
fn a_gap_narrower_than_twice_the_offset_is_missed_not_guessed() {
    // Two slabs, x <= -0.5 and x >= 0.5: a 1 mm gap holds no place 1 mm from both.
    let slabs = |q: Point3| {
        let side = if q.x < 0.0 { -1.0 } else { 1.0 };
        (p(0.5 * side, q.y, q.z), Vec3::X * -side, 0.5 - q.x.abs())
    };
    let (point, aim, offset) = (p(0.1, 0.0, 0.0), Aim::Nearest, 1.0);
    match walk(point, aim, offset, slabs) {
        Landing::Missed(distance) => assert!(distance < 1.0 - 1e-6, "{distance}"),
        other => panic!("{other:?}"),
    }
    // Unmeasured where the target cannot be measured.
    let blind = land(&[Start { point, aim }], offset, ON, |q| vec![None; q.len()]);
    assert_eq!(blind.unwrap(), vec![Landing::Unmeasured]);
}

#[test]
fn a_line_walk_stops_at_the_first_place_at_the_offset_or_misses() {
    // Along +Y at x = 2 from inside the L: it crosses y = 0 at (2, 0, 0); 1 mm out along the line
    // is (2, 1, 0), 1 mm from y = 0 and 2 mm from x = 0.
    let y = Aim::Line(Vec3::Y);
    let start = start_on_l(p(2.0, 0.0, 0.0), Vec3::Y, 1.0);
    assert!(lands(walk(start, y, 1.0, l), p(2.0, 1.0, 0.0)));
    // Along the diagonal through the inner corner edge: (1, 1, 0), 1 mm from both inner faces
    // (sqrt 2 from the edge).
    let d = v(1.0, 1.0, 0.0) / 2f64.sqrt();
    let start = start_on_l(Point3::ORIGIN, d, 1.0);
    assert!(lands(walk(start, Aim::Line(d), 1.0, l), p(1.0, 1.0, 0.0)));
    // Along +Y at x = 0.5: past y = 0 the line runs 0.5 mm from the face x = 0 for good, so no
    // place on it is 1 mm off the L.
    match walk(start_on_l(p(0.5, 0.0, 0.0), Vec3::Y, 1.0), y, 1.0, l) {
        Landing::Missed(distance) => {
            assert!((distance - 0.5).abs() < ON, "{distance}");
        }
        other => panic!("{other:?}"),
    }
    // Up through y = -10: a negative offset starts inside and stops 1 mm in, at (2, -9, 0).
    let crossing = p(2.0, -10.0, 0.0);
    let start = start_on_l(crossing, Vec3::Y, -1.0);
    assert!(lands(
        walk(start, Aim::Line(-Vec3::Y), -1.0, l),
        p(2.0, -9.0, 0.0)
    ));
    // A line that only touches the target (both probes outside) has no start.
    let touching = line_start(crossing, Vec3::X, Side::Outside, Side::Outside, 1.0, ON);
    assert_eq!(touching, None);
}

#[test]
fn a_grazing_line_overshoots_into_a_bracket_and_still_lands() {
    // The plane z = 0 seen along a line at 60 degrees to its normal: the distance grows at half
    // the step, so Newton's step lands at once; at 87 degrees safe steps and Newton's reach it
    // too.
    let plane = |q: Point3| (p(q.x, q.y, 0.0), Vec3::Z, q.z);
    for degrees in [60.0f64, 87.0] {
        let a = degrees.to_radians();
        let d = v(fmath::sin(a), 0.0, fmath::cos(a));
        let lift = Vec3::Z * 1e-6;
        let (start, at) = (
            lift.to_point(),
            (d * ((2.0 - 1e-6) / d.z) + lift).to_point(),
        );
        let landed = walk(start, Aim::Line(d), 2.0, plane);
        assert!(
            matches!(landed, Landing::At(point) if (point.z - 2.0).abs() < ON && point.distance(at) < 1e-7),
            "{degrees}: {landed:?}"
        );
    }
    // A ball of radius 5 at the origin, the line x = 0, y = 4 along +Z from where it crosses the
    // ball (z = 3). Newton's first step (slope 0.6) goes to z = 3 + 1 / 0.6, where the distance
    // is sqrt(16 + 4.667^2) - 5 = 1.147: past 1 mm, so the place is bracketed and found at
    // sqrt(16 + z^2) = 6, z = sqrt(20).
    let ball = |q: Point3| {
        let r = q.to_vec();
        let n = r / r.length();
        ((n * 5.0).to_point(), n, r.length() - 5.0)
    };
    let landed = walk(p(0.0, 4.0, 3.0 + 1e-6), Aim::Line(Vec3::Z), 1.0, ball);
    assert!(lands(landed, p(0.0, 4.0, 20f64.sqrt())), "{landed:?}");
}

/// The steps of a line that grazes: one more in a row takes twice as many times what is missing,
/// but only towards a place a walk can come to. The farthest two points of the coordinate budget
/// are 2 * 1.75 * 100 000 = 350 000 mm apart. At a slope of 1e-6 a place 0.34 mm of distance
/// away lies 340 000 mm on (the third step in a row takes 4 * 0.34 mm), one 0.36 mm away 360 000
/// mm on: no place, so the step is the safe one and the row ends.
#[test]
fn a_grazing_step_grows_only_towards_a_place_within_the_budget() {
    let next = |grazed: u32, miss: f64, slope: f64| {
        let walk = Walk::March {
            origin: Point3::ORIGIN,
            direction: Vec3::X,
            t: 0.0,
            grazed,
        };
        match step(walk, miss, Vec3::new(slope, 0.0, 0.0)) {
            Walk::Bracket { hi, grazed, .. } => (hi, grazed),
            _ => panic!("a march's step is a bracket"),
        }
    };
    assert_eq!(next(2, 0.34, 1e-6), (1.36, 3));
    assert_eq!(next(2, 0.36, 1e-6), (0.36, 0));
    // Where the distance falls along the line the step goes back, and grows as well.
    assert_eq!(next(1, 0.25, -1e-3), (-0.5, 2));
    // A line along the target, whose slope is none: the safe step, whatever is missing.
    assert_eq!(next(5, 1e-3, 0.0), (1e-3, 0));
    // At 0.05 and steeper it is Newton's step: 0.5 mm missing at a slope of 0.25 is 2 mm on.
    assert_eq!(next(3, 0.5, 0.25), (2.0, 0));
}

/// The plane z = 0 along lines that rise 0.04 and 0.001 a millimetre (87.7 and 89.94 degrees to
/// its normal), from 1e-6 above it: 1 mm off the plane is (1 - 1e-6) / rise along the line, 25 mm
/// and 1000 mm. In steps of what is missing alone the first came 0.92 mm off after its 64
/// measurements and was reported as having no place at the offset.
#[test]
fn a_line_that_grazes_lands_far_along_it() {
    let plane = |q: Point3| (p(q.x, q.y, 0.0), Vec3::Z, q.z);
    for rise in [0.04_f64, 0.001] {
        let d = v((1.0 - rise * rise).sqrt(), 0.0, rise);
        let lift = Vec3::Z * 1e-6;
        let (start, at) = (
            lift.to_point(),
            (d * ((1.0 - 1e-6) / rise) + lift).to_point(),
        );
        let landed = walk(start, Aim::Line(d), 1.0, plane);
        // (within the landing's tolerance of the offset, so within that over the rise of the
        // place along the line)
        assert!(
            matches!(landed, Landing::At(point) if (point.z - 1.0).abs() <= ON && point.y == 0.0 && point.distance(at) <= 1.01 * ON / rise),
            "{rise}: {landed:?} {at:?}"
        );
    }
}

/// From z = 0.25 to z = 3 a point passes a wall at z = 1. A wall at either end, past the end or
/// none is not passed.
#[test]
fn a_way_crosses_what_lies_between_its_ends() {
    let (from, to) = (p(0.0, 0.0, 0.25), p(0.0, 0.0, 3.0));
    assert_eq!(way_between(from, to), Some(v(0.0, 0.0, 2.75)));
    assert_eq!(way_between(from, from), None);
    assert_eq!(way_between(from, p(f64::NAN, 0.0, 0.0)), None);
    let on = 1e-6;
    assert!(crosses_target(from, to, &[p(0.0, 0.0, 1.0)], on));
    assert!(crosses_target(
        from,
        to,
        &[p(0.0, 0.0, 5.0), p(0.0, 0.0, 2.9)],
        on
    ));
    assert!(!crosses_target(from, to, &[], on));
    assert!(!crosses_target(from, to, &[p(0.0, 0.0, 5.0)], on));
    assert!(!crosses_target(from, to, &[from], on));
    assert!(!crosses_target(from, to, &[to], on));
    assert!(!crosses_target(from, to, &[p(0.0, 0.0, 3.0 - 5e-7)], on));
    assert!(!crosses_target(from, to, &[p(0.0, 0.0, 0.25 + 5e-7)], on));
}

#[test]
fn behind_a_sheet_a_point_keeps_its_own_side() {
    // The open sheet z = 0, |x|, |y| <= 10, facing +Z. Off it is outside, either side.
    let sheet = |q: Point3| {
        let foot = p(q.x.clamp(-10.0, 10.0), q.y.clamp(-10.0, 10.0), 0.0);
        (foot, Vec3::Z, q.distance(foot))
    };
    // Below the sheet, 1 mm off it: stays below (as a solid's inside it would jump through).
    let (point, foot, at) = (p(1.0, 2.0, -3.0), p(1.0, 2.0, 0.0), p(1.0, 2.0, -1.0));
    let z = Some(Vec3::Z);
    let guess = first_guess(point, foot, Side::Outside, z, 1.0, ON).unwrap();
    assert!(lands(walk(guess, Aim::Nearest, 1.0, sheet), at));
    // Along a line from below: the walk starts on the point's side.
    let start = sheet_line_start(point, foot, Vec3::Z, z, ON).unwrap();
    assert!(start.z < 0.0);
    assert!(lands(walk(start, Aim::Line(Vec3::Z), 1.0, sheet), at));
    // A point on the sheet goes the way the sheet faces.
    let start = sheet_line_start(foot, foot, -Vec3::Z, z, ON).unwrap();
    assert!(start.z > 0.0);
    assert_eq!(sheet_line_start(foot, foot, Vec3::Z, None, ON), None);
}

#[test]
fn raises_move_along_the_gradient_or_the_line() {
    // A line at 60 degrees to the gradient moves 2 mm per mm of offset, with its sense towards
    // the gradient; a grazing one at most 1 / 0.05 = 20 mm per mm.
    let d = v(3f64.sqrt() / 2.0, 0.0, 0.5);
    for (aim, gradient, way) in [
        (Aim::Nearest, Vec3::Z * 3.0, Vec3::Z),
        (Aim::Line(d), Vec3::Z, d * 2.0),
        (Aim::Line(-d), Vec3::Z, d * 2.0),
        (Aim::Line(Vec3::X), Vec3::Z, Vec3::X * 20.0),
    ] {
        let found = raise_direction(aim, gradient).unwrap();
        assert!(close_v(found, way), "{aim:?}: {found:?}");
    }
    assert_eq!(raise_direction(Aim::Nearest, Vec3::ZERO), None);
}

#[test]
fn a_point_as_near_to_two_faces_goes_away_from_both() {
    // The faces x = 0 and z = 0, outside in front of them: an inner corner seen from outside, a
    // box's corner seen from inside. The way out is square to the edge, 1 mm of it along a
    // slanted line takes sqrt 2; deeper in is the other way. Off the middle one face counts.
    let half = 0.5f64.sqrt();
    let both = v(half, 0.0, half);
    for (point, aim, offset, way) in [
        (p(1.0, 5.0, 1.0), Aim::Nearest, 1.0, both),
        (p(-1.0, 5.0, -1.0), Aim::Nearest, -1.0, -both),
        (p(1.0, 5.0, 1.0), Aim::Line(Vec3::X), 1.0, Vec3::X / half),
        (p(1.0, 5.0, 3.0), Aim::Nearest, 1.0, Vec3::X),
    ] {
        let nearest = |q: &Point3| {
            let (foot, depth) = if q.x.abs() <= q.z.abs() {
                (p(0.0, q.y, q.z), q.x)
            } else {
                (p(q.x, q.y, 0.0), q.z)
            };
            let side = if depth < 0.0 {
                Side::Inside
            } else {
                Side::Outside
            };
            Some(Probe {
                foot,
                side,
                normal: None,
            })
        };
        let start = [Start { point, aim }];
        let measure = |points: &[Point3]| points.iter().map(nearest).collect();
        let ways = raise_ways(&start, offset, measure).unwrap();
        assert!(close_v(ways[0].unwrap(), way), "{start:?}: {ways:?}");
        let blind = raise_ways(&start, offset, |_| vec![None]).unwrap();
        assert_eq!(blind, [None]);
        assert!(raise_ways(&start, offset, |_| Vec::new()).is_err());
    }
}

#[test]
fn refuses_what_leaves_the_budget() {
    let guess = |point, foot, side, normal, offset, on| {
        first_guess(point, foot, side, Some(normal), offset, on).is_ok()
    };
    let up = p(0.0, 0.0, 1.0);
    let landed = |aim, offset, tolerance| {
        let measure = |points: &[Point3]| points.iter().map(|&q| Some(probe(l(q)))).collect();
        land(&[Start { point: up, aim }], offset, tolerance, measure).is_ok()
    };
    for offset in [f64::NAN, 1000.5, -1000.5] {
        assert!(!guess(
            up,
            Point3::ORIGIN,
            Side::Outside,
            Vec3::Z,
            offset,
            1e-6
        ));
        assert!(!landed(Aim::Nearest, offset, ON), "{offset}");
    }
    assert!(!guess(
        up,
        Point3::ORIGIN,
        Side::Outside,
        Vec3::Z,
        1.0,
        -1.0
    ));
    let far = p(1e6, 0.0, 0.0);
    assert!(!guess(
        far,
        Point3::ORIGIN,
        Side::Outside,
        Vec3::Z,
        1.0,
        1e-6
    ));
    let edge = p(99_999.5, 0.0, 0.0);
    assert!(!guess(edge, edge, Side::On, Vec3::X, 1.0, 1e-6));
    // The budget is per coordinate, as the cage's: (90000, 90000, 0) is inside it.
    let diagonal = p(90_000.0, 90_000.0, 0.0);
    assert!(guess(diagonal, diagonal, Side::On, Vec3::Z, 1.0, 1e-6));
    assert!(!landed(Aim::Nearest, 1.0, 0.0));
    assert!(!landed(Aim::Line(Vec3::ZERO), 1.0, ON));
    let aim = Aim::Nearest;
    assert!(land(&[Start { point: up, aim }], 1.0, ON, |_| Vec::new()).is_err());
}

#[test]
fn raised_points_go_along_their_ways_and_the_largest_move_is_told() {
    let landed = [p(1.0, 2.0, 3.0), p(0.0, 0.0, 0.0)];
    let ways = [v(0.0, 0.0, 1.0), v(3.0, 4.0, 0.0)];
    let higher = raised(&landed, &ways, &[0.5, 2.0]);
    assert_eq!(higher, vec![p(1.0, 2.0, 3.5), p(6.0, 8.0, 0.0)]);
    // 0.5 and a 6-8-10 triangle.
    assert_eq!(largest_move(&landed, &higher), 10.0);
    assert_eq!(largest_move(&landed, &landed), 0.0);
    assert_eq!(largest_move(&[], &[]), 0.0);
    // A raise without a way moves nothing.
    assert_eq!(raised(&landed, &ways[..1], &[1.0, 1.0]).len(), 1);
}

#[test]
fn a_lever_moves_controls_as_told_or_through_the_inverse() {
    // Control points: point 4 goes 1 up and its mirror partner 7 with it.
    let rest = [(4, p(1.0, 0.0, 0.0)), (7, p(-1.0, 0.0, 0.0))];
    let moved = [(4, p(1.0, 0.0, 1.0)), (7, p(-1.0, 0.0, 1.0))];
    assert_eq!(
        lever(&rest, &moved, None),
        vec![(4, v(0.0, 0.0, 1.0)), (7, v(0.0, 0.0, 1.0))]
    );
    // One that does not move, and one `rest` does not know, are left out.
    let still = [
        (4, p(1.0, 0.0, 1.0)),
        (7, p(-1.0, 0.0, 0.0)),
        (9, p(5.0, 5.0, 5.0)),
    ];
    assert_eq!(lever(&rest, &still, None), vec![(4, v(0.0, 0.0, 1.0))]);
    // Surface points 4 and 7 placed by one edit: control 4 takes 2 of point 4's move and -0.5 of
    // point 7's, control 7 takes 0.25 and 1.
    let points = [4, 7];
    let shares = [vec![2.0, -0.5], vec![0.25, 1.0]];
    let by = lever(&rest, &moved, Some((&points, &shares)));
    // 2 - 0.5 = 1.5 and 0.25 + 1 = 1.25, both up.
    assert_eq!(by, vec![(4, v(0.0, 0.0, 1.5)), (7, v(0.0, 0.0, 1.25))]);
    // A point the edit did not place moves no control.
    assert!(
        lever(
            &[(3, p(0.0, 0.0, 0.0))],
            &[(3, p(0.0, 0.0, 1.0))],
            Some((&points, &shares))
        )
        .is_empty()
    );
}

#[test]
fn point_normals_weigh_faces_by_area_and_follow_the_winding() {
    // Two quads folded along x = 0: a 2 x 1 face in the XY plane (normal +Z) and a 1 x 1 face
    // standing up in the YZ plane (normal +X), counter-clockwise seen from outside.
    let points = vec![
        p(-2.0, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(-2.0, 1.0, 0.0),
        p(0.0, 0.0, -1.0),
        p(0.0, 1.0, -1.0),
        p(9.0, 9.0, 9.0),
    ];
    let faces = vec![vec![0, 1, 2, 3], vec![1, 4, 5, 2]];
    let normals = point_normals(&points, &faces).unwrap();
    assert!(close_v(normals[0].unwrap(), Vec3::Z));
    assert!(close_v(normals[4].unwrap(), Vec3::X));
    // On the fold, area 2 against area 1: (1, 0, 2) / sqrt(5).
    let shared = v(1.0, 0.0, 2.0) / 5f64.sqrt();
    assert!(close_v(normals[1].unwrap(), shared), "{:?}", normals[1]);
    assert!(close_v(normals[2].unwrap(), shared));
    assert_eq!(normals[6], None);
    let reversed = vec![vec![3, 2, 1, 0]];
    assert!(close_v(
        point_normals(&points, &reversed).unwrap()[0].unwrap(),
        -Vec3::Z
    ));
    assert!(point_normals(&points, &[vec![0, 1]]).is_err());
    assert!(point_normals(&points, &[vec![0, 1, 99]]).is_err());
    let mut bad_points = points.clone();
    bad_points[0].x = f64::NAN;
    assert!(point_normals(&bad_points, &faces).is_err());
}
