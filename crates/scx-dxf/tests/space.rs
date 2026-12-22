// Written for solidcorex. Apache-2.0.
//! PF5077: a DXF's points in space, against closed forms: the reference's arbitrary axis
//! algorithm, circles read as three-point arcs, a bulge's sagitta (`bulge` half chords), and a
//! drawing turned, scaled and moved. The tests of SolidCraft's `cad_geom::placement3`, and the
//! inputs it gets wrong (docs/12 `dxf-arc-angles-not-modulo-a-turn`, `dxf-short-extrusion-ignored`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use scx_dxf::{NoArc, WirePlacement, arc_pieces, bulge_middle, circle_pieces, object_frame};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::{MEET, arc_from_3_points};

const UP: Frame = Frame::WORLD;
/// `f64::MAX` modulo 360.
const MAX_PAST_TURNS: f64 = 128.0;

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn near3(a: Point3, b: Point3, tol: f64) {
    assert!(a.distance(b) <= tol, "{a:?} against {b:?}");
}

fn is_arc([a, m, b]: [Point3; 3]) -> bool {
    arc_from_3_points(a, m, b).is_some()
}

#[test]
fn the_default_extrusion_leaves_a_point_and_a_flipped_one_mirrors_it() {
    let p = p3(1.0, 2.0, 5.0);
    for up in [Vec3::Z, Vec3::Z * 7.0, Vec3::Z * 1e-300, Vec3::Z * 1e300] {
        assert_eq!(object_frame(up), Some(Frame::WORLD), "{up:?}");
    }
    assert_eq!(Frame::WORLD.to_world(p), p);
    let down = object_frame(-Vec3::Z).unwrap();
    assert_eq!(down.to_world(p), p3(-1.0, 2.0, -5.0));
    for none in [
        Vec3::ZERO,
        Vec3::new(f64::NAN, 0.0, 1.0),
        Vec3::new(0.0, f64::INFINITY, 1.0),
    ] {
        assert_eq!(object_frame(none), None, "{none:?}");
    }
}

#[test]
fn a_sideways_extrusion_uses_world_z_for_the_x_axis() {
    // Normal along +X: Ax = Z x N = (0, 1, 0), Ay = N x Ax = (0, 0, 1), whatever its length.
    for length in [1.0, 1e-13, 1e-200, 1e200] {
        let f = object_frame(Vec3::X * length).unwrap();
        near3(f.to_world(p3(1.0, 2.0, 3.0)), p3(3.0, 1.0, 2.0), 1e-15);
    }
}

#[test]
fn the_x_axis_changes_its_reference_at_a_64th() {
    // Just inside 1/64 x is along Y x N, close to world X. Past it, x is along Z x N, level.
    let lean = |s: f64| object_frame(Vec3::new(s, 0.0, (1.0 - s * s).sqrt())).unwrap();
    let inside = lean(1.0 / 64.0 - 1e-9);
    assert!(inside.x().x > 0.999 && inside.x().y == 0.0, "{inside:?}");
    let past = lean(1.0 / 64.0 + 1e-9);
    near3(past.x().to_point(), p3(0.0, 1.0, 0.0), 1e-15);
}

#[test]
fn an_arc_is_bounded_by_its_extent_not_by_its_three_points() {
    let centre = p3(0.0, 0.0, 5.0);
    let pieces = arc_pieces(centre, 10.0, [0.0, 270.0], &UP).unwrap();
    let [[a, m, b]] = pieces[..] else {
        panic!("{pieces:?}")
    };
    let e = arc_from_3_points(a, m, b).unwrap().extent().unwrap();
    near3(e.min(), p3(-10.0, -10.0, 5.0), 1e-9);
    near3(e.max(), p3(10.0, 10.0, 5.0), 1e-9);
    // The three points alone give a narrower box.
    let points = Extent3d::hull([a, m, b]).unwrap();
    assert!(points.size().x < 19.0);
}

#[test]
fn an_arc_and_a_bulge_give_their_middle_points() {
    // Quarter circle of radius 2 about (1, 1, 5), from 0 to 90 degrees: its ends are exact.
    let quarter = arc_pieces(p3(1.0, 1.0, 5.0), 2.0, [0.0, 90.0], &UP).unwrap();
    let r2 = 2.0_f64.sqrt();
    assert_eq!(quarter.len(), 1);
    assert_eq!(quarter[0][0], p3(3.0, 1.0, 5.0));
    near3(quarter[0][1], p3(1.0 + r2, 1.0 + r2, 5.0), 1e-15);
    assert_eq!(quarter[0][2], p3(1.0, 3.0, 5.0));
    // An end angle below the start runs through 0.
    let through_0 = arc_pieces(Point3::ORIGIN, 1.0, [270.0, 90.0], &UP).unwrap();
    assert_eq!(
        through_0,
        [[p3(0.0, -1.0, 0.0), p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)]]
    );

    // A half circle (bulge 1) counter-clockwise from (0, 0) to (2, 0) passes below the chord;
    // clockwise (bulge -1), above it.
    let (a, b) = (Point3::ORIGIN, p3(2.0, 0.0, 0.0));
    assert_eq!(bulge_middle(a, b, 1.0, &UP), Some(p3(1.0, -1.0, 0.0)));
    assert_eq!(bulge_middle(a, b, -1.0, &UP), Some(p3(1.0, 1.0, 0.0)));
    // A bulge of tan(sweep / 4): the middle lies on the circle, at any length of chord.
    for length in [1e-200, 1e-13, 3.0, 1e8] {
        let (a, b) = (p3(0.0, 0.0, 4.0), p3(0.0, length, 4.0));
        let m = bulge_middle(a, b, 0.5, &UP).unwrap();
        assert_eq!(m, p3(length * 0.25, length * 0.5, 4.0), "{length}");
    }
    // Seen from below: x mirrored, the height reversed.
    let down = object_frame(-Vec3::Z).unwrap();
    let (a, b) = (p3(0.0, 0.0, 4.0), p3(2.0, 0.0, 4.0));
    assert_eq!(bulge_middle(a, b, 1.0, &down), Some(p3(-1.0, -1.0, -4.0)));
}

#[test]
fn a_segment_of_no_length_or_a_bad_number_has_no_middle() {
    let (a, b) = (p3(1.0, 1.0, 0.0), p3(2.0, 1.0, 0.0));
    assert_eq!(bulge_middle(a, a, 1.0, &UP), None);
    // One point of the plane, whatever the heights say.
    assert_eq!(bulge_middle(a, p3(1.0, 1.0, 9.0), 1.0, &UP), None);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(bulge_middle(a, b, bad, &UP), None);
        for axis in 0..3 {
            let mut at = b.to_array();
            at[axis] = bad;
            assert_eq!(bulge_middle(a, Point3::from_array(at), 1.0, &UP), None);
            assert_eq!(bulge_middle(Point3::from_array(at), b, 1.0, &UP), None);
        }
    }
    assert_eq!(
        bulge_middle(a, b, f64::MAX, &UP).map(|p| p.is_finite()),
        Some(true)
    );
    assert_eq!(bulge_middle(a, p3(9.0, 1.0, 0.0), f64::MAX, &UP), None);
}

#[test]
fn a_nearly_straight_run_is_not_an_arc_and_a_full_turn_is_two_halves() {
    // 100 mm with a bulge of 1e-8: a radius of about 2.5e9, outside what a sketch holds.
    let (a, b) = (Point3::ORIGIN, p3(100.0, 0.0, 0.0));
    let of = |bulge| [a, bulge_middle(a, b, bulge, &UP).unwrap(), b];
    assert!(!is_arc(of(1e-8)));
    assert!(is_arc(of(0.5)));
    // 0 to 360 is a full turn, however it is written; 0 to 359 is one arc.
    let c = p3(1.0, 2.0, 3.0);
    for turn in [
        [0.0, 360.0],
        [30.0, 390.0],
        [-90.0, 270.0],
        [0.1, 0.1 - 1e-12],
        // 360 rounded, up and down.
        [0.0, 360.000_000_000_000_06],
        [0.0, 359.999_999_999_999_94],
        [360.0, 0.0],
        [0.0, 720.0],
    ] {
        let halves = arc_pieces(c, 5.0, turn, &UP).unwrap();
        assert_eq!(halves.len(), 2, "{turn:?}");
        assert!(halves.iter().all(|h| is_arc(*h)), "{turn:?}");
        // They close exactly, and between them fill the circle's box.
        assert_eq!((halves[0][2], halves[1][2]), (halves[1][0], halves[0][0]));
        let boxes = [0, 1].map(|i| {
            let [a, m, b] = halves[i];
            arc_from_3_points(a, m, b).unwrap().extent().unwrap()
        });
        let whole = boxes[0].union(boxes[1]);
        near3(whole.min(), p3(-4.0, -3.0, 3.0), 1e-12);
        near3(whole.max(), p3(6.0, 7.0, 3.0), 1e-12);
    }
    assert_eq!(arc_pieces(c, 5.0, [0.0, 359.0], &UP).unwrap().len(), 1);
}

/// A `CIRCLE` says it is one: it asks nothing of angles.
#[test]
fn a_circle_is_two_halves_that_close() {
    let c = p3(1.0, 2.0, 3.0);
    let halves = circle_pieces(c, 5.0, &UP).unwrap();
    assert_eq!(
        halves,
        [
            [p3(6.0, 2.0, 3.0), p3(1.0, 7.0, 3.0), p3(-4.0, 2.0, 3.0)],
            [p3(-4.0, 2.0, 3.0), p3(1.0, -3.0, 3.0), p3(6.0, 2.0, 3.0)],
        ]
    );
    assert_eq!(arc_pieces(c, 5.0, [0.0, 360.0], &UP).unwrap(), halves);
    for (centre, radius) in [
        (p3(f64::NAN, 2.0, 3.0), 5.0),
        (c, f64::NAN),
        (c, f64::INFINITY),
        (c, 0.0),
        (c, -5.0),
        (p3(f64::MAX, 0.0, 0.0), f64::MAX),
    ] {
        assert_eq!(
            circle_pieces(centre, radius, &UP),
            None,
            "{centre:?} {radius}"
        );
    }
}

/// Equal angles say nothing of a turn: a writer may have dropped one, or a trim have left no arc.
/// Nothing is drawn, and the caller can name the entity.
#[test]
fn an_arc_of_equal_angles_has_no_length() {
    let c = p3(1.0, 2.0, 3.0);
    for angle in [0.0, 30.0, -90.0, 360.0, 390.0, f64::MAX] {
        let got = arc_pieces(c, 5.0, [angle, angle], &UP);
        assert_eq!(got, Err(NoArc::Degenerate), "{angle}");
    }
    assert_eq!(arc_pieces(c, 5.0, [0.0, -0.0], &UP), Err(NoArc::Degenerate));
}

/// Angles 1e-11 degrees apart are an arc that short, not the turn that 0 to 360 rounded up is,
/// though both end in one direction to a ten-billionth.
#[test]
fn a_tiny_arc_is_not_a_whole_turn() {
    for (from, to) in [(0.0, 1e-11), (-5e-12, 5e-12), (0.0, 3.5e-11)] {
        let pieces = arc_pieces(Point3::ORIGIN, 5.0, [from, to], &UP).unwrap();
        let [[a, m, b]] = pieces[..] else {
            panic!("{from} to {to}: {pieces:?}")
        };
        let length = 5.0 * f64::to_radians(to - from);
        assert!((a.distance(b) - length).abs() < 1e-15, "{from} to {to}");
        assert!(
            (a.distance(m) - length * 0.5).abs() < 1e-15,
            "{from} to {to}"
        );
    }
    // Too short for its place: 1.7e-13 of arc where an f64 steps by 1.2e-7.
    let far = p3(1e9, 1e9, 0.0);
    let got = arc_pieces(far, 1.0, [30.0, 30.000_000_000_01], &UP);
    assert_eq!(got, Err(NoArc::Degenerate));
}

/// An arc short of a whole turn by 1e-8 degrees on a radius of 1: its ends are 1.7e-10 apart, one
/// point to a sketch. SolidCraft's gives one arc that no sketch takes, and the circle is lost.
#[test]
fn ends_a_sketch_takes_as_one_point_are_a_whole_turn() {
    let nearly = [0.0, 360.0 - 1e-8];
    let halves = arc_pieces(Point3::ORIGIN, 1.0, nearly, &UP).unwrap();
    assert_eq!(halves.len(), 2);
    assert!(halves.iter().all(|h| is_arc(*h)));
    assert_eq!(halves[1][2], halves[0][0]);
    // On a radius of 100 they are 1.7e-8 apart, two points: the arc stays open.
    let open = arc_pieces(Point3::ORIGIN, 100.0, nearly, &UP).unwrap();
    let gap = open[1][2].distance(open[0][0]);
    assert!((gap - 1e-6_f64.to_radians()).abs() < 1e-13, "{gap}");
    // Ends as near each other on a short arc are a short arc.
    let short = arc_pieces(Point3::ORIGIN, 1.0, [0.0, 1e-8], &UP).unwrap();
    assert_eq!(short.len(), 1);
    let across_0 = [359.999_999_999_9, 0.000_000_000_1];
    let short = arc_pieces(Point3::ORIGIN, 1e6, across_0, &UP).unwrap();
    assert_eq!(short.len(), 1);
}

/// Every arc comes back on its own centre and radius, however near its ends are, far from the
/// origin and on a tilted plane. As one triple of points the last two sweeps miss by up to 0.03.
#[test]
fn a_nearly_whole_arc_keeps_its_centre() {
    let tilted = object_frame(Vec3::new(0.3, 0.4, 0.8)).unwrap();
    let c = p3(987.3, 912.7, 951.1);
    for frame in [UP, tilted] {
        let centre = frame.to_world(c);
        for radius in [1.0, 5.0, 100.0] {
            // The last leaves the ends 2e-9 apart.
            let least = (2e-9_f64 / radius).to_degrees();
            for (left_out, count) in [(90.0, 1), (0.1001, 1), (0.0999, 2), (1e-3, 2), (least, 2)] {
                for from in [0.0, 17.3, 201.9] {
                    let turn = [from, from + 360.0 - left_out];
                    let pieces = arc_pieces(c, radius, turn, &frame).unwrap();
                    let at = format!("r {radius}, {turn:?}");
                    assert_eq!(pieces.len(), count, "{at}");
                    for &[a, m, b] in &pieces {
                        let arc = arc_from_3_points(a, m, b).unwrap();
                        assert!(arc.centre.distance(centre) < MEET, "{at}: {arc:?}");
                        assert!((arc.radius - radius).abs() < MEET, "{at}: {arc:?}");
                    }
                    assert!(pieces.windows(2).all(|p| p[0][2] == p[1][0]), "{at}");
                    let ends = [pieces[0][0], pieces[count - 1][2]];
                    let chord = 2.0 * radius * (left_out.to_radians() * 0.5).sin();
                    let gap = ends[0].distance(ends[1]);
                    assert!((gap - chord).abs() < 1e-11, "{at}: {gap} for {chord}");
                }
            }
        }
    }
}

/// Angles are directions: any whole number of turns more or less is the same arc. SolidCraft's
/// turns 0 to 810 into a circle, and runs 0 to -450 the short way round, clockwise.
#[test]
fn an_arc_s_angles_are_read_modulo_a_turn() {
    let c = p3(1.0, 2.0, 3.0);
    for (turns, want) in [([0.0, 810.0], [0.0, 90.0]), ([0.0, -450.0], [0.0, 270.0])] {
        let got = arc_pieces(c, 5.0, turns, &UP).unwrap();
        assert_eq!(got, arc_pieces(c, 5.0, want, &UP).unwrap(), "{turns:?}");
    }
    let got = arc_pieces(c, 5.0, [-270.0, 540.0], &UP).unwrap();
    assert_eq!(got.len(), 1);
    near3(got[0][0], p3(1.0, 7.0, 3.0), 0.0);
    near3(got[0][2], p3(-4.0, 2.0, 3.0), 0.0);
}

/// However many turns the angles hold, each is a direction by itself: 360000000000030 is 30
/// exactly. The largest f64 is 128 past a whole number of turns.
#[test]
fn an_arc_s_far_angles_keep_their_ends_and_sweep() {
    let (c, radius, max) = (p3(1.0, 2.0, 3.0), 5.0, f64::MAX);
    assert_eq!(max % 360.0, MAX_PAST_TURNS);
    for (turns, start, sweep) in [
        ([0.0, 360_000_000_000_030.0], 0.0, 30.0),
        ([360_000_000_000_030.0, 0.0], 30.0, 330.0),
        ([0.0, 360_000_000_000.015_625], 0.0, 0.015_625),
        ([360_000_000_000.015_625, 0.0], 0.015_625, 359.984_375),
        ([-max, max], -MAX_PAST_TURNS, 2.0 * MAX_PAST_TURNS),
        ([max, -max], MAX_PAST_TURNS, 360.0 - 2.0 * MAX_PAST_TURNS),
        ([0.0, max], 0.0, MAX_PAST_TURNS),
    ] {
        let at = |deg: f64| {
            let (sin, cos) = deg.to_radians().sin_cos();
            p3(c.x + radius * cos, c.y + radius * sin, c.z)
        };
        let pieces = arc_pieces(c, radius, turns, &UP).unwrap();
        let (first, last) = (pieces[0], pieces[pieces.len() - 1]);
        near3(first[0], at(start), 1e-13);
        near3(last[2], at(start + sweep), 1e-13);
        // The middle tells the arc from the rest of its circle.
        let middle = if pieces.len() == 1 {
            first[1]
        } else {
            first[2]
        };
        near3(middle, at(start + sweep * 0.5), 1e-13);
        assert_eq!(pieces.len(), if sweep > 359.9 { 2 } else { 1 }, "{turns:?}");
    }
    // A turn and a writer's rounding, after any number of turns, is still a whole turn.
    for turns in [
        [0.0, 360_000_000_000_000.0],
        [30.0, 750.0],
        [200.0, 560.000_000_000_000_1],
    ] {
        let pieces = arc_pieces(c, radius, turns, &UP).unwrap();
        assert_eq!(pieces[1][2], pieces[0][0], "{turns:?}");
    }
}

#[test]
fn an_arc_of_a_bad_number_is_refused() {
    let bad_value = Err(NoArc::BadValue);
    let c = p3(1.0, 2.0, 3.0);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(arc_pieces(c, bad, [0.0, 90.0], &UP), bad_value);
        assert_eq!(arc_pieces(c, 1.0, [bad, 90.0], &UP), bad_value);
        assert_eq!(arc_pieces(c, 1.0, [0.0, bad], &UP), bad_value);
        assert_eq!(
            arc_pieces(p3(1.0, 2.0, bad), 1.0, [0.0, 90.0], &UP),
            bad_value
        );
    }
    for radius in [0.0, -0.0, -1.0] {
        assert_eq!(arc_pieces(c, radius, [0.0, 90.0], &UP), bad_value);
    }
    // A point past an f64: the start, or a point only the middle of the arc reaches.
    let far = p3(f64::MAX, 0.0, 0.0);
    assert_eq!(arc_pieces(far, f64::MAX, [0.0, 90.0], &UP), bad_value);
    assert_eq!(arc_pieces(far, f64::MAX, [270.0, 90.0], &UP), bad_value);
}

#[test]
fn three_collinear_or_equal_points_are_not_an_arc() {
    let (a, b) = (Point3::ORIGIN, p3(2.0, 0.0, 0.0));
    assert!(!is_arc([a, p3(1.0, 0.0, 0.0), b]));
    assert!(!is_arc([a, a, b]));
    assert!(is_arc([a, p3(1.0, 1.0, 0.0), b]));
}

#[test]
fn points_are_scaled_and_placed_about_a_pivot() {
    let points = [p3(100.0, 0.0, 1.0), p3(110.0, 4.0, 3.0)];
    let place = |pivot, degrees, scale, shift| WirePlacement::new(pivot, degrees, scale, shift);
    let centred = place(Point2::new(105.0, 2.0), 0.0, 2.0, Vec2::ZERO).unwrap();
    assert_eq!(
        points.map(|p| centred.point(p)),
        [p3(-10.0, -4.0, 2.0), p3(10.0, 4.0, 6.0)]
    );
    // A quarter turn is exact, a survey's distance from its origin and all.
    let far = Point2::new(4.0e8, -7.0e8);
    let turned = place(far, 90.0, 0.5, Vec2::new(1.0, 2.0)).unwrap();
    let corner = p3(far.x + 8.25, far.y + 3.0, 6.0);
    assert_eq!(turned.point(corner), p3(-0.5, 6.125, 3.0));
    assert_eq!(turned.point(p3(far.x, far.y, 0.0)), p3(1.0, 2.0, 0.0));
}

#[test]
fn a_placement_of_a_bad_number_is_none() {
    let (o, s) = (Point2::new(0.0, 0.0), Vec2::ZERO);
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(WirePlacement::new(Point2::new(0.0, bad), 0.0, 1.0, s), None);
        assert_eq!(WirePlacement::new(o, bad, 1.0, s), None);
        assert_eq!(WirePlacement::new(o, 0.0, bad, s), None);
        assert_eq!(WirePlacement::new(o, 0.0, 1.0, Vec2::new(bad, 0.0)), None);
    }
    for flat in [0.0, -2.0] {
        assert_eq!(WirePlacement::new(o, 0.0, flat, s), None);
    }
}
