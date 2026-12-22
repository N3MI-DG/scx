// Written for solidcorex. Apache-2.0.
//! Path segments made of sketch curves and read back (`PathSeg::of_sketch`, `SpaceBezier::flat`),
//! a path square to a direction, copies along a path by a straight line (`chord_copies`) and a
//! wall a cable leans on (`LeanWall`): the pin's unit tests of `cad_geom::{path, chord_step,
//! lean_geom}` on scx types.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]
// The closed forms the tests check against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_paths::{
    ChordRun, ChordStepError, LeanWall, PathSeg, SpaceBezier, chord_copies, next_station,
    runs_square_to, slid_off, turn_share,
};
use scx_profile::{Bezier, Seg2};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn near(v: Vec3, want: [f64; 3], tol: f64) -> bool {
    (v - Vec3::from_array(want)).length() < tol
}

/// A plane through (3, -4, 5) with no axis along the world's.
fn tilted() -> Frame {
    Frame::new(
        p(3.0, -4.0, 5.0),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(-2.0, 1.0, 0.0),
    )
    .unwrap()
}

/// An arc of negative angle runs the other way round its axis, and its tangents say so: a quarter
/// turn clockwise from (0, 3.5) about Z starts along +x and ends along -y, and backwards the other
/// way round.
#[test]
fn an_arc_of_negative_angle_has_its_tangents_the_way_it_runs() {
    let arc = PathSeg::Arc {
        a: p(0.0, 3.5, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::new(0.0, 0.0, 1.0),
        angle: -FRAC_PI_2,
    };
    let (t0, t1) = arc.tangents().unwrap();
    assert!(near(t0, [1.0, 0.0, 0.0], 1e-12) && near(t1, [0.0, -1.0, 0.0], 1e-12));
    let (r0, r1) = arc.reversed().tangents().unwrap();
    assert!(near(r0, [0.0, 1.0, 0.0], 1e-12) && near(r1, [-1.0, 0.0, 0.0], 1e-12));
    // the ends of `along` go the same way
    assert!(near(arc.along(0.0).unwrap().1, [1.0, 0.0, 0.0], 1e-12));
    assert!(near(arc.along(1.0).unwrap().1, [0.0, -1.0, 0.0], 1e-12));
}

/// A turn of 0, of either sign, runs neither way round, so it has no direction, and an arc of
/// sweep 0 is no path segment.
#[test]
fn a_turn_of_zero_has_no_direction() {
    for angle in [0.0, -0.0] {
        let (a, centre) = (p(2.0, 0.0, 0.0), Point3::ORIGIN);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let arc = PathSeg::Arc {
            a,
            centre,
            axis,
            angle,
        };
        let helix = PathSeg::Helix {
            a,
            centre,
            axis,
            angle,
            rise: 1.0,
        };
        for seg in [arc, helix] {
            assert_eq!(seg.tangents(), None);
            assert_eq!(seg.along(0.5), None);
        }
        let drawn = Seg2::Arc {
            centre: q(0.0, 0.0),
            radius: 2.0,
            start: 0.0,
            sweep: angle,
        };
        assert_eq!(PathSeg::of_sketch(&tilted(), &drawn), None);
    }
}

/// Every kind of loose sketch segment on a tilted plane is the path segment through the same
/// points: its ends, its length (a line's and an arc's in closed form) and a point inside.
#[test]
fn a_sketch_segment_is_its_path_segment_on_the_plane() {
    let f = tilted();
    let on = |c: Point2| f.to_world(p(c.x, c.y, 0.0));
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let quarter = 5.0 * FRAC_PI_2;
    for (seg, length, middle) in [
        (
            Seg2::Line {
                a: q(1.0, 1.0),
                b: q(-2.0, 5.0),
            },
            Some(5.0),
            q(-0.5, 3.0),
        ),
        (
            // clockwise
            Seg2::Arc {
                centre: q(1.0, 2.0),
                radius: 5.0,
                start: FRAC_PI_2,
                sweep: -FRAC_PI_2,
            },
            Some(quarter),
            q(1.0 + 5.0 * half, 2.0 + 5.0 * half),
        ),
        (
            // the same quarter circle as a conic of its weight
            Seg2::Conic {
                a: q(1.0, 7.0),
                apex: q(6.0, 7.0),
                b: q(6.0, 2.0),
                w: half,
            },
            Some(quarter),
            q(1.0 + 5.0 * half, 2.0 + 5.0 * half),
        ),
        (
            Seg2::Cubic {
                p0: q(0.0, 0.0),
                p1: q(1.0, 3.0),
                p2: q(4.0, 3.0),
                p3: q(5.0, 0.0),
            },
            None,
            q(2.5, 2.25),
        ),
        (
            Seg2::Bezier(Bezier::new(&[q(0.0, 0.0), q(2.0, 4.0), q(4.0, 0.0)]).unwrap()),
            None,
            q(2.0, 2.0),
        ),
    ] {
        let path = PathSeg::of_sketch(&f, &seg).unwrap();
        assert!(path.start().distance(on(seg.start().unwrap())) < 1e-12);
        assert!(path.end().distance(on(seg.end().unwrap())) < 1e-12);
        // every one here is the same either way round, so its middle is half way by length
        let (mid, _) = path.along(0.5).unwrap();
        assert!(mid.distance(on(middle)) < 1e-9, "{seg:?}: {mid:?}");
        if let Some(l) = length {
            assert!((path.length().unwrap() - l).abs() < 1e-9, "{seg:?}");
        }
    }
    let bad = Seg2::Conic {
        a: q(0.0, 0.0),
        apex: q(1.0, 1.0),
        b: q(2.0, 0.0),
        w: 0.0,
    };
    assert_eq!(PathSeg::of_sketch(&f, &bad), None);
}

/// A cubic, a conic (its weights scaled, which keeps the curve) and a quintic drawn on a tilted
/// plane and carried into space come back as a sketch curve that is the same curve there; a
/// cubic that leaves its plane by a thousandth and a straight one do not.
#[test]
fn a_span_in_one_plane_is_its_sketch_curve() {
    let cubic = Seg2::Cubic {
        p0: q(0.0, 0.0),
        p1: q(10.0, 10.0),
        p2: q(20.0, -10.0),
        p3: q(30.0, 0.0),
    };
    let conic = Seg2::Conic {
        a: q(50.0, 0.0),
        apex: q(50.0, 50.0),
        b: q(0.0, 50.0),
        w: 0.6,
    };
    let quintic = Seg2::Bezier(
        Bezier::new(&[
            q(0.0, 0.0),
            q(5.0, 9.0),
            q(14.0, -8.0),
            q(20.0, 3.0),
            q(33.0, 1.0),
            q(40.0, 12.0),
        ])
        .unwrap(),
    );
    for seg in [cubic, conic, quintic] {
        let Some(PathSeg::Bezier(span)) = PathSeg::of_sketch(&tilted(), &seg) else {
            panic!("{seg:?}");
        };
        let scaled: Vec<[f64; 4]> = span.ctrl().iter().map(|h| h.map(|x| x * 3.0)).collect();
        let span = SpaceBezier::new(&scaled).unwrap();
        let (plane, flat) = span.flat().unwrap();
        assert_eq!(
            core::mem::discriminant(&flat),
            core::mem::discriminant(&seg)
        );
        let back = PathSeg::of_sketch(&plane, &flat).unwrap();
        for f in [0.0, 0.2, 0.5, 0.9, 1.0] {
            let (a, b) = (span.along(f).unwrap().0, back.along(f).unwrap().0);
            assert!(a.distance(b) < 1e-9, "{f}: {a:?} {b:?}");
        }
    }
    let lifted = [
        p(0.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(20.0, -10.0, 1e-3),
        p(30.0, 0.0, 0.0),
    ];
    let straight = [0.0, 4.0, 7.0, 9.0].map(|s| p(s, 2.0 * s, -s));
    for ctrl in [lifted, straight] {
        assert_eq!(SpaceBezier::cubic(ctrl).unwrap().flat(), None);
    }
}

/// A circle and a line on XY run square to Z; a line that rises does not, and an empty path runs
/// nowhere.
#[test]
fn a_path_in_a_plane_runs_square_to_its_normal() {
    let circle = PathSeg::Arc {
        a: p(30.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::new(0.0, 0.0, 1.0),
        angle: TAU,
    };
    let to = |z: f64| PathSeg::Line {
        a: Point3::ORIGIN,
        b: p(10.0, 5.0, z),
    };
    let bow = |z: f64| {
        let ctrl = [
            p(0.0, 0.0, 0.0),
            p(1.0, 2.0, z),
            p(3.0, 2.0, z),
            p(4.0, 0.0, 0.0),
        ];
        PathSeg::Bezier(SpaceBezier::cubic(ctrl).unwrap())
    };
    let square = |path: &[PathSeg]| runs_square_to(path, UnitVec3::Z, 16, 1e-6);
    assert!(square(&[circle, to(0.0), bow(0.0)]));
    assert!(!square(&[circle, to(1.0)]));
    assert!(!square(&[bow(0.1)]));
    assert!(!runs_square_to(&[circle], UnitVec3::X, 16, 1e-6));
    assert!(!square(&[]));
}

fn line() -> impl Fn(f64) -> Option<Point3> {
    move |d: f64| Some(p(d, 0.0, 0.0))
}

/// A circle of radius `r` about the origin in the XY plane, from (r, 0, 0) anticlockwise.
fn circle(r: f64) -> impl Fn(f64) -> Option<Point3> {
    move |d: f64| Some(p(r * fmath::cos(d / r), r * fmath::sin(d / r), 0.0))
}

fn circle_tangent(r: f64) -> impl Fn(f64) -> Option<Vec3> {
    move |d: f64| Some(Vec3::new(-fmath::sin(d / r), fmath::cos(d / r), 0.0))
}

fn along_x() -> impl Fn(f64) -> Option<Vec3> {
    move |_| Some(Vec3::new(1.0, 0.0, 0.0))
}

/// `count` in all, `step` apart from the path's start, turning about Z.
fn run(step: f64, count: usize) -> ChordRun {
    ChordRun {
        from: 0.0,
        step,
        count,
        end: None,
        turned_about: Some(UnitVec3::Z),
    }
}

#[test]
fn a_straight_run_spaces_copies_by_the_step() {
    let from = ChordRun {
        from: 2.0,
        ..run(5.0, 4)
    };
    let copies = chord_copies(line(), along_x(), &from).unwrap();
    assert_eq!(copies.len(), 3);
    for (i, c) in copies.iter().enumerate() {
        let k = (i + 1) as f64;
        assert!((c.station - (2.0 + 5.0 * k)).abs() < 1e-9, "{c:?}");
        assert!(near(c.offset, [5.0 * k, 0.0, 0.0], 1e-9), "{c:?}");
        assert!(c.turn.abs() < 1e-9, "{c:?}");
    }
}

/// Each chord of 6 on a circle of radius 10 spans 2 asin(0.3) of turn, and each copy turns by one
/// chord's angle more than the one before; one that is only moved does not turn.
#[test]
fn a_bend_takes_twice_the_half_angle_arc_per_copy() {
    let (r, step) = (10.0_f64, 6.0_f64);
    let half = fmath::asin(step / (2.0 * r));
    let copies = chord_copies(circle(r), circle_tangent(r), &run(step, 4)).unwrap();
    assert_eq!(copies.len(), 3);
    for (i, c) in copies.iter().enumerate() {
        let k = (i + 1) as f64;
        assert!((c.station - 2.0 * r * half * k).abs() < 1e-9, "{c:?}");
        let before = circle(r)(2.0 * r * half * (k - 1.0)).unwrap();
        let at = p(r, 0.0, 0.0) + c.offset;
        assert!((at.distance(before) - step).abs() < 1e-9, "{c:?}");
        assert!((c.turn - 2.0 * half * k).abs() < 1e-9, "{c:?}");
    }
    let moved = ChordRun {
        turned_about: None,
        ..run(step, 4)
    };
    let moved = chord_copies(circle(r), circle_tangent(r), &moved).unwrap();
    for (a, b) in copies.iter().zip(&moved) {
        assert_eq!((a.station, a.offset, 0.0), (b.station, b.offset, b.turn));
    }
}

/// On a path 12 long three starts 5 apart fit (0, 5, 10) and a fourth does not; the last one has
/// no start after it, and turns with the path.
#[test]
fn an_open_path_refuses_copies_past_its_end() {
    let path = |d: f64| Some(p(d.min(12.0), 0.0, 0.0));
    let turned = |_: f64| Some(Vec3::new(0.0, 1.0, 0.0));
    let open = |count| ChordRun {
        end: Some(12.0),
        ..run(5.0, count)
    };
    assert_eq!(
        chord_copies(path, turned, &open(4)),
        Err(ChordStepError::PastEnd)
    );
    let copies = chord_copies(path, turned, &open(3)).unwrap();
    let turns: Vec<f64> = copies.iter().map(|c| c.turn).collect();
    assert_eq!(turns, [0.0, FRAC_PI_2]);
}

/// A path along X that has points only from 0 to `end`.
fn only_to(end: f64) -> impl Fn(f64) -> Option<Point3> {
    move |d: f64| (0.0..=end).contains(&d).then(|| p(d, 0.0, 0.0))
}

/// The path is never asked for a point past its end: not by the first probe, a whole step on, nor
/// for a start already past it.
#[test]
fn an_open_path_is_not_read_past_its_end() {
    let next = |s, step| next_station(&only_to(1.0), s, step, Some(1.0));
    assert_eq!(next(0.0, 2.0), Err(ChordStepError::PastEnd));
    assert_eq!(next(2.0, 0.5), Err(ChordStepError::PastEnd));
    assert_eq!(next(1.0, 0.5), Err(ChordStepError::PastEnd));
    assert_eq!(next(0.25, 0.75), Ok(1.0));
    let open = |from, count| ChordRun {
        from,
        end: Some(1.0),
        ..run(0.75, count)
    };
    let lay = |r: &ChordRun| chord_copies(only_to(1.0), along_x(), r);
    assert_eq!(lay(&open(0.0, 3)), Err(ChordStepError::PastEnd));
    assert_eq!(lay(&open(2.0, 1)), Err(ChordStepError::PastEnd));
    // past the end by a rounding is the end
    assert_eq!(lay(&open(1.0 + 1e-9, 1)), Ok(Vec::new()));
}

/// Three steps of 0.1 come to 0.30000000000000004, past an end at 0.3 by the rounding: the last
/// copy still fits, and starts at the end.
#[test]
fn a_copy_that_meets_the_end_but_for_rounding_starts_there() {
    let open = |count| ChordRun {
        end: Some(0.3),
        ..run(0.1, count)
    };
    let copies = chord_copies(only_to(0.3), along_x(), &open(4)).unwrap();
    assert_eq!(copies.len(), 3);
    assert_eq!(copies.last().map(|c| c.station), Some(0.3));
    assert_eq!(
        chord_copies(only_to(0.3), along_x(), &open(5)),
        Err(ChordStepError::PastEnd)
    );
}

/// Copies that fill a path as long as all their steps together fit it, however the rounding of
/// each station falls on the way, and one more does not.
#[test]
fn copies_that_fill_a_path_fit_it_over_many_steps() {
    for (step, steps) in [(0.1, 10), (0.1, 1000), (0.7, 300), (1.1, 777), (12.7, 400)] {
        let end = step * f64::from(steps);
        let open = |count| ChordRun {
            end: Some(end),
            turned_about: None,
            ..run(step, count)
        };
        let count = steps as usize + 1;
        let copies = chord_copies(only_to(end), along_x(), &open(count)).unwrap();
        let last = copies.last().unwrap().station;
        assert!((last - end).abs() < 1e-9, "{step} x {steps}: {last}");
        assert_eq!(
            chord_copies(only_to(end), along_x(), &open(count + 1)),
            Err(ChordStepError::PastEnd),
            "{step} x {steps}"
        );
    }
}

/// An arc of radius 100 and length 1 has ends 200 sin(0.005) = 0.99999583 apart: no two of its
/// points are 1 apart, by 4e-6, which is no rounding.
#[test]
fn a_bend_whose_ends_are_short_of_the_step_has_no_next_station() {
    assert_eq!(
        next_station(&circle(100.0), 0.0, 1.0, Some(1.0)),
        Err(ChordStepError::PastEnd)
    );
}

/// What is missing at the end is not weighed against the path's length: a quarter of a link left
/// on a path 100000 long is no link, nor is one short by a ten-millionth.
#[test]
fn a_long_paths_last_link_is_as_long_as_the_others() {
    let end = 100_000.0;
    for s in [99_999.75, 99_999.000_000_1] {
        assert_eq!(
            next_station(&only_to(end), s, 1.0, Some(end)),
            Err(ChordStepError::PastEnd),
            "{s}"
        );
    }
    assert_eq!(
        next_station(&only_to(end), 99_999.0, 1.0, Some(end)),
        Ok(end)
    );
}

/// The line `y` = const from `(0, y)` to `(end, y)`, by its length.
fn beside(y: f64, end: f64) -> impl Fn(f64) -> Option<Point3> {
    move |d: f64| (0.0..=end).contains(&d).then(|| p(d, y, 0.0))
}

/// 8192 links of 1/1024 are 8 long, every start exact. On a path of 8191.25/1024 the last has a
/// quarter of its length, and is refused however far to the side the path lies: a coordinate
/// square to the path does not shorten a link. On one of 8 all fit.
#[test]
fn a_path_far_to_the_side_gives_no_link_away() {
    let step = 1.0 / 1024.0;
    let up = |_: f64| Some(Vec3::new(0.0, 1.0, 0.0));
    for y in [0.0, 5.0e8] {
        let open = |end, count, turned_about| ChordRun {
            end: Some(end),
            turned_about,
            ..run(step, count)
        };
        let short = 8191.25 / 1024.0;
        assert_eq!(
            chord_copies(beside(y, short), along_x(), &open(short, 8193, None)),
            Err(ChordStepError::PastEnd),
            "{y}"
        );
        let copies = chord_copies(beside(y, 8.0), along_x(), &open(8.0, 8193, None)).unwrap();
        for (i, c) in copies.iter().enumerate() {
            assert_eq!(c.station, step * (i + 1) as f64, "{y}");
        }
        // The last copy looks ahead to a whole link and to nothing shorter: past it the path's
        // own direction is up, a quarter turn from the first link.
        for (end, turn) in [(short, FRAC_PI_2), (8.0, 0.0)] {
            let run = open(end, 8192, Some(UnitVec3::Z));
            let copies = chord_copies(beside(y, end), up, &run).unwrap();
            assert_eq!(copies.last().map(|c| c.turn), Some(turn), "{y} {end}");
        }
    }
}

/// Turned and moved paths filled by their links to the last bits, and the same paths short by a
/// hundred-thousandth of a link: the first fit, the others do not, wherever the path lies.
#[test]
fn a_turned_path_far_off_is_filled_by_whole_links_alone() {
    let (step, links) = (0.7_f64, 200_usize);
    let end = step * links as f64;
    for off in [0.0, 1.0e4, 1.0e6] {
        // (2, 3, 6) / 7 is a unit vector
        let path = |d: f64| {
            let at = |o: f64, t: f64| o + d * t / 7.0;
            Some(p(at(off, 2.0), at(-off, 3.0), at(off, 6.0)))
        };
        let lay = |end: f64| {
            let open = ChordRun {
                end: Some(end),
                turned_about: None,
                ..run(step, links + 1)
            };
            chord_copies(path, along_x(), &open)
        };
        let copies = lay(end).unwrap();
        let last = |i: usize| path(copies[i].station).unwrap();
        let link = last(links - 1).distance(last(links - 2));
        assert!((link - step).abs() <= 1e-6 * step, "{off}: {link}");
        assert_eq!(
            lay(end - 1e-5 * step),
            Err(ChordStepError::PastEnd),
            "{off}"
        );
    }
}

/// At 1e9 along X the doubles are 2^-23 apart, so a link of 0.001 comes out up to 1.2e-7 too long
/// and 8000 of them use up a third of a link. The last is not made to pay for that.
#[test]
fn links_too_fine_for_their_place_are_refused_not_shortened() {
    let end = 8.0;
    let path = |d: f64| Some(p(1.0e9 + d, 0.0, 0.0));
    let open = ChordRun {
        end: Some(end),
        turned_about: None,
        ..run(0.001, 8001)
    };
    assert_eq!(
        chord_copies(path, along_x(), &open),
        Err(ChordStepError::PastEnd)
    );
}

/// A path that jumps on by a ten-millionth of a link at its second start has not drifted: nothing
/// of the jump is taken off the last link, which that much is missing from.
#[test]
fn a_jump_in_the_path_is_not_spent_on_the_last_link() {
    let jump = 1e-7;
    let path = |d: f64| Some(p(if d < 1.0 { d } else { d + jump }, 0.0, 0.0));
    let end = 3.0 - jump;
    let open = ChordRun {
        end: Some(end),
        turned_about: None,
        ..run(1.0, 4)
    };
    let short = |d: f64| path(d).filter(|_| d <= end);
    // stations 0, 1 and 2, and 1 - 1e-7 left
    assert_eq!(
        chord_copies(short, along_x(), &open),
        Err(ChordStepError::PastEnd)
    );
}

/// `next_station` moves no start: one past the end by the last bit is refused, where
/// `chord_copies` starts its original at the end.
#[test]
fn a_start_just_past_the_end_is_refused_by_next_station_alone() {
    let late = 1.0 + f64::EPSILON;
    assert_eq!(
        next_station(&only_to(1.0), late, 0.5, Some(1.0)),
        Err(ChordStepError::PastEnd)
    );
    let open = ChordRun {
        from: late,
        end: Some(1.0),
        ..run(0.5, 1)
    };
    assert_eq!(chord_copies(only_to(1.0), along_x(), &open), Ok(Vec::new()));
}

/// The last copy lies toward the start after it only where the path has one. Here the path runs
/// along X and its last quarter turns up along Y, too short for a link: the last copy, at the
/// corner, keeps the path's own direction there. Where the end is a link away but for rounding
/// the last copy lies toward it, whatever the path's direction.
#[test]
fn the_last_copy_looks_ahead_only_to_a_whole_link() {
    let (corner, end) = (99_999.75, 100_000.0);
    let path = |d: f64| {
        (0.0..=end)
            .contains(&d)
            .then(|| p(d.min(corner), (d - corner).max(0.0), 0.0))
    };
    let short = ChordRun {
        from: corner - 1.0,
        end: Some(end),
        ..run(1.0, 2)
    };
    let copies = chord_copies(path, along_x(), &short).unwrap();
    assert_eq!(copies.len(), 1);
    assert!((copies[0].station - corner).abs() < 1e-9, "{copies:?}");
    assert!(copies[0].turn.abs() < 1e-9, "{copies:?}");

    let whole = ChordRun {
        end: Some(0.3),
        ..run(0.1, 3)
    };
    let up = |_: f64| Some(Vec3::new(0.0, 1.0, 0.0));
    let copies = chord_copies(only_to(0.3), up, &whole).unwrap();
    let turns: Vec<f64> = copies.iter().map(|c| c.turn).collect();
    assert_eq!(turns, [0.0, 0.0]);
}

/// Two stations whose sum is past the largest double are halved between them, not past the end.
/// The path stays at one point up to 1.5e308 and is a step away from there on.
#[test]
fn stations_too_large_to_add_are_still_halved_between() {
    let (s, step, end) = (1.0e308, 0.6e308, 1.7e308);
    let path = |d: f64| {
        let x = if d < 1.5e308 { 0.0 } else { step };
        (s..=end).contains(&d).then(|| p(x, 0.0, 0.0))
    };
    assert_eq!(next_station(&path, s, step, Some(end)), Ok(1.5e308));
}

/// (0,0) to (8,0) to (8,8) to (4,8), 20 long: the point 14 along, (8,6), is 10 from the start,
/// though the points 10 and 20 along are both nearer than 10.
#[test]
fn a_point_within_reach_between_two_whole_steps_is_found() {
    let path = |d: f64| {
        Some(if d <= 8.0 {
            p(d, 0.0, 0.0)
        } else if d <= 16.0 {
            p(8.0, d - 8.0, 0.0)
        } else {
            p(8.0 - (d.min(20.0) - 16.0), 8.0, 0.0)
        })
    };
    let s = next_station(&path, 0.0, 10.0, Some(20.0)).unwrap();
    assert!((s - 14.0).abs() < 1e-9, "{s}");
}

#[test]
fn copies_that_cannot_be_laid_are_refused() {
    // no two points of a circle of radius 2 are 5 apart
    assert_eq!(
        chord_copies(circle(2.0), circle_tangent(2.0), &run(5.0, 2)),
        Err(ChordStepError::TooTight)
    );
    for step in [f64::NAN, -1.0, 0.0] {
        assert_eq!(
            chord_copies(line(), along_x(), &run(step, 3)),
            Err(ChordStepError::Spacing)
        );
    }
    let nowhere = |_: f64| Some(p(f64::NAN, 0.0, 0.0));
    assert_eq!(
        chord_copies(nowhere, along_x(), &run(5.0, 3)),
        Err(ChordStepError::Path)
    );
    assert_eq!(
        chord_copies(|_| None, along_x(), &run(5.0, 3)),
        Err(ChordStepError::Path)
    );
    assert_eq!(
        chord_copies(line(), along_x(), &run(5.0, 0)),
        Ok(Vec::new())
    );
}

#[test]
fn a_walls_clearance_and_normal_name_the_cables_side() {
    let y = UnitVec3::Y;
    let plane = LeanWall::Plane {
        point: Point3::ORIGIN,
        normal: y,
    };
    assert_eq!(plane.clearance(p(0.0, 2.0, 0.0)), 2.0);
    assert_eq!(plane.clearance(p(0.0, -1.0, 5.0)), -1.0);
    assert_eq!(plane.clearance(p(7.0, 0.0, 0.0)), 0.0);
    assert_eq!(plane.outward(p(0.0, -9.0, 0.0)), Some(y));
    // radius 3 about the z axis: the height along the axis does not count
    let round = LeanWall::Cylinder {
        origin: Point3::ORIGIN,
        axis: UnitVec3::Z,
        radius: 3.0,
    };
    assert_eq!(round.clearance(p(5.0, 0.0, 100.0)), 2.0);
    assert_eq!(round.clearance(p(0.0, -3.0, -7.0)), 0.0);
    assert_eq!(round.clearance(p(2.0, 0.0, 0.0)), -1.0);
    assert_eq!(round.outward(p(5.0, 0.0, 4.0)), Some(UnitVec3::X));
    assert_eq!(round.outward(p(0.0, -2.0, 9.0)), Some(-y));
    assert_eq!(round.outward(p(0.0, 0.0, 5.0)), None);
}

/// A direction square to the normal slides off it by the amount's sign and stays unit; one along
/// the normal cannot turn at all.
#[test]
fn a_direction_slides_off_the_normal_and_stays_unit() {
    let (t, normal) = (UnitVec3::X, UnitVec3::Y);
    let k = 1.25_f64.sqrt();
    for amount in [0.5, -0.5] {
        let slid = slid_off(t, normal, amount).unwrap();
        assert!(near(*slid, [1.0 / k, -amount / k, 0.0], 1e-12), "{slid:?}");
    }
    assert_eq!(slid_off(t, t, 0.5), Some(t));
    assert_eq!(turn_share(t, t), 0.0);
    assert_eq!(turn_share(t, normal), 1.0);
}
