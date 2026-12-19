// Written for solidcorex. Apache-2.0.
//! The helix maker's tests: the pin's `solidcore_ops::curve` helix tests and its
//! `a_helix_of_many_turns_narrows_to_the_model_tolerance` (#33821), and the kernel half of
//! its `sketch_helix_tests` (the placement and the curve each command makes), each against
//! the exact helix.

use core::f64::consts::TAU;

use scx_algo::geom::datum::Tolerances;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{Length, Resolution};

use super::place::{HelixAsk, HelixEnd, HelixInput, HelixRefusal, RoundSurface, place_helix};
use super::*;
use crate::datum::point_at_fraction;

fn spec(height: f64, r0: f64, r1: f64, turns: f64, right_handed: bool) -> HelixSpec {
    HelixSpec {
        height,
        radius_start: r0,
        radius_end: r1,
        turns,
        right_handed,
    }
}

/// The curve's knot interval.
fn domain(c: &Curve) -> Extent1d {
    let Curve::Nurbs(n) = c else {
        panic!("a spline: {c:?}")
    };
    n.domain()
}

/// `n + 1` points at even parameters.
fn points(c: &Curve, n: u32) -> Vec<Point3> {
    let d = domain(c);
    (0..=n)
        .map(|i| c.point(d.min() + (d.max() - d.min()) * f64::from(i) / f64::from(n)))
        .collect()
}

fn dist(a: Point3, b: [f64; 3]) -> f64 {
    let [x, y, z] = b;
    (a - Point3::new(x, y, z)).length()
}

/// The pin's `a_placed_helix_starts_on_its_frame_and_winds_on_its_cylinder`: its row-vector
/// matrix `[[0,1,0,0],[-1,0,0,0],[0,0,1,0],[1,2,5,1]]` is the frame at (1, 2, 5) with x along
/// +Y and z along +Z.
#[test]
fn a_placed_helix_starts_on_its_frame_and_winds_on_its_cylinder() {
    let frame = Frame::from_axes(Point3::new(1.0, 2.0, 5.0), Vec3::Y, Vec3::Z).expect("a frame");
    for right_handed in [true, false] {
        let h = helix(&frame, &spec(20.0, 10.0, 10.0, 2.0, right_handed)).expect("a helix");
        assert_eq!(
            h.basis,
            Basis::Sampled {
                owed: Owed::HelixFit
            }
        );
        let c = &h.curve;
        let d = domain(c);
        assert!(
            dist(c.point(d.min()), [1.0, 12.0, 5.0]) < 1e-6,
            "{:?}",
            c.point(d.min())
        );
        assert!(
            dist(c.point(d.max()), [1.0, 12.0, 25.0]) < 1e-6,
            "{:?}",
            c.point(d.max())
        );
        // within the tolerance `helix` asks for: max(20, 10) 1e-6
        let tol = 20.0e-6;
        for (i, p) in points(c, 200).into_iter().enumerate() {
            let r = fmath::hypot(p.x - 1.0, p.y - 2.0);
            assert!((r - 10.0).abs() < tol, "{i}: radius {r}");
            assert!(p.z > 5.0 - tol && p.z < 25.0 + tol, "{i}: {p:?}");
        }
        let early = c.point(d.min() + (d.max() - d.min()) * 0.02);
        assert_eq!(early.x < 1.0, right_handed, "{early:?}");
    }
}

/// The pin's `a_conical_helix_widens_with_its_height`.
#[test]
fn a_conical_helix_widens_with_its_height() {
    let h = helix(&Frame::WORLD, &spec(10.0, 5.0, 15.0, 3.0, true)).expect("a helix");
    for (i, p) in points(&h.curve, 100).into_iter().enumerate() {
        let r = fmath::hypot(p.x, p.y);
        assert!((r - (5.0 + p.z)).abs() < 1e-4, "{i}: radius {r} at {p:?}");
    }
}

/// The pin's `a_helix_with_bad_numbers_is_refused`. Its flat matrix has no counterpart: a
/// [`Frame`] is orthonormal by its type.
#[test]
fn a_helix_with_bad_numbers_is_refused() {
    for (h, r0, r1, t) in [
        (0.0, 1.0, 1.0, 1.0),
        (1.0, 0.0, 1.0, 1.0),
        (1.0, 1.0, -1.0, 1.0),
        (1.0, 1.0, 1.0, 0.0),
        (1.0, 1.0, 1.0, 500.0),
        (f64::NAN, 1.0, 1.0, 1.0),
        (1.0, 1.0, 1.0, f64::INFINITY),
    ] {
        assert_eq!(
            helix(&Frame::WORLD, &spec(h, r0, r1, t, true)),
            Err(HelixError::Argument),
            "{h} {r0} {r1} {t}"
        );
    }
}

/// The pin's `a_helix_of_many_turns_narrows_to_the_model_tolerance` (`curve_length_bound`): a
/// helix of 10 turns and the longest, 124, bracketed to 1e-5 (Simpson's rule narrowing each
/// piece), no shorter than an inscribed polyline of its own points, and within 1e-3 of the
/// exact helix's length, `turns sqrt((2 pi r)^2 + pitch^2)` (the fit is within 4e-5 of it).
#[test]
fn a_helix_of_many_turns_narrows_to_the_model_tolerance() {
    for turns in [10.0, 124.0] {
        let h = helix(&Frame::WORLD, &spec(40.0, 10.0, 10.0, turns, true)).expect("a helix");
        assert!(h.deviation <= 40.0e-6, "{turns}: {}", h.deviation);
        let b = h
            .curve
            .length_bracket(domain(&h.curve), 1e-5)
            .expect("a bracket");
        assert!(b.upper - b.lower <= 1e-5, "{turns}: {b:?}");
        let polyline: f64 = points(&h.curve, 20_000)
            .windows(2)
            .map(|w| match w {
                [a, b] => (*b - *a).length(),
                _ => 0.0,
            })
            .sum();
        assert!(polyline <= b.upper + 1e-9, "{turns}: {polyline} past {b:?}");
        let exact = turns * fmath::hypot(TAU * 10.0, 40.0 / turns);
        assert!(
            (b.lower - exact).abs() < 1e-3 * exact,
            "{turns}: {exact} {b:?}"
        );
    }
}

/// The bar of the engine tests: a cylinder of radius 10 about Z, its face from z = 0 to 40.
fn bar() -> HelixAsk {
    HelixAsk {
        surface: RoundSurface::cylinder(Point3::ORIGIN, Vec3::Z, 10.0),
        extent: [0.0, 40.0],
        input: HelixInput::Turns,
        turns: 4.0,
        pitch: 5.0,
        start: HelixEnd::Angle(0.0),
        end: HelixEnd::Angle(0.0),
        clockwise: true,
    }
}

/// Every point of the placed helix lies within its tolerance of the surface, `radius(z)` the
/// surface's radius at the height `z`.
fn on_surface(ask: &HelixAsk, radius: impl Fn(f64) -> f64) -> Helix {
    let placed = place_helix(ask).expect("a placement");
    let h = placed.helix().expect("a helix");
    let d = domain(&h.curve);
    assert!(
        h.curve.point(d.min()).distance(placed.start) < 1e-6,
        "{placed:?}"
    );
    assert!(
        h.curve.point(d.max()).distance(placed.end) < 1e-6,
        "{placed:?}"
    );
    for p in points(&h.curve, 200) {
        assert!(
            (fmath::hypot(p.x, p.y) - radius(p.z)).abs() < h.tolerance,
            "{p:?}"
        );
        assert!(p.z > -h.tolerance && p.z < 40.0 + h.tolerance, "{p:?}");
    }
    h
}

/// The engine's `turns_over_a_cylinder_face_give_its_height_over_the_turns`, kernel half.
#[test]
fn turns_over_a_cylinder_face_give_its_height_over_the_turns() {
    let placed = place_helix(&bar()).expect("a placement");
    assert!((placed.turns - 4.0).abs() < 1e-12 && (placed.pitch - 10.0).abs() < 1e-9);
    assert!((placed.height - 40.0).abs() < 1e-9, "{placed:?}");
    assert!(dist(placed.start, [10.0, 0.0, 0.0]) < 1e-9);
    assert!(dist(placed.end, [10.0, 0.0, 40.0]) < 1e-9);
    let h = on_surface(&bar(), |_| 10.0);
    assert!((h.tolerance - 40.0e-6).abs() < 1e-18);
}

/// The engine's `pitch_between_two_points_passes_through_both`, kernel half: half a turn
/// and whole turns over 20 mm, 20 / 6 = 3.33 turns nearest 3.5.
#[test]
fn pitch_between_two_points_passes_through_both() {
    let mut ask = bar();
    ask.input = HelixInput::Pitch;
    ask.pitch = 6.0;
    ask.start = HelixEnd::Point(Point3::new(0.0, 10.0, 5.0));
    ask.end = HelixEnd::Point(Point3::new(0.0, -10.0, 25.0));
    let placed = place_helix(&ask).expect("a placement");
    assert!((placed.turns - 3.5).abs() < 1e-9 && (placed.pitch - 20.0 / 3.5).abs() < 1e-9);
    on_surface(&ask, |_| 10.0);
}

/// The engine's `turns_and_pitch_set_the_height_and_need_an_end_angle`, kernel half.
#[test]
fn turns_and_pitch_set_the_height_and_need_an_end_angle() {
    let mut ask = bar();
    ask.input = HelixInput::TurnsAndPitch;
    ask.turns = 2.0;
    ask.pitch = 7.0;
    ask.end = HelixEnd::Angle(90.0);
    let placed = place_helix(&ask).expect("a placement");
    let turns = placed.turns;
    assert!(
        (turns - 2.25).abs() < 1e-9 || (turns - 1.75).abs() < 1e-9,
        "{placed:?}"
    );
    assert!((placed.height - turns * 7.0).abs() < 1e-9, "{placed:?}");
    ask.end = HelixEnd::Point(Point3::new(10.0, 0.0, 14.0));
    let refused = place_helix(&ask).expect_err("an end point with turns and pitch");
    assert_eq!(refused, HelixRefusal::EndPointWithTurnsAndPitch);
    assert!(refused.to_string().contains("turns and pitch fix"));
}

/// The engine's `a_cone_face_gives_a_helix_whose_radius_follows_the_cone`, kernel half: a
/// frustum from radius 15 at z = 0 to 5 at z = 20, so the radius at z is `15 - z / 2`.
#[test]
fn a_cone_face_gives_a_helix_whose_radius_follows_the_cone() {
    let mut ask = bar();
    ask.surface = RoundSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        radius_at_origin: 15.0,
        slope: -0.5,
    };
    ask.extent = [0.0, 20.0];
    ask.turns = 3.0;
    let placed = place_helix(&ask).expect("a placement");
    assert!((placed.height - 20.0).abs() < 1e-6, "{placed:?}");
    let h = placed.helix().expect("a helix");
    for p in points(&h.curve, 200) {
        assert!(
            (fmath::hypot(p.x, p.y) - (15.0 - p.z / 2.0)).abs() < 1e-4,
            "{p:?}"
        );
    }
}

/// The engine's `the_direction_turns_the_helix_the_other_way`, kernel half: clockwise looking
/// up the axis is right-handed, to +y first; counter-clockwise its mirror in y.
#[test]
fn the_direction_turns_the_helix_the_other_way() {
    let mut ask = bar();
    ask.turns = 2.0;
    let cw = place_helix(&ask)
        .expect("a placement")
        .helix()
        .expect("a helix");
    ask.clockwise = false;
    let ccw = place_helix(&ask)
        .expect("a placement")
        .helix()
        .expect("a helix");
    let (a, b) = (points(&cw.curve, 100)[3], points(&ccw.curve, 100)[3]);
    assert!((a.x - b.x).abs() < 1e-6 && (a.y + b.y).abs() < 1e-6 && (a.z - b.z).abs() < 1e-6);
    // 3 steps of 100 over 2 turns are 21.6 deg round
    let y = 10.0 * fmath::sin(21.6_f64.to_radians());
    assert!(
        (a.y - y).abs() < 1e-2 && (b.y + y).abs() < 1e-2,
        "{a:?} {b:?}"
    );
}

/// The engine's `a_helix_follows_its_face_when_the_body_changes`, kernel half: the bar made
/// radius 12 and 60 high winds its 4 turns on the new face.
#[test]
fn a_helix_follows_its_face_when_the_body_changes() {
    let mut ask = bar();
    ask.surface.radius_at_origin = 12.0;
    ask.extent = [0.0, 60.0];
    let placed = place_helix(&ask).expect("a placement");
    assert!(
        dist(placed.start, [12.0, 0.0, 0.0]) < 1e-9 && dist(placed.end, [12.0, 0.0, 60.0]) < 1e-9
    );
    let h = placed.helix().expect("a helix");
    for p in points(&h.curve, 200) {
        assert!((fmath::hypot(p.x, p.y) - 12.0).abs() < h.tolerance, "{p:?}");
    }
}

fn model_tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE))
}

/// The engine's `a_plane_along_a_helix_of_many_turns_is_placed_halfway_along_it` and
/// `a_plane_anywhere_along_a_long_helix_stands_square_to_it`, kernel half (Plane Along Path's
/// point): the helix climbs evenly, so a fraction `t` of its length is `t` of its turns and its
/// rise; the point is within 1e-3 of the exact helix's there and its tangent along the exact
/// helix's, `(-r sin, r cos, pitch / 2 pi)`, within 1e-6.
#[test]
fn a_point_anywhere_along_a_long_helix_is_on_it_and_along_it() {
    for (turns, ts) in [(10.0, &[0.0, 0.13, 0.5, 0.77, 1.0][..]), (124.0, &[0.13])] {
        let mut ask = bar();
        ask.turns = turns;
        let h = place_helix(&ask)
            .expect("a placement")
            .helix()
            .expect("a helix");
        for &t in ts {
            let along = point_at_fraction(&h.curve, domain(&h.curve), t, &model_tol())
                .expect("a point along");
            let (sin, cos) = fmath::sin_cos(TAU * turns * t);
            let at = [10.0 * cos, 10.0 * sin, 40.0 * t];
            assert!(
                dist(along.point, at) < 1e-3,
                "{turns} turns, t {t}: {along:?}"
            );
            let exact = Vec3::new(-10.0 * sin, 10.0 * cos, 40.0 / (TAU * turns));
            let square = along.tangent.dot(exact) / exact.length();
            assert!(
                (square - 1.0).abs() < 1e-6,
                "{turns} turns, t {t}: {along:?}"
            );
        }
    }
}
