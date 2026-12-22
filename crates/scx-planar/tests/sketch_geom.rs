// Written for solidcorex. Apache-2.0.
//! What a sketch reads off lines and circles (PF5069, research 107 slice S3): SolidCraft's
//! `cad_geom::sketch` tests, on scx's types.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::sketch_geom::{
    ArcEnds, Circle, CircleEdge, apart_along, circle_edge_from_point, closed_arc_circle,
    corner_at_width, end_passed, ends_along, far_edge_from_point, far_half_from_circle,
    far_half_from_line, far_side_along, line_copy, line_meets_circle, loop_ends_onto_line,
    runs_along, same_closed_arc_circle, slid_along, width_across,
};
use scx_planar::{Loop2, Seg2};

const X: UnitVec2 = UnitVec2::X;
const Y: UnitVec2 = UnitVec2::Y;
const O: Point2 = Point2::ORIGIN;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn circle(x: f64, y: f64, radius: f64) -> Circle {
    Circle {
        centre: p(x, y),
        radius,
    }
}

/// The start and the end of a segment that has them.
fn ends(s: &Seg2) -> [Point2; 2] {
    let (Some(a), Some(b)) = (s.start(), s.end()) else {
        unreachable!("a segment with ends: {s:?}")
    };
    [a, b]
}

fn near(a: Point2, b: Point2, tol: f64) -> bool {
    a.distance(b) <= tol
}

/// A circle of radius 1 a million along the x axis meets it where its centre is 0.99999 above
/// it, `sqrt(1 - 0.99999^2)` either side, and misses it where the centre is 1.00001 above: the
/// gap of 1e-5 survives the million (solidcore #3598).
#[test]
fn a_line_meets_a_circle_far_along_it() {
    assert_eq!(line_meets_circle(O, X, circle(1e6, 1.00001, 1.0)), None);
    let [a, b] = line_meets_circle(O, X, circle(1e6, 0.99999, 1.0)).expect("they meet");
    let half = (1.0_f64 - 0.99999 * 0.99999).sqrt();
    assert!(near(a, p(1e6 - half, 0.0), 1e-9), "{a:?}");
    assert!(near(b, p(1e6 + half, 0.0), 1e-9), "{b:?}");
    let meets = line_meets_circle(O, Y, circle(0.0, 5.0, 2.0));
    assert_eq!(meets, Some([p(0.0, 3.0), p(0.0, 7.0)]));
}

/// The arc of the unit circle from `start` through `sweep`, closed over the top at (0, 1).
fn arc_under_the_top(start: f64, sweep: f64) -> Loop2 {
    let arc = Seg2::Arc {
        centre: O,
        radius: 1.0,
        start,
        sweep,
    };
    let (top, [from, to]) = (p(0.0, 1.0), ends(&arc));
    let line = |a, b| Seg2::Line { a, b };
    Loop2 {
        segs: vec![arc, line(to, top), line(top, from)],
    }
}

/// Every segment of `lp` ends where the next starts.
fn assert_closed(lp: &Loop2) {
    let next = lp.segs.iter().cycle().skip(1);
    for (s, t) in lp.segs.iter().zip(next) {
        let ([_, e], [f, _]) = (ends(s), ends(t));
        assert!(near(e, f, 1e-12), "{e:?} {f:?}");
    }
}

/// A short arc wholly a hair past the line keeps its ends: moving either turns it back, moving
/// both shrinks it to nothing. An arc that starts past the line and ends before it starts on
/// the line, at (1, 0), on its own circle.
#[test]
fn a_short_arc_past_the_line_keeps_its_ends() {
    let short = arc_under_the_top(-4e-5, 3e-5);
    assert_eq!(loop_ends_onto_line(&short, O, X, 1e-4, 1e-9), short);
    let moved = loop_ends_onto_line(&arc_under_the_top(-4e-5, 0.5), O, X, 1e-4, 1e-9);
    assert_closed(&moved);
    let Some(&Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    }) = moved.segs.first()
    else {
        panic!("{moved:?}");
    };
    assert_eq!((centre, radius), (O, 1.0));
    assert!(start.abs() < 1e-12, "{start}");
    // The far end stays: 0.5 - 4e-5 round the circle.
    assert!((sweep - (0.5 - 4e-5)).abs() < 1e-12, "{sweep}");
}

/// A quarter of an ellipse as a conic whose end is 3e-5 past the axis goes to its foot on it,
/// with the line beside it; the same end 3e-5 short of the axis, 2e-4 past it, or between two
/// lines stays.
#[test]
fn a_curves_end_past_the_axis_goes_to_its_foot() {
    let profile = |y: f64| {
        let end = p(4.0, y);
        Loop2 {
            segs: vec![
                Seg2::Conic {
                    a: p(0.0, 2.0),
                    apex: p(4.0, 2.0),
                    b: end,
                    w: 0.5_f64.sqrt(),
                },
                Seg2::Line { a: end, b: O },
                Seg2::Line {
                    a: O,
                    b: p(0.0, 2.0),
                },
            ],
        }
    };
    let onto = |lp: &Loop2| loop_ends_onto_line(lp, O, X, 1e-4, 1e-9);
    assert_eq!(onto(&profile(-3e-5)), profile(0.0));
    for y in [3e-5, -2e-4] {
        assert_eq!(onto(&profile(y)), profile(y), "{y}");
    }
    let corner = Loop2::polygon(&[p(0.0, 2.0), O, p(4.0, -3e-5)]);
    assert_eq!(onto(&corner), corner);
}

/// Beside a segment 10 long is from a tenth of its length before its start to a tenth past its
/// end, whatever the distance across; past that is past the end it is nearer.
#[test]
fn a_point_beside_a_segment_or_past_one_of_its_ends() {
    let (a, b) = (O, p(0.0, 10.0));
    for y in [-1.0, 0.0, 5.0, 10.0, 11.0] {
        assert_eq!(end_passed(a, b, p(-30.0, y)), None, "beside at y = {y}");
    }
    assert_eq!(end_passed(a, b, p(3.0, -1.5)), Some(a));
    assert_eq!(end_passed(a, b, p(-3.0, 11.5)), Some(b));
    assert_eq!(end_passed(a, a, p(0.0, 50.0)), None);
}

/// From a line along y = -10 the far half of a circle about the origin is its upper half; a
/// click on its side, or a hair past it, is on the near half. A line through the centre has no
/// far half, nor has a line of no direction.
#[test]
fn the_far_half_of_a_circle_from_a_line() {
    let c = circle(0.0, 0.0, 5.0);
    let (a, b) = (p(-20.0, -10.0), p(20.0, -10.0));
    assert!(far_half_from_line(c, a, b, p(0.0, 5.0)));
    for at in [p(0.0, -5.0), p(5.0, 0.0), p(5.0, 0.1)] {
        assert!(!far_half_from_line(c, a, b, at), "{at:?}");
    }
    let top = p(0.0, 5.0);
    assert!(!far_half_from_line(c, p(-1.0, 0.0), p(1.0, 0.0), top));
    assert!(!far_half_from_line(c, a, a, top));
}

/// The side is told by the circle's own size wherever the sketch is: a centre 0.0005 above the
/// line has a far half at x = 1e6 as at 0.
#[test]
fn the_far_half_does_not_depend_on_where_the_sketch_is() {
    for x in [0.0, 1.0e6] {
        let (a, b) = (p(x - 10.0, 0.0), p(x + 10.0, 0.0));
        let c = circle(x, 0.0005, 1.0);
        assert!(far_half_from_line(c, a, b, p(x, 1.0005)), "{x}");
    }
}

/// Two circles apart: each one's far half faces away from the other. Concentric circles, and
/// one inside the other, have none.
#[test]
fn the_far_half_of_a_circle_from_another() {
    let (c, d) = (circle(0.0, 0.0, 5.0), circle(20.0, 0.0, 3.0));
    assert!(far_half_from_circle(c, d, p(-5.0, 0.0)));
    assert!(!far_half_from_circle(c, d, p(5.0, 0.0)));
    assert!(far_half_from_circle(d, c, p(23.0, 0.0)));
    assert!(!far_half_from_circle(c, d, p(0.0, -5.0)));
    let round = circle(0.0, 0.0, 8.0);
    assert!(!far_half_from_circle(c, round, p(-5.0, 0.0)));
    let (inner, outer) = (circle(0.0, 0.0, 1.0), circle(2.0, 0.0, 10.0));
    assert!(!far_half_from_circle(inner, outer, p(-1.0, 0.0)));
}

/// (1, 2) and (4, 6) are 5 apart, 3 along x and 4 along y; measured back, the direction turns to
/// face the other point. Level points measure along +x, coinciding points 0.
#[test]
fn how_far_apart_two_points_are_along_an_axis() {
    let (a, b) = (p(1.0, 2.0), p(4.0, 6.0));
    let (d, u) = apart_along(a, b, None);
    assert!((d - 5.0).abs() < 1e-12);
    assert!((u.x - 0.6).abs() < 1e-15 && (u.y - 0.8).abs() < 1e-15);
    assert_eq!(apart_along(a, b, Some(X)), (3.0, X));
    assert_eq!(apart_along(a, b, Some(Y)), (4.0, Y));
    assert_eq!(apart_along(b, a, Some(X)), (3.0, -X));
    assert_eq!(apart_along(a, p(1.0, 9.0), Some(X)), (0.0, X));
    assert_eq!(apart_along(a, a, None), (0.0, X));
}

/// Along x the other circle lies to the right, so a click right of the centre is the near edge
/// and left of it the far one. No side where the centres, or the click and the centre, line up
/// across the axis.
#[test]
fn the_side_of_a_click_along_an_axis_picks_the_far_edge() {
    let (a, b) = (O, p(4.0, 20.0));
    assert_eq!(far_side_along(a, b, p(5.0, 0.0), X), Some(false));
    assert_eq!(far_side_along(a, b, p(-5.0, 0.0), X), Some(true));
    assert_eq!(far_side_along(b, a, p(7.0, 20.0), X), Some(true));
    assert_eq!(far_side_along(b, a, p(1.0, 20.0), X), Some(false));
    assert_eq!(far_side_along(a, b, p(0.0, -5.0), Y), Some(true));
    assert_eq!(far_side_along(a, p(0.0, 20.0), p(5.0, 0.0), X), None);
    assert_eq!(far_side_along(a, b, p(0.0, 5.0), X), None);
}

/// A circle of radius 5 at (3, 20) from the origin: along the line to it the near half faces
/// down; along x a click left of the centre is the near edge wherever up or down it is; a click
/// straight above or below the centre is told by the half.
#[test]
fn the_side_of_a_click_picks_a_circles_edge_from_a_point() {
    let c = circle(3.0, 20.0, 5.0);
    let far = |x: f64, y: f64, axis| far_edge_from_point(c, O, p(x, y), axis);
    assert!(!far(3.0, 15.0, None) && far(3.0, 25.0, None));
    assert!(!far(-2.0, 20.0, Some(X)) && far(8.0, 20.0, Some(X)));
    assert!(!far(-1.0, 23.0, Some(X)) && far(7.0, 17.0, Some(X)));
    assert!(!far(3.0, 15.0, Some(Y)) && far(3.0, 25.0, Some(Y)));
    assert!(far(3.0, 25.0, Some(X)) && !far(3.0, 15.0, Some(X)));
}

/// From inside the circle the far edge is across the centre; from the centre no half faces
/// away; a point straight below counts as towards +x along x.
#[test]
fn a_circles_far_edge_from_a_point_inside_or_level_with_it() {
    let c = circle(0.0, 0.0, 5.0);
    let (left, right) = (p(-5.0, 0.0), p(5.0, 0.0));
    let far = |from: Point2, at: Point2, axis| far_edge_from_point(c, from, at, axis);
    assert!(far(p(2.0, 0.0), left, None) && !far(p(2.0, 0.0), right, None));
    assert!(!far(O, left, None) && !far(O, right, None));
    let below = p(0.0, -20.0);
    assert!(far(below, left, Some(X)) && !far(below, right, Some(X)));
}

/// From 12 away a circle of radius 5 is 7 away at its near edge and 17 at its far one; a point
/// 2 from the centre is 3 within the near edge and 7 from the far one. Each distance gives back
/// how far the point is, and is the distance to the edge point.
#[test]
fn the_distance_from_a_point_to_either_edge_of_a_circle() {
    let c = circle(0.0, 0.0, 5.0);
    for (apart, edge, gap) in [
        (12.0, CircleEdge::Near, 7.0),
        (12.0, CircleEdge::Far, 17.0),
        (2.0, CircleEdge::NearFromInside, 3.0),
        (2.0, CircleEdge::Far, 7.0),
    ] {
        assert_eq!(edge.gap(apart, 5.0), gap);
        assert_eq!(edge.apart_for(gap, 5.0), apart);
        let from = p(apart, 0.0);
        let (on, _) = circle_edge_from_point(c, from, edge == CircleEdge::Far, None);
        assert_eq!(on.distance(from), gap);
    }
    assert!(CircleEdge::Far.apart_for(3.0, 5.0) < 0.0);
    let edge = |far| circle_edge_from_point(c, p(12.0, 0.0), far, Some(Y)).0;
    assert_eq!((edge(false), edge(true)), (p(0.0, 5.0), p(0.0, -5.0)));
}

/// The gradients of an arc's edge distance, against the distance itself measured a step either
/// side: opening the point along x from level, the way the radius's own change helps.
#[test]
fn an_arcs_distance_opens_the_way_its_radius_helps() {
    let start = Some(p(5.0, 0.0));
    let x = *X;
    let none = Vec2::new(0.0, 0.0);
    let open = |edge: CircleEdge, start| edge.opening(O, start, X);
    assert_eq!(open(CircleEdge::NearFromInside, start), [x, x]);
    assert_eq!(open(CircleEdge::Far, start), [x, x]);
    assert_eq!(open(CircleEdge::Near, start), [-x, -x]);
    assert_eq!(open(CircleEdge::NearFromInside, None), [-x, none]);
    assert_eq!(open(CircleEdge::Far, None), [x, none]);
}

/// The first farthest back and the first farthest forward of some points.
#[test]
fn the_reach_of_points_along_a_direction() {
    let points = [p(3.0, 0.0), p(-2.0, 5.0), p(7.0, 1.0), p(-2.0, -4.0)];
    assert_eq!(ends_along(&points, X), Some([p(-2.0, 5.0), p(7.0, 1.0)]));
    assert_eq!(ends_along(&points, Y), Some([p(-2.0, -4.0), p(-2.0, 5.0)]));
    assert_eq!(ends_along(&[], X), None);
}

/// Half of the gap of 5 between (1, 2) and (4, 6), along (0.6, 0.8).
#[test]
fn a_point_slides_along_a_line() {
    let to = slid_along(p(1.0, 2.0), p(4.0, 6.0), p(10.0, 0.0)).expect("a direction");
    assert!(near(to, p(11.5, 2.0), 1e-12), "{to:?}");
    assert_eq!(slid_along(p(3.0, 3.0), p(3.0, 3.0), O), None);
}

/// A typed width lifts the cursor's foot to the cursor's side; a coinciding edge stands for x.
/// The width read back is signed, positive to the left of the edge.
#[test]
fn a_typed_width_corners_and_reads_across_the_first_edge() {
    let edge = p(10.0, 0.0);
    assert_eq!(corner_at_width(O, edge, p(4.0, 3.0), 5.0), p(4.0, 5.0));
    assert_eq!(corner_at_width(O, edge, p(4.0, -3.0), 5.0), p(4.0, -5.0));
    let twice = p(2.0, 2.0);
    let corner = corner_at_width(twice, twice, p(5.0, 4.0), 5.0);
    assert_eq!(corner, p(5.0, 7.0));
    assert_eq!(width_across(O, edge, p(3.0, 4.0)), 4.0);
    assert_eq!(width_across(p(1.0, 2.0), p(1.0, 6.0), p(4.0, 2.0)), -3.0);
}

/// A line copies to its left, or with a negative distance to its right; a copy cut to run back,
/// or to a point, does not run along it.
#[test]
fn a_line_copy_lies_to_the_left_and_a_run_over_copy_runs_back() {
    let (a, b) = (O, p(4.0, 0.0));
    assert_eq!(line_copy(a, b, 2.0), Some([p(0.0, 2.0), p(4.0, 2.0)]));
    assert_eq!(line_copy(a, b, -2.0), Some([p(0.0, -2.0), p(4.0, -2.0)]));
    assert_eq!(line_copy(b, b, 2.0), None);
    let runs = |from: f64, to: f64| runs_along(p(from, 2.0), p(to, 2.0), a, b, 1e-7);
    assert!(runs(1.0, 3.0));
    assert!(!runs(3.0, 1.0) && !runs(3.0, 3.0));
}

/// The arcs between successive `angles` (radians) round the circle `c`.
fn arcs_between(c: Circle, angles: &[f64]) -> Vec<ArcEnds> {
    let at = |a: f64| {
        let (sin, cos) = scx_num::fmath::sin_cos(a);
        c.centre + Vec2::new(cos, sin) * c.radius
    };
    let next = angles.iter().skip(1);
    angles
        .iter()
        .zip(next)
        .map(|(&a, &b)| ArcEnds {
            centre: c.centre,
            start: at(a),
            end: at(b),
        })
        .collect()
}

/// Arcs that divide a circle once are it, however they are cut and whatever order they come in.
/// One missing, one twice over, a second round, an arc of another circle or a single arc are not
/// a circle, and a circle moved or resized is another.
#[test]
fn arcs_that_divide_a_circle_are_that_circle() {
    let c = circle(3.0, -2.0, 7.0);
    let thirds = arcs_between(c, &[0.2, 1.7, 4.0, 0.2 + TAU]);
    let found = closed_arc_circle(&thirds).expect("a circle");
    assert!(near(found.centre, c.centre, 1e-12) && (found.radius - 7.0).abs() < 1e-12);
    let mut halves = arcs_between(c, &[1.0, 3.0, 1.0 + TAU]);
    halves.reverse();
    assert!(same_closed_arc_circle(&thirds, &halves));

    assert_eq!(closed_arc_circle(&thirds[..2]), None);
    assert_eq!(closed_arc_circle(&thirds[..1]), None);
    let twice: Vec<ArcEnds> = thirds.iter().chain(&thirds).copied().collect();
    assert_eq!(closed_arc_circle(&twice), None);
    // Two whole rounds cut at different places: every end has one successor, but two turns.
    let rounds: Vec<ArcEnds> = thirds.iter().chain(&halves).copied().collect();
    assert_eq!(closed_arc_circle(&rounds), None);
    let mut mixed = thirds.clone();
    mixed.extend(arcs_between(circle(3.0, -2.0, 6.0), &[0.0, FRAC_PI_2]));
    assert_eq!(closed_arc_circle(&mixed), None);

    for other in [circle(3.1, -2.0, 7.0), circle(3.0, -2.0, 7.1)] {
        let arcs = arcs_between(other, &[0.0, 2.0, TAU]);
        assert!(closed_arc_circle(&arcs).is_some());
        assert!(!same_closed_arc_circle(&thirds, &arcs));
    }
}
