// Written for solidcorex. Apache-2.0.
//! solidcore curve-intersection tests of batch D6 (row PF5057, second part) as scx tests of
//! [`Curve::meetings`], at the places the pin's classifier tests guard:
//!
//! - `curve_class/p9.rs::a_kept_source_cache_intersects_edges_as_fresh_caches`: a cubic
//!   B-spline against a row of segments (far from it, near misses inside its control box,
//!   crossings): each crossing is one meeting where the segment's line is, each other
//!   segment none, in either order of the pair, however the calls are ordered (the pin's
//!   kept cache is its own device; scx keeps none between calls, and the answer must not
//!   depend on what was asked before).
//! - `curve_class/shared_vertex_run.rs` (4 tests, #15417): two edges that leave one vertex
//!   tangent and stay within the reach of each other over a stretch are one contact at the
//!   vertex, not a meeting at the vertex and a second one further out; a pair that meets at
//!   two vertices has both; and edges that part again beyond the reach keep only their
//!   points.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Line, Meeting, Meetings};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn e(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn ask(a: &Curve, over: Extent1d, b: &Curve, other: Extent1d, reach: f64) -> Meetings {
    a.meetings(
        over,
        b,
        other,
        reach,
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
    .unwrap()
}

fn segment(from: [f64; 2], dir: [f64; 2], len: f64) -> Curve {
    let d = Vec3::new(dir[0], dir[1], 0.0);
    Curve::Line(Line::new(Point3::new(from[0], from[1], 0.0), d * len).unwrap())
}

/// The planar cubic B-spline through the pin's five control points.
fn cubic() -> Curve {
    let pts = [[0.0, 0.0], [1.0, 2.0], [3.0, -1.0], [4.0, 1.0], [6.0, 0.0]];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = pts.iter().map(|p| [p[0], p[1], 0.0]).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
}

#[test]
fn a_cubic_spline_meets_each_segment_that_crosses_it_once_and_none_that_miss_it() {
    let reach = 1e-6;
    let spline = cubic();
    let over = e(0.0, 1.0);
    let up = [0.0, 1.0];
    let along = [1.0, 0.0];
    // (segment, the x of the one crossing, if any), in the pin's order: misses and crossings
    // in turn. The near misses lie at y = 1.9, inside the control box and above the curve.
    let rows: Vec<(Curve, Option<f64>)> = vec![
        (segment([-10.0, 20.0], along, 1.0), None),
        (segment([0.5, 1.9], along, 0.5), None),
        (segment([1.0, -5.0], up, 10.0), Some(1.0)),
        (segment([2.0, 1.9], along, 0.5), None),
        (segment([3.5, 1.9], along, 0.5), None),
        (segment([2.5, -5.0], up, 10.0), Some(2.5)),
        (segment([4.0, -5.0], up, 10.0), Some(4.0)),
        (segment([4.5, 1.9], along, 0.5), None),
    ];
    // In the pin's order, then reversed: the same answer for a segment whatever came before.
    for order in [
        (0..rows.len()).collect::<Vec<_>>(),
        (0..rows.len()).rev().collect(),
    ] {
        for i in order {
            let (target, x) = &rows[i];
            let tover = e(0.0, 1.0);
            let got = ask(&spline, over, target, tover, reach);
            let back = ask(target, tover, &spline, over, reach);
            for (m, name) in [(&got, "spline first"), (&back, "segment first")] {
                match x {
                    None => assert!(m.meets.is_empty(), "segment {i}, {name}: {m:?}"),
                    Some(x) => {
                        let [Meeting::Point { t, gap }] = m.meets.as_slice() else {
                            panic!("segment {i}, {name}: one crossing wanted: {m:?}");
                        };
                        assert!(*gap <= reach, "segment {i}, {name}: gap {gap}");
                        let at = if name == "spline first" {
                            spline.point(t[0])
                        } else {
                            spline.point(t[1])
                        };
                        assert!((at.x - x).abs() <= 1e-5, "segment {i}, {name}: {at:?}");
                    }
                }
            }
        }
    }
}

/// The shared vertex is the origin; the line leaves it along x and the arc of radius `radius`
/// leaves it along x too (tangent), curving up. The arc's parameter is its angle.
fn tangent_pair(radius: f64) -> (Curve, Curve) {
    let line = segment([0.0, 0.0], [1.0, 0.0], 1.0);
    let centre = Frame::new(
        Point3::new(0.0, radius, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let arc = Curve::Circle(Circle::new(centre, Length::from_mm(radius), Sense::Forward).unwrap());
    (line, arc)
}

/// An edge and a neighbour that leave their vertex tangent and stay within the reach of each
/// other over the stretch to `s = sqrt(2 radius reach)` (here 0.105: the gap `s^2 / 2 radius`
/// is 1.3e-5 at 0.085, as the pin's boss foot round has it): one contact, which holds the
/// vertex. No second meeting is reported further out (the pin's tangent point 0.085 before
/// the vertex, which made a sliver face).
#[test]
fn edges_tangent_at_their_shared_vertex_meet_in_one_contact_that_holds_the_vertex() {
    let reach = 2e-5;
    let radius = 278.0;
    let (line, arc) = tangent_pair(radius);
    let reach_ends = (2.0_f64 * radius * reach).sqrt();
    let got = ask(&line, e(0.0, 0.3), &arc, e(0.0, 0.3 / radius), reach);
    assert_eq!(got.meets.len(), 1, "one contact, not two: {got:?}");
    match got.meets[0] {
        Meeting::Point { t, gap } => {
            assert!(t[0] <= 1e-9 && t[1] <= 1e-9 && gap <= reach, "{got:?}");
        }
        Meeting::Overlap {
            over: [l, a],
            gap_at_ends,
            ..
        } => {
            assert!(
                l.min() <= 1e-9 && a.min() <= 1e-9,
                "starts at the vertex: {got:?}"
            );
            assert!(gap_at_ends <= reach, "{got:?}");
            // it does not run on past where the curves part
            assert!(l.max() <= reach_ends * 1.05 + 1e-9, "{got:?}");
        }
    }
}

/// The same pair where the edges part by more than the reach within a few reaches of the
/// vertex (a tight arc): the contact at the vertex is a point or a short stretch, still one
/// meeting and still at the vertex.
#[test]
fn edges_that_part_quickly_from_a_shared_vertex_meet_there_alone() {
    let reach = 2e-5;
    let (line, arc) = tangent_pair(2.0);
    let got = ask(&line, e(0.0, 1.0), &arc, e(0.0, 0.5), reach);
    assert_eq!(got.meets.len(), 1, "{got:?}");
    match got.meets[0] {
        Meeting::Point { t, .. } => assert!(t[0] <= 1e-9 && t[1] <= 1e-9, "{got:?}"),
        Meeting::Overlap { over: [l, _], .. } => {
            // sqrt(2 * 2 * 2e-5) = 0.009
            assert!(l.min() <= 1e-9 && l.max() <= 0.01, "{got:?}");
        }
    }
}

/// A segment and the circle through its two ends, which cross there at 45 degrees: the
/// meetings are the two ends, each kept as the point it is.
#[test]
fn edges_that_share_two_vertices_meet_at_both() {
    let reach = 2e-5;
    let line = segment([0.0, 0.0], [1.0, 0.0], 1.0);
    let frame = Frame::new(
        Point3::new(0.5, 0.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let r = 0.5_f64.sqrt();
    let circle = Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
    // the circle's points (0,0) and (1,0) are at angles 5pi/4 and 7pi/4
    let got = ask(
        &line,
        e(0.0, 1.0),
        &circle,
        e(
            1.25 * core::f64::consts::PI - 0.1,
            1.75 * core::f64::consts::PI + 0.1,
        ),
        reach,
    );
    let mut at: Vec<f64> = got
        .meets
        .iter()
        .map(|m| match m {
            Meeting::Point { t, gap } => {
                assert!(*gap <= reach, "{got:?}");
                t[0]
            }
            Meeting::Overlap { .. } => panic!("two crossings, no overlap: {got:?}"),
        })
        .collect();
    at.sort_by(f64::total_cmp);
    assert_eq!(at.len(), 2, "{got:?}");
    assert!(at[0].abs() <= 1e-6 && (at[1] - 1.0).abs() <= 1e-6, "{at:?}");
}
