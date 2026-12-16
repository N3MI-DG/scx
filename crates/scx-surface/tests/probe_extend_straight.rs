// Written for solidcorex. Apache-2.0.
//! Row PF4955 (unclear-probe-1, slice 1): the pin's own extend cases of #30942 (the straight
//! sides of a rational sheet whose weights grow 1.5 and 3 times along u, extended on both
//! ends, again after an earlier extension, and a bent two-leg side mirrored, not continued
//! along its last leg).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Boundary, Net, NurbsSurface};
use scx_surface::{ContinueAs, SideGrown, Surface, extend_by_distance, extend_sides_over_by};

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The pin's `spline` of #30942's sheet: the line from (0, 0, 0)-(0, 0, 1) at u = 0 to
/// (1, 0, 0)-(1, 0, 1) at u = 1, the weights 1 and 1 at u = 0 and 1.5 and 3 at u = 1 (the
/// pin lists them homogeneous: (1.5, 0, 0, 1.5) and (3, 0, 3, 3)).
fn growing_weights() -> Surface {
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
    ];
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(
        knots(),
        knots(),
        Net::new(2, 2, points).unwrap(),
        Some(Net::new(2, 2, vec![1.0, 1.0, 1.5, 3.0]).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

fn mid(s: &Surface, u: f64) -> Point3 {
    s.point(Point2::new(u, 0.5))
}

/// Pin `both_ends_of_a_straight_side_extend_past_the_limit_of_its_growing_weights` (#30942):
/// both ends of the straight direction extended one after the other, the second as straight
/// as the first though its rows have the first's leg by then, at 0.1, 0.5, 2 and 5.
#[test]
#[ignore = "PF4977 NotExact past the weights limit"]
fn both_ends_of_a_straight_side_extend_past_the_limit_of_its_growing_weights() {
    let s = growing_weights();
    let mut misses = Vec::new();
    for d in [0.1, 0.5, 2.0, 5.0] {
        let r = extend_sides_over_by(
            &s,
            boxed(0.0, 0.0, 1.0, 1.0),
            ContinueAs::Tangent,
            [Some(d), Some(d), None, None],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        match r {
            Ok(e) => {
                for side in e.sides.iter().take(2) {
                    if *side != SideGrown::Extended {
                        misses.push(format!("{d}: {:?}", e.sides));
                    }
                }
            }
            Err(e) => misses.push(format!("{d}: {e:?}")),
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// Pin `a_straight_sheet_extended_before_extends_on_its_other_side_too` (#30942): a sheet
/// extended on one side, then on the other in a second call (Extend Sheet on a surface an
/// earlier feature already grew): the second side runs on along the sheet's line by d, both
/// ways round, at 0.1, 0.5 and 2.
#[test]
#[ignore = "PF4977 NotExact past the weights limit"]
fn a_straight_sheet_extended_before_extends_on_its_other_side_too() {
    let s = growing_weights();
    for (first, second) in [
        (Boundary::UMin, Boundary::UMax),
        (Boundary::UMax, Boundary::UMin),
    ] {
        for d in [0.1, 0.5, 2.0] {
            let dom = boxed(0.0, 0.0, 1.0, 1.0);
            let once = extend_by_distance(&s, dom, first, d, ContinueAs::Tangent)
                .unwrap_or_else(|e| panic!("{first:?} {d}: {e:?}"));
            let grown = &once.extended.surface;
            let twice = extend_by_distance(grown, once.to, second, d, ContinueAs::Tangent)
                .unwrap_or_else(|e| panic!("{first:?} then {second:?} {d}: {e:?}"));
            let (lo, hi) = (once.to, twice.to);
            let (edge, end) = if second == Boundary::UMax {
                (
                    mid(grown, lo.max().x),
                    mid(&twice.extended.surface, hi.max().x),
                )
            } else {
                (
                    mid(grown, lo.min().x),
                    mid(&twice.extended.surface, hi.min().x),
                )
            };
            let (along, run) = (mid(&s, 1.0) - mid(&s, 0.0), end - edge);
            assert!(
                along.cross(run).length() < 1e-9 * d * along.length(),
                "{first:?} {d}: {end:?}"
            );
            assert!(
                (run.length() - d).abs() < 1e-6 * d,
                "{first:?} then {second:?} {d}: {end:?}"
            );
        }
    }
}

/// Pin `a_bent_side_of_straight_legs_is_mirrored_not_continued_along_its_last_leg`
/// (#30942): a degree 1 side of two legs that bend, from (0, 0) by (1, 0) to (1, 1): Tangent
/// by 2 mirrors the bend, running by (1, 2) back to (0, 2); Ruled continues the last leg,
/// ending at (1, 3).
#[test]
fn a_bent_side_of_straight_legs_is_mirrored_not_continued_along_its_last_leg() {
    let points = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    for (how, to) in [
        (ContinueAs::Tangent, Vec3::new(0.0, 2.0, 0.5)),
        (ContinueAs::Ruled, Vec3::new(1.0, 3.0, 0.5)),
    ] {
        let e = extend_by_distance(&s, boxed(0.0, 0.0, 2.0, 1.0), Boundary::UMax, 2.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
        let p = mid(&e.extended.surface, e.to.max().x);
        let want = Point3::new(to.x, to.y, to.z);
        assert!((p - want).length() < 1e-6, "{how:?}: {p:?}");
    }
}
