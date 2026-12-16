// Written for solidcorex. Apache-2.0.
//! A cut whose tool touches the material at one point (PF4662): the pin's brep boolean keeps
//! the answer as one face whose loops meet at that vertex, so the answer is one region with a
//! hole pinched there. SolidCraft sc-911 G9 [46] `fold_past_zone_material_one_side_holds` (a
//! diamond cut touching a diamond hole at (0,0)) and [39] `a_cut_out_with_a_corner_on_the_
//! sheets_edge_at_a_bend_folds_with_the_sheet` (a triangle whose corner lies on the strip's edge).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, Segment, boolean_chorded};

fn ring(pts: &[(f64, f64)]) -> Vec<Segment> {
    let p = |i: usize| Point2::new(pts[i % pts.len()].0, pts[i % pts.len()].1);
    (0..pts.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The one region of `a - b` at the pin's zone.
fn cut(a: &Region, b: &Region) -> Region {
    let pieces = boolean_chorded(
        &[a],
        &[b],
        RegionOp::Subtract,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(pieces.len(), 1);
    pieces.into_iter().next().unwrap().region
}

#[test]
fn a_diamond_cut_touching_a_diamond_hole_at_a_corner_is_a_second_hole_pinched_there() {
    let plate = Region::new(
        ring(&[(-60.0, 40.0), (-60.0, -40.0), (60.0, -40.0), (60.0, 40.0)]),
        vec![ring(&[(0.0, 10.0), (5.0, 5.0), (0.0, 0.0), (-5.0, 5.0)])],
        Resolution::DEFAULT,
    )
    .unwrap();
    let tool = Region::new(
        ring(&[(0.0, 0.0), (-5.0, -5.0), (0.0, -10.0), (5.0, -5.0)]),
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap();
    let r = cut(&plate, &tool);
    // 120 by 80, less two diamonds of diagonal 10 (area 50 each)
    assert_eq!(r.holes().len(), 2);
    assert!(rel(r.area(), 9500.0) < 1e-12, "{}", r.area());
}

#[test]
fn a_triangle_cut_with_a_corner_on_the_strips_edge_is_a_hole_pinched_to_it() {
    let w = 60.712_388_98 - 56.0;
    let strip = Region::new(
        ring(&[
            (0.0, -56.0),
            (0.0, -60.712_388_98),
            (100.0, -60.712_388_98),
            (100.0, -56.0),
        ]),
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap();
    let tool = Region::new(
        ring(&[
            (3.0, -57.356_194_49),
            (0.0, -58.356_194_49),
            (3.0, -59.356_194_49),
        ]),
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap();
    let r = cut(&strip, &tool);
    // the strip less the triangle of base 2 and height 3
    assert_eq!(r.holes().len(), 1);
    assert!(rel(r.area(), 100.0 * w - 3.0) < 1e-12, "{}", r.area());
}
