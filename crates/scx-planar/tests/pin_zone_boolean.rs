// Written for solidcorex. Apache-2.0.
//! The pin's planar boolean at its own zone (PF4662): solidcore's `planar_regions_boolean`
//! reads its operands at the call's tolerance and builds and combines them in a kernel at its
//! fixed zone, 1e-5 ([`Resolution::DEFAULT`]), so a caller's coarser tolerance never decides
//! a meet. SolidCraft sc-911 G10 [173], `the_acceptance_stiffened_panel_pairs_its_drafted_walls_
//! and_reports_its_lofts`: two drafted walls' footprints whose overlap is a strip 0.0748 wide.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, Segment, boolean_chorded};

/// The region of the closed polygon `pts` at the pin's zone.
fn polygon(pts: &[(f64, f64)]) -> Region {
    let p = |i: usize| Point2::new(pts[i % pts.len()].0, pts[i % pts.len()].1);
    let segs = (0..pts.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    Region::new(segs, vec![], Resolution::DEFAULT).unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The one region of `a ∩ b` at the pin's zone.
fn common(a: &Region, b: &Region) -> Region {
    let pieces = boolean_chorded(
        &[a],
        &[b],
        RegionOp::Intersect,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(pieces.len(), 1);
    pieces.into_iter().next().unwrap().region
}

/// The strip's corner lies on the wall's bottom edge (4e-14 off) and its slanted bottom edge
/// leaves that line at slope 0.0026, so it runs within 1e-4 (SolidCraft's tolerance there) of
/// it for 0.038 mm: at 1e-4 the middle of that stretch, 9.7e-5 off the line, is on the
/// boundary and the boolean was undecided. At the pin's zone the stretch is inside. Truth
/// (and the pin): the quadrilateral the strip's sides cut from x = 250 to its right side,
/// 10.899052055079665.
#[test]
fn a_strip_whose_corner_lies_on_a_walls_edge_at_a_shallow_angle_meets_it_at_the_pins_zone() {
    let wall = polygon(&[
        (250.0, 297.1047623084753),
        (250.0, 151.42144223529246),
        (397.10476230847524, 151.42144223529243),
        (397.1047623084753, 178.800752968996),
        (278.800752968996, 297.10476230847524),
    ]);
    let strip = polygon(&[
        (240.0498756211209, 151.44762815686158),
        (250.07481343168132, 151.4214422352925),
        (250.07481343168132, 297.1047623084753),
        (240.0498756211209, 297.06984153898344),
    ]);
    let r = common(&wall, &strip);
    assert_eq!(r.outer().segments().len(), 4);
    assert!(
        rel(r.area(), 10.899_052_055_079_665) < 1e-12,
        "{}",
        r.area()
    );
}

/// The same pair at the walls' other end, mirrored: the strip's top corner lies on the
/// triangle's top edge and its slanted top edge leaves it at slope 0.0026 (the middle of the
/// stretch inside, 9.7e-5 off the edge, was on the boundary at 1e-4). Truth (and the pin):
/// 8.062913027064496.
#[test]
fn a_strip_whose_corner_lies_on_a_triangles_top_edge_meets_it_at_the_pins_zone() {
    let wall = polygon(&[
        (250.0, 148.5785577647075),
        (250.0, 40.77680279411549),
        (393.7356732941227, 148.57855776470754),
    ]);
    let strip = polygon(&[
        (240.0498756211209, 33.309535196077036),
        (250.07481343168126, 40.77680279411555),
        (250.07481343168132, 148.5785577647075),
        (240.0498756211209, 148.55237184313833),
    ]);
    let r = common(&wall, &strip);
    assert!(rel(r.area(), 8.062_913_027_064_496) < 1e-12, "{}", r.area());
}
