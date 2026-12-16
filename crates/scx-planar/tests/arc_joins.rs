// Written for solidcorex. Apache-2.0.
//! Where a boolean's answer runs from one arc onto another of the same circle, at a vertex no
//! other edge of the answer meets, the two are one arc, whatever operand segments they were
//! cut from: a user sees one arc there (Brett 12-16, PF4958). The pin keeps a vertex between
//! two segments' curves (its brep join, `vertex::is_topological_vertex`, joins edges other
//! than lines only at one parameter of one curve, and each operand arc holds its own curve):
//! docs/12 bug:planar-boolean-keeps-a-vertex-between-arcs-of-one-circle. Each case notes the
//! pin's `planar_regions_boolean` answer on the same operands (pin a10f65bfd5). SolidCraft
//! sc-911 [131] (a round notch over the junction of two flat panels) gets its arc's end at the
//! junction's cut from the cut, which the flat's DXF splits its outline at.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, RegionPiece, Segment, Sense, boolean, boolean_with_sources};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p(a.0, a.1), p(b.0, b.1))
}

fn arc(c: (f64, f64), a: (f64, f64), b: (f64, f64), sense: Sense) -> Segment {
    Segment::arc(p(c.0, c.1), p(a.0, a.1), p(b.0, b.1), sense)
}

fn region(segs: Vec<Segment>) -> Region {
    Region::new(segs, vec![], Resolution::DEFAULT).unwrap()
}

/// The union by [`boolean`] and by [`boolean_with_sources`], which must agree on the outline.
fn unions(a: &Region, b: &Region) -> [Vec<RegionPiece>; 2] {
    let res = Resolution::DEFAULT;
    [
        boolean(
            &[a],
            &[b],
            RegionOp::Union,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap(),
        boolean_with_sources(
            &[a],
            &[b],
            RegionOp::Union,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap(),
    ]
}

/// The arcs of the one region's outer loop, as (start, end).
fn arcs(pieces: &[RegionPiece]) -> Vec<(Point2, Point2)> {
    assert_eq!(pieces.len(), 1, "one region");
    pieces[0]
        .region
        .outer()
        .segments()
        .iter()
        .filter_map(|s| match *s {
            Segment::Arc { start, end, .. } => Some((start, end)),
            _ => None,
        })
        .collect()
}

fn near(a: Point2, b: Point2) -> bool {
    let (dx, dy) = (a.x - b.x, a.y - b.y);
    dx * dx + dy * dy < 1e-18
}

/// Two panels side by side along x = 50, each with a quarter of a round notch (centre
/// (50, -20), r 5) cut from its far corner: their union is the 20 x 20 plate less the half
/// disc, its outline one half circle from (45, -20) to (55, -20), and the two lines along the
/// top one line: 6 segments. Nothing of the answer ends at (50, -15), where the two quarter
/// arcs meet (the panels' shared side is inside). Pin: 7 segments, the two arcs apart.
#[test]
fn a_notch_split_between_two_operands_is_one_arc() {
    let left = region(vec![
        line((50.0, 0.0), (40.0, 0.0)),
        line((40.0, 0.0), (40.0, -20.0)),
        line((40.0, -20.0), (45.0, -20.0)),
        arc((50.0, -20.0), (45.0, -20.0), (50.0, -15.0), Sense::Reversed),
        line((50.0, -15.0), (50.0, 0.0)),
    ]);
    let right = region(vec![
        line((50.0, 0.0), (50.0, -15.0)),
        arc((50.0, -20.0), (50.0, -15.0), (55.0, -20.0), Sense::Reversed),
        line((55.0, -20.0), (60.0, -20.0)),
        line((60.0, -20.0), (60.0, 0.0)),
        line((60.0, 0.0), (50.0, 0.0)),
    ]);
    for got in unions(&left, &right) {
        let outer = got[0].region.outer().segments();
        assert_eq!(outer.len(), 6, "{outer:?}");
        let a = arcs(&got);
        assert_eq!(a.len(), 1, "{a:?}");
        let (l, r) = (p(45.0, -20.0), p(55.0, -20.0));
        assert!(
            (near(a[0].0, l) && near(a[0].1, r)) || (near(a[0].0, r) && near(a[0].1, l)),
            "{a:?}"
        );
        let area = got[0].region.area();
        assert!((area - (400.0 - 12.5 * PI)).abs() < 1e-9, "{area}");
    }
}

/// The same with the half disc added below the plate (a bump): the arcs run the other way and
/// are one arc through (50, -25). Pin: two arcs.
#[test]
fn a_bump_split_between_two_operands_is_one_arc() {
    let left = region(vec![
        line((50.0, 0.0), (40.0, 0.0)),
        line((40.0, 0.0), (40.0, -20.0)),
        line((40.0, -20.0), (45.0, -20.0)),
        arc((50.0, -20.0), (45.0, -20.0), (50.0, -25.0), Sense::Forward),
        line((50.0, -25.0), (50.0, 0.0)),
    ]);
    let right = region(vec![
        line((50.0, 0.0), (50.0, -25.0)),
        arc((50.0, -20.0), (50.0, -25.0), (55.0, -20.0), Sense::Forward),
        line((55.0, -20.0), (60.0, -20.0)),
        line((60.0, -20.0), (60.0, 0.0)),
        line((60.0, 0.0), (50.0, 0.0)),
    ]);
    for got in unions(&left, &right) {
        let a = arcs(&got);
        assert_eq!(a.len(), 1, "{a:?}");
        assert_eq!(got[0].region.outer().segments().len(), 6);
        let area = got[0].region.area();
        assert!((area - (400.0 + 12.5 * PI)).abs() < 1e-9, "{area}");
    }
}

/// One operand arc cut where the other's edges cross it, those crossings then inside the
/// answer: its pieces are one curve again (the pin joins them, at one parameter of one curve).
/// Pin: one arc, 6 segments.
#[test]
fn pieces_of_one_operand_arc_join_again() {
    let half_disc = region(vec![
        arc((50.0, 0.0), (50.0, -5.0), (50.0, 5.0), Sense::Forward),
        line((50.0, 5.0), (50.0, -5.0)),
    ]);
    let bar = region(vec![
        line((45.0, -2.0), (51.0, -2.0)),
        line((51.0, -2.0), (51.0, 2.0)),
        line((51.0, 2.0), (45.0, 2.0)),
        line((45.0, 2.0), (45.0, -2.0)),
    ]);
    for got in unions(&half_disc, &bar) {
        let a = arcs(&got);
        assert_eq!(a.len(), 1, "{a:?}");
        assert!(
            near(a[0].0, p(50.0, -5.0)) && near(a[0].1, p(50.0, 5.0)),
            "{a:?}"
        );
        assert_eq!(got[0].region.outer().segments().len(), 6);
    }
}

/// A disc and the half disc on its circle: the answer is the disc, one whole circle (pin: two
/// arcs of a half turn each, the half the second operand also bounds held apart).
#[test]
fn a_disc_with_a_half_disc_on_its_circle_is_one_circle() {
    let disc = region(vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)]);
    let half = region(vec![
        arc((0.0, 0.0), (5.0, 0.0), (-5.0, 0.0), Sense::Forward),
        line((-5.0, 0.0), (5.0, 0.0)),
    ]);
    for got in unions(&disc, &half) {
        let outer = got[0].region.outer().segments();
        assert!(
            matches!(outer, [Segment::Circle { radius, .. }] if (radius - 5.0).abs() < 1e-12),
            "{outer:?}"
        );
        let area = got[0].region.area();
        assert!((area - 25.0 * PI).abs() < 1e-9, "{area}");
    }
}
