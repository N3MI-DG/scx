// Written for solidcorex. Apache-2.0.
//! A straight rim of an extrusion runs along its loop as the region runs it, counter-clockwise
//! round the outer loop, as the pin's does (PF4602, SolidCraft sc-911 [139]; PF4826). scx
//! made every straight edge from its lower vertex id to its higher, which turned the line
//! that closes a loop (its end is the loop's first vertex) against its segment: a shelled
//! cap's bottom line reopened as the other way round, and a saved offset of it flipped its
//! source's side. The pin orients the region before it sweeps (`build::extrusion_plans`), so a
//! profile drawn clockwise has its rims counter-clockwise too: a pin probe of
//! `kernel::extrude` on this section either way round gives the bottom rims
//! (-12, 0) -> (12, 0) -> (20, 18) -> (-20, 18) -> (-12, 0).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Document, EdgeShape};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The SolidCraft case's section, lines only: the drawn order of its polyline
/// (20, 18) -> (12, 0) -> (-12, 0) -> (-20, 18), closed by a line over the top where the case
/// has a three-point arc.
const CORNERS: [[f64; 2]; 4] = [[20.0, 18.0], [12.0, 0.0], [-12.0, 0.0], [-20.0, 18.0]];

fn lines(corners: &[[f64; 2]]) -> Vec<Segment> {
    corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(Point2::from(a), Point2::from(b)))
        .collect()
}

/// Each segment's rim at both heights is a line edge along the loop as the region runs it:
/// from the segment's start to its end as drawn counter-clockwise, from its end to its start
/// as drawn clockwise.
#[test]
fn a_straight_rim_runs_along_the_region_loop() {
    let d = Document::default();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut other_way = CORNERS;
    other_way.reverse();
    // As drawn the section runs clockwise; the other way round, counter-clockwise.
    for (way, corners, clockwise) in [
        ("as drawn", CORNERS, true),
        ("the other way round", other_way, false),
    ] {
        let given = lines(&corners);
        let r = Region::new(given.clone(), vec![], d.resolution()).unwrap();
        let m = extrude(
            &r,
            &frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
            &mut PlainCx::new().cx(&d),
        )
        .unwrap();
        let mut rims = 0;
        for z in [0.0, 30.0] {
            for s in &given {
                let (a, b) = if clockwise {
                    (s.end(), s.start())
                } else {
                    (s.start(), s.end())
                };
                let lift = |p: Point2| Point3::new(p.x, p.y, z);
                let (pa, pb) = (lift(a), lift(b));
                let e = m
                    .body
                    .edges()
                    .find(|e| {
                        let [p, q] = [e.start().point(), e.end().point()];
                        (p.distance(pa) < 1e-9 && q.distance(pb) < 1e-9)
                            || (p.distance(pb) < 1e-9 && q.distance(pa) < 1e-9)
                    })
                    .unwrap_or_else(|| panic!("{way}: no rim {a:?} -> {b:?} at {z}"));
                assert!(
                    matches!(
                        e.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    ),
                    "{way}"
                );
                assert!(
                    e.start().point().distance(pa) < 1e-9,
                    "{way}: the rim {a:?} -> {b:?} at {z} runs from {:?}",
                    e.start().point()
                );
                rims += 1;
            }
        }
        assert_eq!(rims, 8, "{way}");
    }
}
