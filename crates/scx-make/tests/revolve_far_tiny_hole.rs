// Written for solidcorex. Apache-2.0.
//! The pin's `issue_31749_revolve_tiny_hole_far_from_origin` (#31951): a full turn of a right
//! triangle or a rectangle whose axis side sits a tiny `r` (0.1 to 1 micrometre) off the
//! axis, so the solid has a hole of that radius, placed at the origin and far from it, is one
//! valid solid of the Pappus volume `2 pi (r + centroid) area`. The pin's polygon area summed
//! cross products about the world origin and lost such a profile's sign far from it; scx's
//! `polygon_area` now sums about the polygon's first point as the pin's fix does.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::TAU;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_make::{Turn, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn region(points: &[[f64; 2]]) -> Region {
    let n = points.len();
    let segments: Vec<Segment> = (0..n)
        .map(|i| Segment::line(Point2::from(points[i]), Point2::from(points[(i + 1) % n])))
        .collect();
    Region::new(segments, vec![], Document::default().resolution()).unwrap()
}

/// A placement: its origin, the profile's radial direction, the axis, the radii off the axis.
type Placement = ([f64; 3], [f64; 3], [f64; 3], &'static [f64]);

#[test]
fn a_tiny_revolved_hole_far_from_the_origin_is_one_solid_of_its_volume() {
    let (zero, mid, far) = (
        [0.0, 0.0, 0.0],
        [50_000.0, 50_000.0, 0.0],
        [100_000.0, -200_000.0, 50_000.0],
    );
    let placements: [Placement; 4] = [
        (zero, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], &[0.0002]),
        (
            mid,
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            &[0.00015, 0.0002, 0.0003, 0.0005, 0.001],
        ),
        (
            far,
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            &[0.00015, 0.0002, 0.0003, 0.0005, 0.001],
        ),
        (
            far,
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            &[0.0001, 0.0002, 0.0003],
        ),
    ];
    // (name, the profile with its axis side on the axis, its area, its centroid's radius)
    let profiles: [(&str, &[[f64; 2]], f64, f64); 2] = [
        (
            "triangle",
            &[[0.0, 0.0], [15.0, 0.0], [0.0, 20.0]],
            150.0,
            5.0,
        ),
        (
            "rectangle",
            &[[0.0, 0.0], [15.0, 0.0], [15.0, 20.0], [0.0, 20.0]],
            300.0,
            7.5,
        ),
    ];
    let doc = Document::default();
    for (name, points, area, centroid) in profiles {
        for (o, x, axis, radii) in placements {
            let (x, axis) = (Vec3::from(x), Vec3::from(axis));
            let frame = Frame::new(Point3::from(o), x.cross(axis), x).unwrap();
            for &r in radii {
                let moved: Vec<[f64; 2]> = points.iter().map(|&[u, v]| [u + r, v]).collect();
                let tag = format!("{name} at {o:?} along {axis:?}, r {r}");
                let body = revolve(
                    &region(&moved),
                    &frame,
                    Turn::Full,
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
                .body;
                let (settings, stop) = (Settings::new(), Stop::new());
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{tag}: {:?}", found.list);
                assert!(found.undecided.is_empty(), "{tag}: {:?}", found.undecided);
                assert_eq!(found.class, scx_check::Class::Solid, "{tag}");
                let spec =
                    MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::from(o));
                let vol = mass(
                    &body,
                    &spec,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .volume;
                let want = TAU * (r + centroid) * area;
                assert!((vol - want).abs() <= 1e-9 * want, "{tag}: {vol} != {want}");
            }
        }
    }
}
