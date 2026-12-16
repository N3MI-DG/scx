// Written for solidcorex. Apache-2.0.
//! [`cylinder_extent`] (PF4754, the pin's `Query::cylinder_face`, solidcore #33023): a
//! cylindrical face's extent along its axis from its edges' exact curves.

use scx_bodyq::{BodyqError, BodyqRefusal, cylinder_extent, cylinder_face};
use scx_brep::Document;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The heights of `range` as `z` (the axis along `z` either way).
fn zs(axis_point: Point3, axis: Vec3, range: [Length; 2]) -> [f64; 2] {
    let [a, b] = range.map(|h| (axis_point + axis * h.mm()).z);
    [a.min(b), a.max(b)]
}

/// A 10 mm plate's round hole: its wall runs the plate's thickness, `z = 0` to `10`, read
/// off its rims; the wall is a bore (material away from the axis), the axis unit.
#[test]
fn a_plate_holes_wall_runs_the_plates_thickness() {
    let doc = Document::default();
    let plate = made::plate(
        &Frame::WORLD,
        [20.0, 20.0],
        mm(10.0),
        &[made::Hole {
            centre: [10.0, 10.0],
            radius: 2.0,
        }],
        &doc,
    )
    .unwrap();
    let wall = plate.faces.walls[1][0];
    let e = cylinder_extent(&plate.body, wall, doc.resolution().zone()).unwrap();
    assert_eq!(e.cylinder.radius.mm(), 2.0);
    assert!(!e.cylinder.material_toward_axis, "a hole's wall is a bore");
    assert!((e.cylinder.axis.length() - 1.0).abs() < 1e-15);
    let [lo, hi] = zs(e.cylinder.axis_point, e.cylinder.axis, e.range);
    assert!(lo.abs() <= 1e-12 && (hi - 10.0).abs() <= 1e-12, "{e:?}");
    // The cylinder is the one `cylinder_face` gives.
    let c = cylinder_face(&plate.body, wall).unwrap();
    assert_eq!(
        (c.axis_point, c.radius),
        (e.cylinder.axis_point, e.cylinder.radius)
    );
}

/// A solid cylinder's side: material toward the axis, the extent its height. Its caps are no
/// cylinder, and a tolerance not above zero is refused.
#[test]
fn a_cylinders_side_reads_its_height_and_its_caps_are_refused() {
    let doc = Document::default();
    let c = made::cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc).unwrap();
    let e = cylinder_extent(&c.body, c.faces.wall, mm(1e-5)).unwrap();
    assert!(e.cylinder.material_toward_axis);
    let [lo, hi] = zs(e.cylinder.axis_point, e.cylinder.axis, e.range);
    assert!(lo.abs() <= 1e-12 && (hi - 7.0).abs() <= 1e-12, "{e:?}");
    assert_eq!(
        cylinder_extent(&c.body, c.faces.top, mm(1e-5)),
        Err(BodyqError::Refused(BodyqRefusal::WrongSurface {
            face: c.faces.top
        }))
    );
    assert_eq!(
        cylinder_extent(&c.body, c.faces.wall, mm(0.0)),
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    );
}
