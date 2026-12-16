// Written for solidcorex. Apache-2.0.
//! PF4754: a counterbored hole's narrow wall read from the result's exact rims
//! ([`scx_bodyq::cylinder_extent`]), SolidCraft's `tapped_wall_extent_ignores_reference_triangles`
//! (solidcore #33023): the pin reads the wall from its exact boundary, not the display mesh.

use scx_bodyq::cylinder_extent;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// A plate on `z = 0..10` with a radius-2 hole about `(10, 10)` and a radius-4 counterbore
/// over `z = 7..10`: the narrow wall runs `z = 0..7`, 3 to 10 below the entry at `z = 10`.
#[test]
fn a_counterbored_holes_narrow_wall_runs_below_the_counterbore() {
    let doc = Document::default();
    let mm = Length::from_mm;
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
    .unwrap()
    .body;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let bore = made::cylinder(
        &Frame::new(Point3::new(10.0, 10.0, 7.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        mm(4.0),
        mm(4.0),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&plate, &bore, BooleanOp::Subtract, &mut cx).unwrap();
    let body: &Brep = &done.body;
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.0).abs() <= 1e-9))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), 1, "one narrow wall");
    let e = cylinder_extent(body, walls[0], doc.resolution().zone()).unwrap();
    assert!(!e.cylinder.material_toward_axis, "the wall is a bore");
    let entry = Point3::new(10.0, 10.0, 10.0);
    let inward = -z;
    // Depths below the entry, as SolidCraft's tapped wall reads them.
    let [a, b] = e
        .range
        .map(|h| (e.cylinder.axis_point + e.cylinder.axis * h.mm() - entry).dot(inward));
    let (lo, hi) = (a.min(b), a.max(b));
    assert!(
        (lo - 3.0).abs() <= 1e-12 && (hi - 10.0).abs() <= 1e-12,
        "{lo} {hi}: {e:?}"
    );
}
