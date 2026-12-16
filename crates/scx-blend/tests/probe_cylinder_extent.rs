// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own cases of #31319 (solidcraft#31319's
//! Inspect Holes), the axial extent of a cylinder wall whose top rim is an ellipse. In the pin's
//! `a_wall_with_its_angle_in_v_and_an_elliptical_rim_reaches_its_peak` a radius-100 wall, bottom
//! at z = 0, has the top rim `p(t) = (100 cos t, 100 sin t, 200 - 20 sin t)` that reaches z = 220
//! at `t = 3 pi / 2`: read as a 3-arc rational NURBS rim (the peak strictly inside the third arc)
//! and as a `Curve::Ellipse` rim, the wall is 0 to 220 high. Here the wall is the side of a
//! cylinder of radius 100 cut by the plane `z = 200 - 0.2 y`, whose rim is exactly that ellipse;
//! the NURBS-rim form cannot be reached by a made body (a cut's rim is an ellipse).
//!
//! The pin's other cases: the wall with its angle in `v` (scx's cylinder has one
//! parameterisation, the angle in `u`; a record with the angle in `v` is read into it at import:
//! `cylinder_angle_in_v` is not needed), the split-rim wall (two half circles, a hand-made
//! record) and the capped boundary extent (4000 Bezier arches, a hand-made record) are not
//! ported: no made body has them (a test gap, coord/test-gaps.md).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::cylinder_extent;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::sc::{cut, cylinder, frame, mm, with_cx};

/// Pin `a_wall_with_its_angle_in_v_and_an_elliptical_rim_reaches_its_peak` (#31319), the
/// `Curve::Ellipse` rim: the wall's extent along its axis is 0 to 220 to 1e-9.
#[test]
fn a_wall_with_an_elliptical_rim_reaches_its_peak() {
    let side = cylinder([0.0; 3], [0.0, 0.0, 1.0], 100.0, 250.0);
    // the half space above the plane z = 200 - 0.2 y, as a block standing on it
    let len = (0.2f64 * 0.2 + 1.0).sqrt();
    let n = Vec3::new(0.0, 0.2 / len, 1.0 / len);
    let f = frame([-300.0, -300.0, 260.0], [n.x, n.y, n.z], [1.0, 0.0, 0.0]);
    let above = with_cx(|cx| {
        scx_make::block(&f, [mm(600.0), mm(800.0), mm(300.0)], cx)
            .unwrap()
            .body
    });
    let body = cut(&side, &above);
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), 1, "one wall");
    let e = cylinder_extent(&body, walls[0], mm(1e-9)).unwrap_or_else(|e| panic!("{e:?}"));
    let z = |h: scx_num::units::Length| (e.cylinder.axis_point + e.cylinder.axis * h.mm()).z;
    let (a, b) = (z(e.range[0]), z(e.range[1]));
    let (lo, hi) = (a.min(b), a.max(b));
    assert!(
        lo.abs() < 1e-9 && (hi - 220.0).abs() < 1e-9,
        "{lo} {hi}: {e:?}"
    );
}
