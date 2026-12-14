// Written for solidcorex. Apache-2.0.
//! A dome whose seam a cylinder's section grazes (row `PF3450`): the unit NURBS ball mapped to
//! the weld-tack ellipsoid, cut by a cylinder along its long axis whose wall passes a hair
//! (1e-9 mm) outside the seam's plane. The section touches the seam within the resolution, so
//! the vertex merged there records an accuracy and the uses ending at it are made to end at
//! one uv (PF801). The section's pcurve ended on the seam with a stub of a span (a few 1e-8
//! long) behind its end, and its end control point moved alone across a span of 1e-10 bent
//! the trim there to a mapped radius of a few 1e-7 mm: the union and the cut built but were
//! not Full clean (`TrimShape` `Sharp`). The move now falls off over the last two spans.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The tack's ellipsoid: half-length 5 along x, radius 10/2.25 across, its seam's plane
/// turned 45 degrees about x; `sign` flips the long axis (and the seam's side).
fn dome(sign: f64) -> (Brep, [Vec3; 3], Point3) {
    let doc = Document::default();
    let (l, r) = (10.0, 10.0 / 2.25);
    let h = 0.5_f64.sqrt();
    let axes = [
        Vec3::new(sign * l / 2.0, 0.0, 0.0),
        Vec3::new(0.0, -h * r, h * r),
        Vec3::new(0.0, sign * h * r, sign * h * r),
    ];
    let c = Point3::new(45.0, -4.0, 0.0);
    let unit = made::sphere(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let mut d = unit.edit();
    d.transform(&Affine::from_axes(axes[0], axes[1], axes[2], c), &doc)
        .unwrap();
    (d.finish(&doc).unwrap().0, axes, c)
}

/// The cylinder along the dome's long axis, radius a quarter of its cross radius, its axis at
/// `z0` of the way along the dome's third axis and its wall 1e-9 mm past the seam's plane.
fn grazing(axes: &[Vec3; 3], c: Point3, z0: f64) -> Brep {
    let r = axes[1].length();
    let rho = 0.25 * r;
    let y0 = (rho + 1e-9) / r;
    let axis = axes[0] * (1.0 / axes[0].length());
    let through = c + axes[1] * y0 + axes[2] * z0;
    let h = 200.0;
    let x = Vec3::new(0.0, 1.0, 0.0).cross(axis);
    made::cylinder(
        &Frame::new(through - axis * (h / 2.0), axis, x * (1.0 / x.length())).unwrap(),
        Length::from_mm(rho),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Each of union, cut and common builds Full clean, and the cut and the common share the
/// dome's volume.
fn builds_clean(sign: f64, z0: f64) {
    let (d, axes, c) = dome(sign);
    let cyl = grazing(&axes, c, z0);
    let doc = Document::default();
    let s = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let [_, cut, common] =
        [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect].map(|op| {
            let body = boolean(&d, &cyl, op, &mut cx)
                .unwrap_or_else(|e| panic!("{op:?}: {e}"))
                .body;
            let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{op:?}: {:?} {:?}",
                found.list,
                found.undecided
            );
            volume(&body)
        });
    let whole = volume(&d);
    let shared = cut + common;
    assert!(
        (shared - whole).abs() <= 1e-9 * whole,
        "{shared} against {whole}"
    );
}

#[test]
fn a_cylinder_grazing_the_seam_of_a_dome_builds_clean() {
    builds_clean(1.0, 0.6);
}

#[test]
fn a_cylinder_grazing_the_seam_of_a_flipped_dome_builds_clean() {
    builds_clean(-1.0, 0.95);
}
