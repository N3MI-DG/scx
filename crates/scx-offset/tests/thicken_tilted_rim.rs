// Written for solidcorex. Apache-2.0.
//! An open bent sheet whose end is cut by a tilted plane, thickened toward its bend's axis by
//! the bend's radius or more (row `PF5880`): `crate::thicken_open_bend`'s floor, quarter
//! bend of radius 2 about the line x = 0, z = 2 and wall, run over y in [-8, 0] and trimmed by
//! the plane y = -4 + k (x - z), the side toward y = 0 kept. The bend's rim on that plane is an
//! ellipse whose normals sweep no plane, so its wall is ruled; the bend's offset collapses and
//! that wall closes on the apex where the floor's and the wall's offsets meet the walls of
//! their own rims, the cone over the rim to the apex (the pin's `build_side_wall_to_apex`).
//!
//! Under the radius (no collapse) the bend's rim wall is ruled between the rim and its image,
//! the rim moved square to the axis at its own height, so each ruling keeps the rim's `y`.
//!
//! Held to the closed form: past the radius the solid's section in xz (as for the uncut sheet) has area
//! `24 t - t^2 - 4 + pi`, and over each point its depth runs from y = 0 down to the cut side,
//! `y = -4 + k h` with `h` linear on each wall's piece of the section: `x` under the floor's
//! rim wall, `2 - z` under the wall's, and along each ruling of the cone from `2 - t` at the
//! apex `(2 - t, t)` to `2 (sin a + cos a - 1)` at the rim point `(2 sin a, 2 - 2 cos a)`. So
//! the volume is `4 area - k G`, `G` the integral of `h` over the section.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{Tool, trim_by};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Plane, Surface};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The bent sheet over y in [-8, 0], trimmed by y = -4 + k (x - z), the y = 0 side kept.
fn cut(k: f64) -> Brep {
    let floor = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let floor = on_box(&Surface::Plane(floor), -10.0, -8.0, 0.0, 0.0);
    let c = Cylinder::new(
        frame([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let bend = on_box(&Surface::Cylinder(c), 0.0, -8.0, PI, 0.0);
    let wall = Plane::new(frame([2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
    let wall = on_box(&Surface::Plane(wall), -8.0, 2.0, 0.0, 12.0);
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    let sheet = with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, -4.0, 0.0],
        [k, -1.0, -k],
        [1.0, 0.0, 1.0],
    )));
    let keep = [Point3::new(-5.0, -0.5, 0.0)];
    with_cx(|cx| trim_by(&sheet, Tool::Surface(&plane), &keep, cx))
        .unwrap()
        .body
}

/// The integral over the polygon `p` (xz) of the linear `h`: each fan triangle's area times
/// `h` at its centroid.
fn moment(p: &[[f64; 2]], h: impl Fn([f64; 2]) -> f64) -> f64 {
    let Some((&o, rest)) = p.split_first() else {
        return 0.0;
    };
    rest.iter()
        .zip(rest.iter().skip(1))
        .map(|(&a, &b)| {
            let area = 0.5 * ((a[0] - o[0]) * (b[1] - o[1]) - (b[0] - o[0]) * (a[1] - o[1]));
            area.abs() * h([(o[0] + a[0] + b[0]) / 3.0, (o[1] + a[1] + b[1]) / 3.0])
        })
        .sum()
}

/// The volume of the sheet cut at `k` thickened by `t` (module docs). Under the radius: the
/// two strips `t` wide (`h` = `x` and `2 - z`, `-50 t` each) and the quarter ring between the
/// radii `2 - t` and 2, whose rulings keep the rim's `h`: `(4 - (2 - t)^2) (2 - pi / 2)`.
/// Past it: The floor's rim
/// wall stands over the quadrilateral from the floor's end to the apex, the wall's over the
/// one from the wall's end to the apex, and the cone over the rest: over the rulings at the
/// rim angle `a`, area `2 + d (sin a + cos a)` per radian (`d = t - 2`) and mean `h` a third
/// of the apex's plus two thirds of the rim's; integrated in closed form,
/// `(16 - 4 pi + d pi - 4 d - 2 d^2) / 3`.
fn closed(k: f64, t: f64) -> f64 {
    if t < 2.0 {
        let ring = 4.0 - (2.0 - t) * (2.0 - t);
        let area = 20.0 * t + PI / 4.0 * ring;
        return 4.0 * area - k * (-100.0 * t + ring * (2.0 - PI / 2.0));
    }
    let d = t - 2.0;
    let area = 24.0 * t - t * t - 4.0 + PI;
    let floor = moment(&[[-10.0, 0.0], [0.0, 0.0], [-d, t], [-10.0, t]], |p| p[0]);
    let wall = moment(&[[2.0, 2.0], [2.0, 12.0], [-d, 12.0], [-d, t]], |p| {
        2.0 - p[1]
    });
    let cone = (16.0 - 4.0 * PI + d * PI - 4.0 * d - 2.0 * d * d) / 3.0;
    4.0 * area - k * (floor + wall + cone)
}

/// `pin` the pin's volume (6b3886e7c2, every upstream fix on) and how near the closed form it is.
fn held(k: f64, t: f64, (pin, pin_rel): (f64, f64)) {
    let sheet = cut(k);
    // a point inside the bend's corner, on the bend's axis's side of the sheet
    let how = Thicken::Toward {
        point: Point3::new(1.0, -4.0, 6.0),
        thickness: Length::from_mm(t),
    };
    let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("k {k} by {t}: {e:?}"))
        .body;
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let truth = closed(k, t);
    assert!(
        (v - truth).abs() <= 1e-8 * truth,
        "k {k} by {t}: {v} != {truth}"
    );
    assert!(
        (pin - truth).abs() <= pin_rel * truth,
        "pin {pin} != {truth}"
    );
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "k {k} by {t}: {report:?}");
    // the sheet's three faces, the floor's and the wall's offsets (and the bend's, under the
    // radius), the flat end's wall, the cut end's three (the floor's and the wall's rim planes
    // and the bend's ruled wall, a cone to the apex past the radius) and two end walls
    let faces = if t < 2.0 { 12 } else { 11 };
    assert_eq!(made.faces().count(), faces, "k {k} by {t}");
}

#[test]
fn a_tilted_cut_bend_thickened_under_its_radius_rules_its_rim_wall() {
    // the pin's ruled wall misses the closed form by 1.1e-9 of the volume
    held(0.125, 1.0, (101.763_826_691_591, 2e-9));
    held(-0.125, 1.0, (77.085_729_229_948, 2e-9));
}

#[test]
fn a_tilted_cut_bend_thickened_by_its_radius_closes_its_rim_on_the_axis() {
    held(0.125, 2.0, (197.423_302_723_291, 1e-10));
    held(-0.125, 2.0, (147.709_438_505_428, 1e-10));
}

#[test]
fn a_tilted_cut_bend_thickened_past_its_radius_closes_its_rim_behind_the_bend() {
    held(0.125, 3.0, (285.917_403_029_390, 1e-10));
    held(-0.125, 3.0, (211.215_338_199_327, 1e-10));
}
