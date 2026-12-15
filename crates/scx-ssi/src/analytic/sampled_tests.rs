// Written for solidcorex. Apache-2.0.
//! A screw sweep of a cubic profile cut by a cylinder on its axis ([`super::screw_cylinder_under`],
//! row PF4280): the profile runs from `(5, 0, 0)` to `(6, 0, 0.5)` bowed off the chord, screwed
//! about `z` at pitch 2 through two turns, and the cylinder of radius 5.5 stands on `z`. The
//! profile crosses the radius once, so the wall meets the cylinder along one helix of radius
//! 5.5 through both turns. The certified form reads only straight spans; the sampled arm finds
//! the crossing by samples.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Procedural, Screw, Surface, Sweep};

use super::{Intersection, screw_cylinder_under};

const RADIUS: f64 = 5.5;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn within() -> Length {
    res().approx()
}

/// The bowed cubic flank screwed about `z` at pitch 2 through two turns, and its extent.
fn flank() -> (Procedural, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let cubic = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [5.0, 0.0, 0.0],
            [5.3, 0.0, 0.25],
            [5.7, 0.0, 0.3],
            [6.0, 0.0, 0.5],
        ],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(cubic.into()), range, m).unwrap();
    (
        Procedural::new(sweep).unwrap(),
        Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap(),
    )
}

/// The cylinder of radius 5.5 on `z`, from height -1 to 9.
fn cylinder() -> (Surface, Extent2d) {
    let f = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap();
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, TAU * RADIUS, 10.0).unwrap(),
    )
}

/// Under Sample the sampled arm answers one helix on the cylinder through both turns, its
/// mark the site's; under Prove the certified form has no answer for a cubic profile and no
/// mark is made (the caller traces the net).
#[test]
fn a_cubic_flank_meets_a_coaxial_cylinder_by_sampled_rows_under_sample_only() {
    let (wall, we) = flank();
    let (c, ce) = cylinder();
    let mut mark = None;
    let proved = screw_cylinder_under(Proofs::Prove, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert!(proved.is_none(), "{proved:?}");
    assert!(mark.is_none());
    let sampled = screw_cylinder_under(Proofs::Sample, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert_eq!(
        mark.map(|m| m.site().owed()),
        Some(Owed::ScrewCylinderSampled)
    );
    let Some(Intersection::Pieces { curves, .. }) = sampled else {
        panic!("{sampled:?}");
    };
    assert_eq!(curves.len(), 1);
    let c = &curves[0];
    let mut lowest = f64::INFINITY;
    let mut highest = f64::NEG_INFINITY;
    for i in 0..=64 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0);
        let rho = scx_num::fmath::hypot(p.x, p.y);
        assert!((rho - RADIUS).abs() < 1e-6, "{rho}");
        lowest = lowest.min(p.z);
        highest = highest.max(p.z);
    }
    // Two turns at pitch 2: the helix rises 4.
    assert!((highest - lowest - 4.0).abs() < 1e-6, "{lowest} {highest}");
    // The curve is the net's own row: its given pcurve on the net maps onto it.
    let on_net = c.pcurves[0].as_ref().expect("the net's row is given");
    for i in 0..=64 {
        let t = c.span.min() + c.span.length() * f64::from(i) / 64.0;
        let [u, v] = on_net.curve.point(t, Approach::Above).unwrap();
        let q = Point3::from_array(wall.net().point([u, v], [Approach::Above; 2]).unwrap());
        assert!((q - c.curve.point(t)).length() < 1e-9, "{t}");
    }
}
