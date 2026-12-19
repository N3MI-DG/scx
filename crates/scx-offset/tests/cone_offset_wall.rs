// Written for solidcorex. Apache-2.0.
//! Row PF5784's minimal case: a cone's offset about its own axis is a cone. A frustum about z
//! (radius 10 at z 0, 4 at z 6: half-angle 45 degrees) shelled 1 inward keeps its wall a Cone
//! of the same half-angle: the line `rho = 10 - z` moved 1 along its normal,
//! `rho = 10 - sqrt 2 - z`, between the floor and roof moved 1 in (z 1 and 5).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_4, PI, SQRT_2};

use scx_brep::Brep;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Cone, Surface};

use crate::sc_b11::{at, shelled, solid_shells, sound, vol, with_cx};

fn frustum(r0: f64, r1: f64, h: f64) -> Brep {
    with_cx(|cx| {
        scx_make::cone(
            &at([0.0; 3]),
            [Length::from_mm(r0), Length::from_mm(r1)],
            Length::from_mm(h),
            cx,
        )
        .unwrap()
        .body
    })
}

/// The frustum's volume, `pi h (R^2 + R r + r^2) / 3`.
fn frustum_volume(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
}

fn cones(b: &Brep) -> Vec<Cone> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Cone(c) => Some(*c),
            _ => None,
        })
        .collect()
}

#[test]
fn a_frustum_shelled_keeps_its_wall_a_cone() {
    let b = frustum(10.0, 4.0, 6.0);
    let s = shelled(&b, &[], 1.0).unwrap();
    sound("closed shell", &s);
    assert_eq!(solid_shells(&s), 2, "the skin and the cavity");
    let (r0, r1) = (9.0 - SQRT_2, 5.0 - SQRT_2);
    let want = frustum_volume(10.0, 4.0, 6.0) - frustum_volume(r0, r1, 4.0);
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} against {want}",
        vol(&s)
    );
    let walls = cones(&s);
    assert_eq!(
        walls.len(),
        2,
        "the skin's wall and the cavity's: {walls:?}"
    );
    let inner: Vec<&Cone> = walls
        .iter()
        .filter(|c| {
            [[r0, 1.0], [r1, 5.0]]
                .iter()
                .all(|&[rho, z]| c.closest(Point3::new(rho, 0.0, z)).distance() < 1e-12)
        })
        .collect();
    assert_eq!(inner.len(), 1, "the cavity's wall: {walls:?}");
    assert!(
        (inner[0].half_angle().abs() - FRAC_PI_4).abs() < 1e-14,
        "{:?}",
        inner[0]
    );
    assert!(
        s.faces().all(|f| !matches!(f.surface(), Surface::Nurbs(_))),
        "nothing free-form"
    );
}
