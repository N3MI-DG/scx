// Written for solidcorex. Apache-2.0.
//! The pin's #35763 (solidcore#3774): a sphere of radius 10 at the origin cut by a cylinder
//! along x whose top line touches the sphere's pole (axis height z = 6, radius 4; z = 8,
//! radius 2). The surfaces touch at the pole, where the intersection's two loops cross along
//! `x = +-k y` (`k = sqrt(10 / rho - 1)`). The pin's result check refused the cut (its trace
//! ran into the pole and the sphere's uv curve ended there off its branch); its new
//! `node_ends` ends each of the four curves at the pole on one span. The cut builds with the
//! volume [`sphere_less_x_cylinder`] gives. The pin counts 3 faces at the touch (the sphere
//! split at the pole into two pieces either side of the groove, the groove) and 2 clear of it
//! (z = 6, radius 2). The surfaces a user sees are 2 in every case: the cylinder takes two
//! disks off the sphere, one each side, which touch at the pole, and what is left of the
//! sphere is one annulus whose two rims touch there (it runs round under the groove), the
//! groove one piece of the cylinder; scx keeps each as one face.
//!
//! The pin's check passes the touching cuts; scx's Full check lists one finding, the pole as a
//! vertex whose faces fall into two pieces, and it is right: in the plane x = 0 the material
//! near the pole is `2 rho e < y^2 <= 20 e` at depth `e` below it, two sides of the groove, and
//! off that plane the cylinder rises above the sphere, so the two sides meet only at the pole
//! (two wedges tip to tip). The pin has no vertex-manifold test (docs/12
//! `check-passes-non-manifold-vertex`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

/// The volume a cylinder along x of radius `rho`, its axis at height `z` and longer than the
/// sphere, leaves of a sphere of radius 10 at the origin: over the cylinder's cross-section
/// (polar about its axis, `y = r sin t`, `Z = z + r cos t`), the sphere's chord along x,
/// `2 sqrt(100 - y^2 - Z^2)`. For each `t` the integral over `r` is closed:
/// `100 - y^2 - Z^2 = C - (r + B / 2)^2` with `B = 2 z cos t`, `C = 100 - z^2 + B^2 / 4`, and
/// `int 2 r sqrt(C - u^2) dr` (`u = r + B / 2`) is
/// `-2/3 (C - u^2)^(3/2) - B (u/2 sqrt(C - u^2) + C/2 asin(u / sqrt C))`. The integral over `t`
/// is the midpoint rule on 20,000 points (the integrand is periodic; the pin's note: it agrees
/// with 200,000 to 1e-12).
fn sphere_less_x_cylinder(z: f64, rho: f64) -> f64 {
    let inner = |t: f64| {
        let b = 2.0 * z * t.cos();
        let c = 100.0 - z * z + b * b / 4.0;
        let f = |r: f64| {
            let u = r + b / 2.0;
            let q = (c - u * u).max(0.0);
            let x = (u / c.sqrt()).clamp(-1.0, 1.0);
            -2.0 / 3.0 * q.powf(1.5) - b * (u / 2.0 * q.sqrt() + c / 2.0 * x.asin())
        };
        f(rho) - f(0.0)
    };
    let n = 20_000;
    let h = TAU / f64::from(n);
    let removed: f64 = (0..n).map(|i| inner((f64::from(i) + 0.5) * h)).sum::<f64>() * h;
    4.0 / 3.0 * PI * 1000.0 - removed
}

#[test]
fn a_sphere_cut_by_a_cylinder_touching_its_pole_passes_the_check() {
    let doc = Document::default();
    for (z, rho, touching) in [(6.0, 4.0, true), (8.0, 2.0, true), (6.0, 2.0, false)] {
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let ball = sphere(&at, Length::from_mm(10.0), &doc).unwrap().body;
        // along +x from x = -20, its seam below the axis as the pin's
        let along = Frame::new(Point3::new(-20.0, 0.0, z), Vec3::X, -Vec3::Z).unwrap();
        let rod = cylinder(&along, Length::from_mm(rho), Length::from_mm(40.0), &doc)
            .unwrap()
            .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cut = boolean(&ball, &rod, BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("z {z} rho {rho}: {}", e.name()))
            .body;
        let report = scx_check::check(&cut, &mut cx, Scope::Full).unwrap();
        assert!(
            report.class == Class::Solid
                && if touching {
                    matches!(
                        report.list.as_slice(),
                        [scx_check::Finding::VertexNotManifold { pieces: 2, .. }]
                    )
                } else {
                    report.list.is_empty()
                },
            "z {z} rho {rho}: {report:?}"
        );
        assert_eq!(cut.faces().count(), 2, "z {z} rho {rho}");
        let want = sphere_less_x_cylinder(z, rho);
        let got = volume(
            &cut,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - want).abs() < 1e-9 * want,
            "z {z} rho {rho}: volume {got} against {want}"
        );
    }
}
