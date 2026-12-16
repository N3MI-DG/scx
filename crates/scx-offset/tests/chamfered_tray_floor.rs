// Written for solidcorex. Apache-2.0.
//! The pin's `a_chamfered_tray_floor_rounds_at_its_inside_corner_radius` (#33056): a
//! 60 x 100 x 15 block with its uprights rounded 10, shelled 5 open at the top, its inside rim
//! chamfered 4, then its floor loop rounded 5, the inside corners' radius. Each floor arc
//! offsets to a point on its corner's axis, so the round is four straight cylinder bands and a
//! piece of a ball at each corner. The pin failed it before (its uv curve on the ball piece);
//! scx builds each ball piece as a sphere face. Also tipped off every coordinate plane by two
//! 3-4-5 turns.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::Brep;
use scx_num::math::Affine;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::sc_b11::{block, chamfer, fillet, shelled, sound, vol};

fn spheres(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count()
}

fn cylinders(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count()
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let doc = scx_brep::Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

#[test]
fn a_chamfered_tray_floor_rounds_at_its_inside_corner_radius() {
    let radius = 5.0_f64;
    let corner = radius * FRAC_1_SQRT_2;
    let inside = [
        [0.0, 45.0],
        [20.0 + corner, 40.0 + corner],
        [-20.0 - corner, 40.0 + corner],
        [25.0, 0.0],
        [-25.0, 0.0],
        [20.0 + corner, -40.0 - corner],
        [-20.0 - corner, -40.0 - corner],
        [0.0, -45.0],
    ];
    // two 3-4-5 turns composed, in the pin's row-vector numbers
    let motion = Affine::try_from([
        [0.6, 0.8, 0.0, 0.0],
        [-0.48, 0.36, 0.8, 0.0],
        [0.64, -0.48, 0.6, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
    .unwrap();
    for turned in [false, true] {
        let b = block([-30.0, -50.0, 0.0], [60.0, 100.0, 15.0]);
        let b = fillet(
            &b,
            &[[-30.0, -50.0], [30.0, -50.0], [30.0, 50.0], [-30.0, 50.0]].map(|[x, y]| [x, y, 7.5]),
            10.0,
        );
        let b = shelled(&b, &[[0.0, 0.0, 15.0]], radius).unwrap();
        let b = chamfer(&b, &inside.map(|[x, y]| [x, y, 15.0]), 4.0);
        let mut picks = inside.map(|[x, y]| [x, y, radius]);
        let b = if turned {
            picks = picks.map(|p| {
                let q = motion.apply(Point3::new(p[0], p[1], p[2]));
                [q.x, q.y, q.z]
            });
            moved(&b, &motion)
        } else {
            b
        };
        let (before, cyl_before) = (vol(&b), cylinders(&b));
        assert_eq!(spheres(&b), 0);
        let out = fillet(&b, &picks, radius);
        sound(&format!("turned={turned}"), &out);
        // the four straight bands and a ball piece at each corner
        assert_eq!(spheres(&out), 4, "turned={turned}");
        assert_eq!(cylinders(&out), cyl_before + 4, "turned={turned}");
        // the bands add a square less a quarter disc per unit length (two 40 and two 80
        // runs); each corner a slice at height h adding a quarter disc pi (r - h)^2 / 4
        let added =
            240.0 * (1.0 - PI / 4.0) * radius * radius + PI * radius * radius * radius / 3.0;
        let actual = vol(&out) - before;
        assert!(
            (actual - added).abs() < 1e-4,
            "turned={turned}: {actual} vs {added}"
        );
    }
}
