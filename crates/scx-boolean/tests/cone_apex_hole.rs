// Written for solidcorex. Apache-2.0.
//! A hole drilled sideways at a cone's apex, its tool clipped by the cone (SolidCraft's
//! `a_hole_at_a_cone_apex_beside_another_bodys_face_is_accepted`, PF4613).
//!
//! The cone is radius 5, height 10, apex `(0, 0, 10)`. The hole tool is a cylinder of radius
//! 0.5 along `x` through the apex, from `x = -2` to `x = 0.1732`, less the cone's tip where
//! `x >= 0`: the tool's face there is the cone's own. The cone less the tool keeps its side
//! face whole but for a lune from the apex down the `x < 0` side. That lune's loop and the
//! side face's outer loop meet only at the apex, each passing it along the pole's line in uv,
//! the lune's pass running back along a part of the outer loop's: one loop, the lune hanging
//! from the pole's line (`build::one_loop`'s splice at a pole, as the pin's edge insertion
//! takes the apex sector, `topology/face/p4.rs` `find_vertex_sector`). Before, the lune was
//! moved to a face of its own, clockwise on a cone and so unbounded, and the boolean was
//! refused `Unsupported(Nurbs AfterFoot)`.
//!
//! **Truth.** What the tool takes from the cone is the cone within the cylinder and `x <= 0`
//! (where `x >= 0` the tool has no material inside the cone). At depth `t = 10 - z` the
//! cone's section is a disc of radius `R = t / 2`, and the cylinder's is the strip
//! `|y| <= w`, `w = sqrt(1/4 - t^2)`; the half disc `x <= 0` within the strip has area
//! `pi R^2 / 2` while `w >= R` (`t <= sqrt(0.2)`), and `w sqrt(R^2 - w^2) + R^2 asin(w / R)`
//! after, to `t = 1/2`. So the cut is `pi sqrt(0.2)^3 / 24` plus the integral of the second
//! form over `[sqrt(0.2), 1/2]`, 0.015031610997413 (Simpson's rule on `t = a + (b - a)(1 -
//! cos th) / 2`, which takes away the square roots' end slopes: the same to 1e-17 at 2000,
//! 20000 and 200000 steps). The plain cylinder (no clipping) takes the same.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

/// The cone's loss to the tool (module docs).
const CUT: f64 = 0.015_031_610_997_413;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// `a op b`, held to the contract.
fn op(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {op:?}: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{what}: {op:?}: contract {e:?}"));
    body
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cone, made from its base up (`up`) or from its apex down, its seam along `x` or `y`,
/// less the clipped tool and less the plain cylinder, loses [`CUT`] each time. Made up or down
/// with its seam along `x` the lune and the outer loop met at the apex only along the pole's
/// line, and the clipped tool was refused.
#[test]
fn a_hole_at_a_cone_s_apex_with_its_tool_clipped_by_the_cone_cuts_a_sliver() {
    let doc = Document::default();
    let cyl = cylinder(
        &frame([-2.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        mm(0.5),
        mm(2.0 + 0.173_205_427_167_049_9),
        &doc,
    )
    .unwrap()
    .body;
    let plain = cylinder(
        &frame([0.0, 0.0, 10.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        mm(0.5),
        mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let right = block(
        &frame([0.0, -1.0, 9.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(1.0), mm(2.0), mm(2.0)],
        &doc,
    )
    .unwrap()
    .body;
    for (what, up, seam) in [
        ("up, seam along x", true, [1.0, 0.0, 0.0]),
        ("down, seam along x", false, [1.0, 0.0, 0.0]),
        ("up, seam along y", true, [0.0, 1.0, 0.0]),
        ("down, seam along y", false, [0.0, 1.0, 0.0]),
    ] {
        let c = if up {
            cone(
                &frame([0.0; 3], [0.0, 0.0, 1.0], seam),
                [mm(5.0), mm(0.0)],
                mm(10.0),
                &doc,
            )
        } else {
            cone(
                &frame([0.0, 0.0, 10.0], [0.0, 0.0, -1.0], seam),
                [mm(0.0), mm(5.0)],
                mm(10.0),
                &doc,
            )
        }
        .unwrap()
        .body;
        let whole = vol(&c);
        let tip = op(&c, &right, BooleanOp::Intersect, what);
        let tool = op(&cyl, &tip, BooleanOp::Subtract, what);
        for (how, t) in [("clipped", &tool), ("plain", &plain)] {
            let cut = whole - vol(&op(&c, t, BooleanOp::Subtract, what));
            assert!(
                (cut - CUT).abs() < 1e-10,
                "{what}, {how}: cut {cut}, want {CUT}"
            );
        }
    }
}
