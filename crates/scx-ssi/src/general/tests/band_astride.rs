// Written for solidcorex. Apache-2.0.
//! A net running tangent to a cylinder along a rim that passes just beside the cylinder
//! face's box (row PF5311): rig 1207's corner fill against its round's strip beside its tube,
//! where the fill lies within 7e-7 of the round's cylinder along their smooth joint and the
//! strip's box ends a few thousandths past the joint. The squares of the net within the
//! coincidence of the cylinder lie astride a corner of the face's box: each part past one of
//! its sides, none over the face. They are split until each part is past a side and dropped
//! (PF2419). This net is decided with the split and without it (its squares within the
//! coincidence come out smaller than `GAP`); a net whose whole piece lies within the
//! coincidence astride the corner, as rig 1207's fill strip does, is still owed (PF5311).
//!
//! Plain values: the cylinder of radius 2 about the `x` axis, its face over the angles
//! 0.3 to 0.9 and the heights 1 to 6. The net is biquadratic, rational along `s`: each row is
//! the circle's arc over the angles 0 to 0.6 (its middle 0.3, the face's low angle), at
//! radius `2 - EPS`, 2 and `2 + LIFT`, so its radius is exactly `2 - (1 - t)^2 EPS + t^2
//! LIFT`: it crosses the cylinder at `t = sqrt(EPS / LIFT)` about and parts from it at second
//! order, as a fill beside its round does. Its heights run down along `s` through `1 - GAP`
//! at the middle (the rim passes `GAP` below the face's low corner) and down along `t`, so
//! every point at an angle over the face's lies below its height range, and every other
//! point lies before its angles: no point of the net is within the coincidence of the face.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Surface};

use super::super::intersect;
use super::frame;

const R: f64 = 2.0;
/// How far the rim row lies inside the cylinder: under the coincidence, as rig 1207's fill
/// within 7e-7 of its round.
const EPS: f64 = 7e-7;
/// How far the last row lies outside it.
const LIFT: f64 = 1e-4;
/// How far below the face's low corner the rim passes.
const GAP: f64 = 0.005;

/// Rig 1207's: the body's resolution 1e-5, each face within 1e-6 of its edges.
fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    [a, a]
}

fn zone() -> Length {
    coincident(res(), acc()[0], acc()[1])
}

fn cylinder() -> Cylinder {
    Cylinder::new(
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(R),
        Sense::Forward,
    )
    .unwrap()
}

/// The point at `angle` about the axis, `rho` from it, at height `x`.
fn at(angle: f64, rho: f64, x: f64) -> [f64; 3] {
    [x, rho * fmath::cos(angle), rho * fmath::sin(angle)]
}

fn net() -> Surface {
    let half = 0.3_f64;
    let w = fmath::cos(half);
    // The arc's three control angles and radius factors (the middle one at `1 / cos`).
    let cols = [
        (0.0, 1.0, 1.0 + 0.3),
        (half, 1.0 / w, 1.0 - GAP),
        (2.0 * half, 1.0, 1.0 - 0.3 - 2.0 * GAP),
    ];
    let rows = [(R - EPS, 0.0), (R, -0.001), (R + LIFT, -0.002)];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for &(angle, f, x) in &cols {
        for &(rho, dx) in &rows {
            pts.push(at(angle, rho * f, x + dx));
            ws.push(if angle == half { w } else { 1.0 });
        }
    }
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(
        kv(),
        kv(),
        Net::new(3, 3, pts).unwrap(),
        Some(Net::new(3, 3, ws).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The cylinder's face over the angles 0.3 to 0.9 and the heights 1 to 6, against the net
/// whose rim runs tangent to the cylinder just past the face's low corner: no common point,
/// traced as none.
#[test]
fn a_net_tangent_to_a_cylinder_just_past_its_face_s_corner_meets_nothing() {
    let c = Surface::Cylinder(cylinder());
    // The face's `u` at the angles 0.3 and 0.9, its arcs' parameter: the feet of the points
    // there.
    let u_at = |angle: f64| {
        let [x, y, z] = at(angle, R, 1.0);
        let foot = c
            .invert(
                Point3::new(x, y, z),
                None,
                None,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .into_foot();
        assert!(foot.distance < 1e-12, "on the cylinder: {foot:?}");
        foot.at.x
    };
    let ae = Extent2d::from_bounds(u_at(0.3), 1.0, u_at(0.9), 6.0).unwrap();
    let be = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    assert!(EPS < zone().mm(), "the rim row lies within the coincidence");
    let found = intersect(
        &c,
        &ae,
        &net(),
        &be,
        acc(),
        res(),
        zone(),
        &mut Budget::new(1 << 24),
        &Stop::new(),
    );
    let found = found.unwrap_or_else(|e| panic!("decided: {e:?}"));
    assert!(found.branches.is_empty(), "{:?}", found.branches.len());
    assert!(found.touches.is_empty(), "{:?}", found.touches);
}
