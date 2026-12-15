// Written for solidcorex. Apache-2.0.
//! Why the coincidence certificate reads NURBS surfaces only (row PF4496, the pin's
//! `is_exact_bspline_definition`). The pin runs it on a B-spline net whose definition it is
//! exactly (bound 0: an exact round, a corner, a drafted face, a section blend), never on a
//! fitted one (`net_is_fitted`: a procedural definition of bound above 0). scx holds the
//! first kind as NURBS or analytic surfaces; its procedural faces are all fits, a blend's
//! with a certified bound above 0 even where the blend is a plain round. So
//! `Surface::Procedural` never reaches the certificate. Read anyway, a fitted blend's nets
//! cost seconds each and are never certified (the twisted rim's rounds, nets of 460 to 725
//! knots: 7 to 29 s a pair).

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Blend, NetFit, Section, Side, Size, Support};
use scx_surface::{BlendSurface, Plane, Procedural, Surface};

fn plane(z: Vec3) -> Surface {
    let hint = if z.x.abs() > 0.9 { Vec3::Y } else { Vec3::X };
    Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, z, hint).unwrap()))
}

/// The round of radius 1 of the edge between `z = 0` and `y = 0` along `x` in `[0, 10]`
/// (the quarter cylinder about the line `(x, 1, 1)`), as a procedural blend face over its
/// net fitted to `1e-7`.
fn round_face() -> Procedural {
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let blend = Blend::new(
        [
            Support::new(Arc::new(plane(Vec3::Z)), Side::Front, rail.clone()),
            Support::new(Arc::new(plane(Vec3::Y)), Side::Front, rail),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::X).unwrap()),
        Size::Constant(Length::from_mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    let net = blend
        .to_nurbs(
            Extent1d::new(0.0, 10.0).unwrap(),
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let b = BlendSurface::placed(net, &Affine::IDENTITY, [false, false]).unwrap();
    Procedural::new(b).unwrap()
}

/// Even the plainest round's face is a fit: its bound is above 0, so the pin's guard
/// (`net_is_fitted`) leaves it out, and the certificate's arm takes NURBS pairs only. Should
/// a blend face ever carry bound 0, it is an exact definition and this arm must take it.
#[test]
fn a_plain_round_s_blend_face_is_a_fit_the_certificate_does_not_read() {
    let p = round_face();
    assert!(p.exact_net().is_some());
    assert!(p.bound() > 0.0, "{}", p.bound());
}
