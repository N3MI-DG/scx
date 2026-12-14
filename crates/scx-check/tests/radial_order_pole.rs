// Written for solidcorex. Apache-2.0.
//! A ball's radial order read about its axis (PF4171) on balls of every size.
//!
//! A cap of a ball, its pole axis tilted from `z`, cut by the plane `z = r sin 60°`: two
//! fins along the ring, the ball's and the disc's. A piece of the ring whose box holds the
//! ball's axis has no bounded chart angle, so the ball's normal there is read about the axis
//! as `sense (B - o)`, about `r` long, where the chart's `S_u x S_v` is about `r^2` long.
//! Lengths read the two ways must not be compared (pole-defect-review-1 F1): at `R` 9000 and
//! 10000 the axis reading fell under `SMALL` of the chart's normal at the middle, the ring's
//! two half-turn runs were excused whole, and a disc passing through the ball checked clean.
//!
//! **The swap.** The disc is rewritten as a cubic NURBS in the plane's own uv, the plane
//! plus `c rho w(s, t)` along `+z` (into the cap), `s = u / rho`, `t = v / rho`,
//! `w = (1 - s^2 - t^2) ((s + t) / sqrt 2 - 0.9)`: zero on the ring, so the boundary and
//! every pcurve are unchanged, and tilted about the ring by `c (1 - s^2 - t^2)`'s slope
//! times `(s + t) / sqrt 2 - 0.9`, which changes sign along it. Where the tilt passes the
//! angle between ball and plane (30°) the disc passes through the ball: the order swaps.
//! A size-free body, so every radius has the same truth.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, check};
use scx_curve::{Circle, Curve};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Sphere, Surface};

/// The ring's latitude.
const PHI: f64 = 60.0;
/// The bump's scale: the disc's tilt about the ring passes 30° along part of it.
const C: f64 = 3.5;

/// The cap of the ball of radius `r` about the origin, its pole axis tilted by `tilt`
/// degrees about `x`, above `z = r sin PHI`; the disc bumped (see the module doc) when
/// `bump`.
fn cap(r: f64, tilt: f64, bump: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let solid = d.add_shell(ShellRecord::new(region)).unwrap();
    let phi = PHI.to_radians();
    let (h, rho) = (r * fmath::sin(phi), r * fmath::cos(phi));
    let al = tilt.to_radians();
    let zp = Vec3::new(0.0, -fmath::sin(al), fmath::cos(al));
    let x = Vec3::new(1.0, 0.0, 0.0);
    let yp = zp.cross(x);
    // The ring's vertex on the ball's seam half plane (y' . p = 0, x > 0).
    let t0 = fmath::asin(-(h * yp.z) / (rho * yp.y));
    let pv = Point3::new(rho * fmath::cos(t0), rho * fmath::sin(t0), h);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let a = d.add_vertex(VertexRecord::new(pv)).unwrap();
    let n = d.add_vertex(VertexRecord::new(origin + zp * r)).unwrap();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let ring_frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        z,
        Vec3::new(fmath::cos(t0), fmath::sin(t0), 0.0),
    )
    .unwrap();
    let circle = |f: Frame, rr: f64| Circle::new(f, Length::from_mm(rr), Sense::Forward).unwrap();
    let ring = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Circle(circle(ring_frame, rho)),
                interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
            },
            [a, a],
        ))
        .unwrap();
    let pvv = pv - origin;
    let th = fmath::atan2(pvv.dot(zp), pvv.dot(x));
    let seam = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Circle(circle(Frame::new(origin, -yp, x).unwrap(), r)),
                interval: Extent1d::new(th, core::f64::consts::FRAC_PI_2).unwrap(),
            },
            [a, n],
        ))
        .unwrap();
    let pole = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [n, n]))
        .unwrap();
    let ball = Surface::Sphere(
        Sphere::new(
            Frame::new(origin, zp, x).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let loops = vec![vec![
        (ring, Sense::Forward),
        (seam, Sense::Forward),
        (pole, Sense::Forward),
        (seam, Sense::Reversed),
    ]];
    let recs = d.exact_loops(&ball, &loops, &doc).unwrap();
    d.add_face(FaceRecord::new(ball, [outside, solid], recs))
        .unwrap();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, h), -z, x).unwrap(),
    ));
    let recs = d
        .exact_loops(&plane, &[vec![(ring, Sense::Reversed)]], &doc)
        .unwrap();
    let disc = if bump { bumped(&plane, rho) } else { plane };
    d.add_face(FaceRecord::new(disc, [outside, solid], recs))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The plane plus `C rho w(u / rho, v / rho)` along `+z` over `[-rho, rho]^2`, in the
/// plane's uv: one bicubic patch, its Bezier coefficients `Mi W Mi^T` from `w`'s values at
/// the thirds (`Mi` the inverse of the cubic Bernstein basis at `0, 1/3, 2/3, 1`).
fn bumped(plane: &Surface, rho: f64) -> Surface {
    let w = |s: f64, t: f64| (1.0 - s * s - t * t) * ((s + t) / 2f64.sqrt() - 0.9);
    let mi = [
        [1.0, 0.0, 0.0, 0.0],
        [-5.0 / 6.0, 3.0, -1.5, 1.0 / 3.0],
        [1.0 / 3.0, -1.5, 3.0, -5.0 / 6.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let at = |i: usize| 2.0 * i as f64 / 3.0 - 1.0;
    let coeff = |i: usize, j: usize| -> f64 {
        (0..4)
            .flat_map(|k| (0..4).map(move |l| (k, l)))
            .map(|(k, l)| mi[i][k] * w(at(k), at(l)) * mi[j][l])
            .sum()
    };
    let mut pts = Vec::with_capacity(16);
    for i in 0..4 {
        for j in 0..4 {
            let p = plane.point(Point2::new(rho * at(i), rho * at(j)))
                + Vec3::new(0.0, 0.0, C * rho * coeff(i, j));
            pts.push([p.x, p.y, p.z]);
        }
    }
    let k = || KnotVector::new(3, vec![-rho, -rho, -rho, -rho, rho, rho, rho, rho]).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(4, 4, pts).unwrap(), None).unwrap(),
    ))
}

fn found(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, Scope::Import).unwrap()
}

fn swaps(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::RadialOrder { .. }))
        .count()
}

/// The valid cap keeps its order and is clean; the bumped cap's disc passes through the ball
/// and the swap is found, on every ball from 10 to 10,000, tilted or not.
#[test]
fn a_disc_passing_through_a_ball_beside_its_axis_is_found_on_any_ball() {
    let mut wrong = Vec::new();
    for r in [10.0, 5000.0, 8000.0, 9000.0, 10000.0] {
        for tilt in [0.0, 5.0] {
            let valid = found(&cap(r, tilt, false));
            let bad = found(&cap(r, tilt, true));
            eprintln!(
                "R {r} tilt {tilt}: valid {:?} / {:?}; bumped {:?} / {:?}",
                valid.list, valid.undecided, bad.list, bad.undecided
            );
            if !(valid.list.is_empty() && valid.undecided.is_empty()) {
                wrong.push(format!("R {r} tilt {tilt}: the valid cap is not clean"));
            }
            if swaps(&bad) == 0 {
                wrong.push(format!("R {r} tilt {tilt}: the swap is not found"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
