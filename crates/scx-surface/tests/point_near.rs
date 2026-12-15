// Written for solidcorex. Apache-2.0.
//! `Surface::point_near` and `Curve::point_near` (row PF4304): Newton alone from a start,
//! with no global search, finds the point of a screw sweep's wall and of a screw's path
//! nearest a point near them. Truth: points made on the definitions themselves, and the
//! wall's normal there.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Procedural, Screw, Surface, Sweep};

const TURN: f64 = 6.0 * PI;

fn screw() -> Screw {
    Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        1.0,
        Extent1d::new(0.0, TURN).unwrap(),
        None,
        Resolution::new(Length::from_mm(1e-5)).unwrap(),
    )
    .unwrap()
}

/// The pitch-1 screw sweep about `z` over three turns of the line from (5, 0, 0) along `x`.
fn wall() -> Surface {
    let line = Curve::Line(Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::X).unwrap());
    let sweep = Sweep::new(&line, Extent1d::new(0.0, 1.0).unwrap(), screw()).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

#[test]
fn newton_from_a_near_start_finds_the_point_of_a_screw_wall() {
    let s = wall();
    for (u, v) in [(1.0, 0.3), (7.5, 0.5), (15.0, 0.9)] {
        let on = s.point(Point2::new(u, v));
        let h = 1e-6;
        let du = s.point(Point2::new(u + h, v)) - s.point(Point2::new(u - h, v));
        let dv = s.point(Point2::new(u, v + h)) - s.point(Point2::new(u, v - h));
        let n = du.cross(dv);
        let n = n * (1.0 / n.length());
        // a point a little off the wall along its normal has its foot where it was made
        let p = on + n * 0.01;
        let start = Point2::new(u + 0.05, v - 0.05);
        let mut budget = Budget::new(1_000);
        let uv = s
            .point_near(p, start, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        let q = s.point(uv);
        assert!((q - on).length() < 1e-6, "at ({u}, {v}): {q:?} for {on:?}");
        assert!(budget.used() < 1_000);
    }
}

#[test]
fn newton_from_a_near_start_finds_the_point_of_a_screw_path() {
    let path = Curve::Nurbs(Arc::new(screw().path(Point3::new(5.0, 0.0, 0.0)).unwrap()));
    let ParamDomain::Bounded(whole) = path.domain() else {
        panic!("a path is bounded");
    };
    for t in [0.2, 0.5, 0.8].map(|f| whole.min() + f * (whole.max() - whole.min())) {
        let on = path.point(t);
        // off the helix toward the axis, across it
        let p = on + Vec3::new(-on.x, -on.y, 0.0) * 0.01;
        let mut budget = Budget::new(1_000);
        let at = path
            .point_near(
                p,
                &whole,
                t + 0.01 * (whole.max() - whole.min()),
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
        assert!((path.point(at) - on).length() < 1e-6, "at {t}");
    }
}
