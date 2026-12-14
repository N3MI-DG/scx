// Written for solidcorex. Apache-2.0.
//! `net_screw` and `offset_screwed` (row PF3907): a screw sweep's net read back as its screw,
//! a net that is not one refused, and the offset of a thread's flank as the screw of its offset
//! generator.
//!
//! Truth, independent of the offset: the screw is rigid, so the exact offset at the angle
//! `theta` and profile parameter `v` is the definition's point there plus `d` times its unit
//! normal; both are read from the source's definition at the parameter its own screw gives
//! that angle ([`Screw::param_at`]); the offset is read at the same `uv` (it keeps the source's
//! stations).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Definition, Generator, Motion, Procedural, Screw, Surface, Sweep, net_screw, offset_screwed,
};

/// A thread's flank as SolidCraft records it (31237's face 11): the screw sweep of a line from
/// the crest (radius 10.125) to the root (8.6468), pitch 2.5 about `z`, over `turns` turns
/// from `start`, at stations `pi / 8` apart.
fn flank(start: f64, turns: usize) -> Procedural {
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 10.124999999999998, 154.75],
            [0.0, 8.646835306586812, 153.8965812163513],
        ],
        None,
    )
    .unwrap();
    let stations: Vec<f64> = (0..=16 * turns)
        .map(|i| start + i as f64 * PI / 8.0)
        .collect();
    let screw = Screw::stationed(
        Point3::new(0.0, 0.0, 153.5840812163513),
        Vec3::Z.normalized().unwrap(),
        2.5,
        None,
        stations,
    )
    .unwrap();
    let sweep = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(line)),
        Extent1d::new(0.0, 1.0).unwrap(),
        screw,
    )
    .unwrap();
    Procedural::new(sweep).unwrap()
}

fn screw_of(s: &Surface) -> Screw {
    let Surface::Procedural(p) = s else { panic!() };
    let Definition::Sweep(w) = p.definition() else {
        panic!()
    };
    let Motion::Screw(m) = w.motion() else {
        panic!()
    };
    m.clone()
}

/// A flank's net reads as its screw, from a first station at zero and off it, the gap the
/// built net's bound and the net the same to the slack.
#[test]
fn a_flank_net_reads_as_its_screw() {
    for start in [0.0, 0.3] {
        let p = flank(start, 3);
        let read = net_screw(p.net()).expect("read as a screw");
        let Surface::Procedural(q) = &read.surface else {
            panic!()
        };
        assert!(
            read.gap >= p.bound() && read.gap <= p.bound() + 1e-7,
            "{}",
            read.gap
        );
        for (a, b) in p
            .net()
            .points()
            .points()
            .iter()
            .zip(q.net().points().points())
        {
            let d = (Vec3::from_array(*a) - Vec3::from_array(*b)).length();
            assert!(d <= 1e-11, "{d}");
        }
        let m = screw_of(&read.surface);
        assert!((m.pitch() - 2.5).abs() <= 1e-12, "{}", m.pitch());
        assert!((m.axis().as_vec() - Vec3::Z).length() <= 1e-14);
    }
}

/// One middle control point moved by a micrometre: that span is not the screw's quadratic
/// lift, so the net is no screw (the offset then takes the general route).
#[test]
fn a_net_with_a_span_off_its_lift_is_no_screw() {
    let p = flank(0.0, 3);
    let n = p.net();
    let mut pts = n.points().points().to_vec();
    let cols = n.points().ncols();
    pts[(2 * 7 + 1) * cols][2] += 1e-6;
    let moved = Net::new(n.points().nrows(), cols, pts).unwrap();
    let off = NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        moved,
        n.weights().cloned(),
    )
    .unwrap();
    assert!(net_screw(&off).is_none());
    assert!(net_screw(n).is_some());
}

/// The flank moved by -0.2 and +0.05 (31237's distances) is within its bound plus its net's
/// of the exact offset at every angle and profile parameter read.
#[test]
fn a_flank_offset_is_the_screw_of_its_offset_generator() {
    let base = Surface::Procedural(Arc::new(flank(0.0, 3)));
    let bs = screw_of(&base);
    for d in [-0.2, 0.05] {
        let made = offset_screwed(
            &base,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .expect("a screw");
        assert!(made.bound <= 1e-6 && made.recognised.is_none());
        let ms = screw_of(&made.surface);
        assert_eq!(ms.pitch(), 2.5);
        assert_eq!(ms.stations(), bs.stations());
        let Surface::Procedural(mp) = &made.surface else {
            panic!()
        };
        let allowed = made.bound + mp.bound() + 1e-9;
        let mut worst = 0.0_f64;
        for i in 0..=60 {
            let theta = 6.0 * PI * f64::from(i) / 60.0;
            for j in 0..=10 {
                let v = f64::from(j) / 10.0;
                let ub = bs.param_at(theta);
                let p = base.point(Point2::new(ub, v));
                let n = base
                    .normal(Point2::new(ub, v), [Approach::Above; 2])
                    .unwrap();
                let exact = p + n.as_vec() * d;
                let got = made.surface.point(Point2::new(ub, v));
                worst = worst.max((got - exact).length());
            }
        }
        assert!(worst <= allowed, "{worst} > {allowed}");
        // The same through the flank's net read as a screw: the gap is the input's, recorded.
        let net = Surface::Nurbs(Arc::new(flank(0.0, 3).net().clone()));
        let read = offset_screwed(
            &net,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .expect("read as a screw");
        assert!(read.recognised.is_some_and(|g| g > 0.0 && g < 1e-3));
    }
}
