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
    Definition, Generator, Motion, Procedural, Screw, ScrewedError, Surface, Sweep, net_screw,
    offset_screwed,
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

/// A screw of a quarter circle of radius 1: offset 1.5 toward its centre it passes the focal
/// fold and is refused by name; 1.5 the other way and 0.5 toward the centre are built.
#[test]
fn an_offset_past_the_focal_fold_is_refused() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 6.0, 0.0], [0.0, 6.0, 1.0], [0.0, 5.0, 1.0]],
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap();
    let stations: Vec<f64> = (0..=8).map(|i| f64::from(i) * PI / 8.0).collect();
    let screw = Screw::stationed(
        Point3::ORIGIN,
        Vec3::Z.normalized().unwrap(),
        2.5,
        None,
        stations,
    )
    .unwrap();
    let sweep = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(arc)),
        Extent1d::new(0.0, 1.0).unwrap(),
        screw,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let run = |d: f64| {
        offset_screwed(
            &s,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    // The side the centre lies on, from the normal at the arc's middle.
    let uv = Point2::new(0.0, 0.5);
    let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
    let to_centre = (Point3::new(0.0, 5.0, 0.0) - s.point(uv)).dot(n);
    let toward = if to_centre > 0.0 { 1.0 } else { -1.0 };
    assert!(
        matches!(run(1.5 * toward), Err(ScrewedError::Fold { .. })),
        "{:?}",
        run(1.5 * toward)
    );
    assert!(run(-1.5 * toward).unwrap().is_some());
    assert!(run(0.5 * toward).unwrap().is_some());
}

/// A flank continued past its turn: the same screw (its stations kept, so the old domain's
/// points are the same), on the screw past it (the flank's points at a turn past the end are
/// the turn's image of the first station's).
#[test]
fn a_screw_sweep_continues_past_its_turn() {
    let p = flank(0.0, 1);
    let s = Surface::Procedural(Arc::new(p));
    let to = scx_num::extent2d::Extent2d::from_intervals(
        Extent1d::new(-1.0, 2.0 * PI + 1.0).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    let made = scx_surface::extend(&s, to).unwrap().surface;
    let (old, new) = (screw_of(&s), screw_of(&made));
    assert!(
        new.stations()
            .windows(old.stations().len())
            .any(|w| w == old.stations())
    );
    for i in 0..=20 {
        let uv = Point2::new(2.0 * PI * f64::from(i) / 20.0, 0.3);
        assert!((made.point(uv) - s.point(uv)).length() <= 1e-12);
    }
    // A whole turn on, the point is the same one lifted by the pitch.
    for t in [-0.9, -0.4] {
        let a = made.point(Point2::new(new.param_at(t), 0.7));
        let b = made.point(Point2::new(new.param_at(t + 2.0 * PI), 0.7));
        let d = b - a - Vec3::Z * 2.5;
        assert!(
            d.length() <= 2.0 * (made_bound(&made) + 1e-12),
            "{}",
            d.length()
        );
    }
}

fn made_bound(s: &Surface) -> f64 {
    let Surface::Procedural(p) = s else { panic!() };
    p.bound()
}
