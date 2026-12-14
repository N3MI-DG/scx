// Written for solidcorex. Apache-2.0.
//! PF3997: a small circle of a ball through its pole (a weld's circle cut at the pole) fits
//! a pcurve that holds one `u` over the stretch where the curve stands within a few aims of
//! the axis. The chart's angle of the exact curve turns there, and a pcurve whose `u` turns
//! where its point is at the pole is a dog-leg the body's check refuses; held, the lift
//! stays within the aim (the stretch is its own piece, certified like any other).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{PcurveAim, Sphere, Surface, spline_pcurve};

const R: f64 = 5.0;

/// The circle cut from the ball by the plane through its north pole tilted `tilt` from the
/// equator's, starting at the pole.
fn through_pole(tilt: f64) -> Curve {
    let n = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
    let c = Point3::ORIGIN + n * (R * fmath::cos(tilt));
    let pole = Point3::new(0.0, 0.0, R);
    let x = pole - c;
    let f = Frame::new(c, n, x).unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(R * fmath::sin(tilt)), Sense::Forward).unwrap())
}

#[test]
fn an_arc_ending_at_a_pole_holds_one_u_over_its_pole_stretch() {
    let ball = Sphere::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(R),
        Sense::Forward,
    )
    .unwrap();
    let pole = ball.poles()[1].point;
    let surface = Surface::Sphere(ball);
    let within = 1e-5;
    // Arcs ending at the pole at either end, small circles and near great ones.
    for tilt in [0.05, 0.4, 1.2] {
        let circle = through_pole(tilt);
        assert!(circle.point(0.0).distance(pole) < 1e-12);
        for over in [(0.0, 1.0), (-1.0, 0.0)] {
            let over = Extent1d::new(over.0, over.1).unwrap();
            let fit = spline_pcurve(
                &circle,
                &surface,
                over,
                PcurveAim::within(within),
                Resolution::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(fit.bound <= within, "{tilt}: {} > {within}", fit.bound);
            let pc = &fit.pcurve;
            // The pole is at the circle's `t = 0`, the start of one arc and the end of the other.
            let uv = |t: f64| {
                let [u, v] = pc.point(t, Approach::Above).unwrap();
                Point2::new(u, v)
            };
            let end = uv(0.0);
            // Every sample whose lift stands within twice the aim of the pole: at the end's u.
            let mut near = 0;
            // Toward the pole by halvings from the far end, where the stretch lies.
            let toward = if over.min() == 0.0 { 1.0 } else { -1.0 };
            for i in 0..60 {
                let t = toward * fmath::powi(0.5, i);
                let uv = uv(t);
                if surface.point(uv).distance(pole) <= 2.0 * within {
                    near += 1;
                    assert!(
                        (uv.x - end.x).abs() <= 1e-12,
                        "{tilt} {over:?}: u {} at {t} past the end's {}",
                        uv.x,
                        end.x
                    );
                }
            }
            assert!(near > 1, "{tilt}: no samples near the pole");
        }
    }
}

/// A weld's circle cut beside the pole (PF3997, R 5, `o` 1e-6, `p` 0.999): on the ball
/// moved out by the weld's gap (5e-6), passing the pole 7.4e-6 to the side, so its end
/// stands 8.9e-6 from the pole. Held at the chart's `v`, the lift of its end's neighbours
/// swings by up to the chord `2 rho sin(phi / 2)` from the curve's points (over 1e-5 with
/// the gap, a fit that never ends); taken to the meridian's foot it stands `rho sin(phi)`
/// off, and the fit is made within the aim, its `u` held near the pole.
#[test]
fn an_arc_cut_beside_a_pole_fits_within_the_aim_holding_u() {
    let (rr, rc, m, off, within) = (R, 7.4e-3, 7.4e-6, 5e-6, 1e-5);
    let rp = rr + off;
    let alpha = fmath::asin(rc / rp);
    let theta = alpha + m / rr;
    let n = Vec3::new(fmath::sin(theta), 0.0, fmath::cos(theta));
    let c = Point3::ORIGIN + n * (rp * rp - rc * rc).sqrt();
    // The circle's start is its nearest point to the axis.
    let x = Vec3::new(-fmath::cos(theta), 0.0, fmath::sin(theta));
    let circle = Curve::Circle(
        Circle::new(
            Frame::new(c, n, x).unwrap(),
            Length::from_mm(rc),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ball = Sphere::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(rr),
        Sense::Forward,
    )
    .unwrap();
    let pole = ball.poles()[1].point;
    let surface = Surface::Sphere(ball);
    let start = circle.point(0.0);
    assert!((8.8e-6..9e-6).contains(&start.distance(pole)));
    for (over, toward) in [((0.0, 1.5), 1.0), ((-1.5, 0.0), -1.0)] {
        let over = Extent1d::new(over.0, over.1).unwrap();
        let fit = spline_pcurve(
            &circle,
            &surface,
            over,
            PcurveAim::within(within),
            Resolution::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(fit.bound <= within, "{over:?}: {} > {within}", fit.bound);
        let uv = |t: f64| fit.pcurve.point(t, Approach::Above).unwrap();
        let end = uv(0.0);
        for i in 0..60 {
            let t = toward * 0.003 * fmath::powi(0.5, i);
            let [u, _] = uv(t);
            assert!(
                (u - end[0]).abs() <= 1e-12,
                "{over:?}: u {u} at {t}, end {}",
                end[0]
            );
        }
    }
}

/// The review's small circles (weld-pole-review-1): a circle of radius `rcf R` on the ball
/// moved out by `off`, ending at its nearest point to the axis `m` off the pole, 1.2 to 2.5
/// aims (aim 1e-5). Held from the end, the meridian's point stands up to `m sin(phi)` off the
/// curve's, past the aim, and the fit never ended (knots collapsing toward the end, over
/// 30 s); such an end keeps the chart's own `u` (as before PF3997) and fits within the aim
/// at once, on short and long arcs either side of the end.
#[test]
fn an_arc_ending_more_than_the_aim_off_a_pole_fits_with_the_charts_u() {
    let within = 1e-5;
    for rr in [0.5, 5.0, 20.0] {
        let ball = Sphere::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(rr),
            Sense::Forward,
        )
        .unwrap();
        let surface = Surface::Sphere(ball);
        for (rcf, off, m) in [
            (1.5e-3, 0.0, 1.2e-5),
            (1e-2, 1e-6, 1.8e-5),
            (0.2, 5e-6, 2.5e-5),
        ] {
            let (rc, rp) = (rcf * rr, rr + off);
            let theta = fmath::asin(rc / rp) + m / rr;
            let n = Vec3::new(fmath::sin(theta), 0.0, fmath::cos(theta));
            let c = Point3::ORIGIN + n * (rp * rp - rc * rc).sqrt();
            let x = Vec3::new(-fmath::cos(theta), 0.0, fmath::sin(theta));
            let circle = Curve::Circle(
                Circle::new(
                    Frame::new(c, n, x).unwrap(),
                    Length::from_mm(rc),
                    Sense::Forward,
                )
                .unwrap(),
            );
            for (lo, hi) in [(0.0, 1.0), (-1.0, 0.0), (0.0, 0.01), (-0.003, 0.0)] {
                let over = Extent1d::new(lo, hi).unwrap();
                let at = format!("R {rr} rc {rc} off {off} m {m} over ({lo}, {hi})");
                let fit = spline_pcurve(
                    &circle,
                    &surface,
                    over,
                    PcurveAim::within(within),
                    Resolution::default(),
                    &mut Budget::new(2_000_000_000),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                assert!(fit.bound <= within, "{at}: {} > {within}", fit.bound);
                for i in 0..=200 {
                    let t = lo + (hi - lo) * f64::from(i) / 200.0;
                    let [u, v] = fit.pcurve.point(t, Approach::Above).unwrap();
                    let gap = surface.point(Point2::new(u, v)).distance(circle.point(t));
                    assert!(gap <= fit.bound * (1.0 + 1e-9), "{at}: {gap} at {t}");
                }
            }
        }
    }
}

/// PF3997 review 2: a weld's circle cut beside the pole within the fit's tolerance of the
/// axis (its end 4.8e-6 to 4.97e-6 off it, the tolerance 5e-6; on the ball moved out by the
/// weld's gap). Its vertex is the pole's, so the use's end is taken to the pole on the
/// meridian it leaves by (the fade): the end lifts to the pole with no move left for the
/// writer, the `u` is held near it, and the fit stays within the aim along the arc.
#[test]
fn an_arc_ending_within_the_tolerance_of_a_pole_lifts_its_end_to_the_pole() {
    let within = 1e-5;
    for rr in [0.5, 5.0, 20.0] {
        let ball = Sphere::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(rr),
            Sense::Forward,
        )
        .unwrap();
        let pole = ball.poles()[1].point;
        let surface = Surface::Sphere(ball);
        for (rcf, m) in [(4.5e-3, 4.8e-6), (4.5e-3, 4.97e-6), (0.2, 4.9e-6)] {
            let (rc, rp) = (rcf * rr, rr + 5e-6);
            let theta = fmath::asin(rc / rp) + m / rr;
            let n = Vec3::new(fmath::sin(theta), 0.0, fmath::cos(theta));
            let c = Point3::ORIGIN + n * (rp * rp - rc * rc).sqrt();
            let x = Vec3::new(-fmath::cos(theta), 0.0, fmath::sin(theta));
            let circle = Curve::Circle(
                Circle::new(
                    Frame::new(c, n, x).unwrap(),
                    Length::from_mm(rc),
                    Sense::Forward,
                )
                .unwrap(),
            );
            for (lo, hi) in [(0.0, 1.5), (-1.5, 0.0)] {
                let over = Extent1d::new(lo, hi).unwrap();
                let at = format!("R {rr} rc {rc} m {m} over ({lo}, {hi})");
                let fit = spline_pcurve(
                    &circle,
                    &surface,
                    over,
                    PcurveAim::within(within),
                    Resolution::default(),
                    &mut Budget::new(2_000_000_000),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                assert!(fit.bound <= within, "{at}: {} > {within}", fit.bound);
                let uv = |t: f64| {
                    let [u, v] = fit.pcurve.point(t, Approach::Above).unwrap();
                    Point2::new(u, v)
                };
                let end = uv(0.0);
                let lift = surface.point(end).distance(pole);
                assert!(lift <= 1e-9, "{at}: the end lifts {lift} from the pole");
                for i in 0..=200 {
                    let t = lo + (hi - lo) * f64::from(i) / 200.0;
                    let gap = surface.point(uv(t)).distance(circle.point(t));
                    assert!(gap <= fit.bound * (1.0 + 1e-9), "{at}: {gap} at {t}");
                }
                let toward = if lo == 0.0 { 1.0 } else { -1.0 };
                // Every sample whose lift stands within twice the aim of the pole: at the
                // end's u.
                let mut near = 0;
                for i in 0..60 {
                    let t = toward * 1e-3 * fmath::powi(0.5, i);
                    let p = uv(t);
                    if surface.point(p).distance(pole) <= 2.0 * within {
                        near += 1;
                        assert!(
                            (p.x - end.x).abs() <= 1e-12,
                            "{at}: u {} at {t}, end {}",
                            p.x,
                            end.x
                        );
                    }
                }
                assert!(near > 1, "{at}: no samples near the pole");
            }
        }
    }
}
