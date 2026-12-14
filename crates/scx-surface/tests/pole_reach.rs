// Written for solidcorex. Apache-2.0.
//! PF4225: a curve meeting the exact rational sphere at its poles keeps one crossing per
//! meeting. The polar proof (`Search::at_pole`) gives each pole meeting a stretch of `t`
//! clamped a box width past its box; stretches about distinct points must never join into
//! an overlap. Judged against closed forms:
//! - a circle through both poles meets the sphere there only: two crossings at its ends,
//!   never an overlap, whichever arc and however close the circle runs to the sphere's
//!   meridian (down to 1e-3 off it, where the stretch near each pole is long);
//! - a circle through the north pole meets the sphere there and at the point
//!   `tan(t / 2) = -(o . y) / (o_z - 1 + rho)` (its centre `o`, radius `rho`), two crossings
//!   apart whenever both lie in the range.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Contact, CurveSurfaceHit, Sphere, Surface, intersect_curve};

const TOL: f64 = 1e-6;

/// The exact rational unit sphere about the origin, its poles on `z`, over its whole domain.
fn ball() -> (Surface, Extent2d) {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = Surface::from(Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let d = s.domain();
    let (ParamDomain::Periodic { period, base, .. }, ParamDomain::Bounded(v)) = (d.u, d.v) else {
        panic!("{d:?}");
    };
    let se = Extent2d::from_bounds(base, v.min(), base + period, v.max()).unwrap();
    (Surface::from(s.to_nurbs(&se).unwrap()), se)
}

/// The crossings of `c` over `ce`, each checked on the sphere; panics on an overlap.
fn crossings(c: &Curve, ce: Extent1d, s: &Surface, se: &Extent2d) -> Vec<(f64, Point3)> {
    let zone = Resolution::new(Length::from_mm(TOL)).unwrap();
    let hits =
        intersect_curve(c, &ce, s, se, zone, &mut Budget::unlimited(), &Stop::new()).unwrap();
    hits.iter()
        .map(|h| match *h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => {
                assert_eq!(contact, Contact::Crossing, "{ce:?}: {hits:?}");
                assert!((point.to_vec().length() - 1.0).abs() <= TOL, "{point:?}");
                (t, point)
            }
            CurveSurfaceHit::Overlap { t } => panic!("{ce:?}: an overlap {t:?} in {hits:?}"),
        })
        .collect()
}

/// Each wanted point is met once, and nothing else is.
fn assert_meets(got: &[(f64, Point3)], want: &[Point3], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: {got:?} want {want:?}");
    for w in want {
        assert!(
            got.iter().any(|(_, p)| p.distance(*w) <= 4.0 * TOL),
            "{what}: {w:?} not in {got:?}"
        );
    }
}

#[test]
fn a_circle_through_both_poles_crosses_at_each_pole_only() {
    let (s, se) = ball();
    let (north, south) = (Point3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, -1.0));
    for c in [1e-3_f64, 1e-2, 0.5, 2.0] {
        // centre (c, 0, 0) in the xz plane, starting at the north pole
        let o = Point3::new(c, 0.0, 0.0);
        let rho = (c * c + 1.0).sqrt();
        let x = (north - o) / rho;
        let circle: Curve = Circle::new(
            Frame::new(o, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
            Length::from_mm(rho),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let y = Vec3::new(0.0, 1.0, 0.0).cross(x);
        let to_south = south - o;
        let at_south = fmath::atan2(to_south.dot(y), to_south.dot(x)).rem_euclid(TAU);
        for (lo, hi) in [(0.0, at_south), (at_south, TAU), (-1e-3, at_south + 1e-3)] {
            let got = crossings(&circle, Extent1d::new(lo, hi).unwrap(), &s, &se);
            assert_meets(&got, &[north, south], &format!("c {c} [{lo}, {hi}]"));
        }
    }
}

#[test]
fn a_circle_through_a_pole_crosses_there_and_at_its_other_meeting() {
    let (s, se) = ball();
    let north = Point3::new(0.0, 0.0, 1.0);
    for rho in [1e-3, 1e-2, 0.3] {
        for gam in [-1.4, -0.1, 0.5, 1.4] {
            // centre `north + rho dir` in the xz plane; `t = 0` at the pole
            let dir = Vec3::new(fmath::cos(gam), 0.0, fmath::sin(gam));
            let o = north + dir * rho;
            let x = -dir;
            let circle: Curve = Circle::new(
                Frame::new(o, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
                Length::from_mm(rho),
                Sense::Forward,
            )
            .unwrap()
            .into();
            let y = Vec3::new(0.0, 1.0, 0.0).cross(x);
            let oy = o.to_vec().dot(y);
            let other = 2.0 * fmath::atan2(-oy, dir.z + rho);
            let p = circle.point(other);
            assert!(
                (p.to_vec().length() - 1.0).abs() <= 1e-12,
                "{rho} {gam}: {p:?}"
            );
            for (lo, hi) in [(-3.0, 3.0), (-0.5, 0.5), (0.0, TAU)] {
                let mut want = vec![north];
                if [other - TAU, other, other + TAU]
                    .iter()
                    .any(|t| (lo..=hi).contains(t))
                {
                    want.push(p);
                }
                let got = crossings(&circle, Extent1d::new(lo, hi).unwrap(), &s, &se);
                assert_meets(&got, &want, &format!("rho {rho} gam {gam} [{lo}, {hi}]"));
            }
        }
    }
}
