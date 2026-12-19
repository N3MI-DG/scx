// Written for solidcorex. Apache-2.0.
//! PF5797: the opened mouth of a plane along a cone's generator (`scx_ssi::analytic::opened`),
//! against its closed form. The cone of radius `r` at its frame and slope `k` leans its axis
//! by its half-angle, so its lowest generator runs level, `g` above the plane z = 0. Within
//! the zone either way, the mouth is the cone's section by the plane z = zone: a parabola on
//! the cone, both arms on the face, recording a bound on its distance from both surfaces
//! within the zone. Past the zone, and for a generator leaning half the zone or more over
//! the face, no mouth.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::{TURN, cone, frame, p, plane_side, v};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::Closed;

const ZONE: f64 = 1e-5;
const R: f64 = 2.0;
const SLOPE: f64 = 0.1;
const LONG: f64 = 10.0;

/// The cone with its lowest generator `g` above the plane z = 0, tipped `tip` radians more.
fn mouth(g: f64, tip: f64) -> Option<Closed<Intersection>> {
    let a = fmath::atan(SLOPE);
    let axis = v(fmath::cos(a + tip), 0.0, fmath::sin(a + tip));
    let k = cone(
        frame(
            p(0.0, 0.0, R * fmath::cos(a) + g),
            axis,
            v(-fmath::sin(a + tip), 0.0, fmath::cos(a + tip)),
        ),
        R,
        a,
        Sense::Forward,
        TURN,
        [0.0, LONG],
    );
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-40.0, 40.0],
        [-40.0, 40.0],
    );
    let acc = Accuracy::new(Length::from_mm(ZONE)).unwrap();
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    analytic::opened(
        &k.surface,
        &k.extent,
        &pl.surface,
        &pl.extent,
        [acc, acc],
        res,
    )
}

#[test]
fn a_cone_on_a_plane_within_the_zone_opens_a_parabola_the_zone_off_it() {
    let a = fmath::atan(SLOPE);
    let axis = v(fmath::cos(a), 0.0, fmath::sin(a));
    let o = p(0.0, 0.0, R * fmath::cos(a));
    for g in [-9e-6, -1e-6, 0.0, 1e-6, 9e-6] {
        let Some(Closed::Solved(Intersection::Pieces { curves, points })) = mouth(g, 0.0) else {
            panic!("g {g}: no mouth");
        };
        assert!(points.is_empty(), "g {g}: {points:?}");
        // One piece per arm, the vertex off the face by the apex.
        assert_eq!(curves.len(), 2, "g {g}: {curves:?}");
        for c in &curves {
            let Curve::Parabola(l) = &c.curve else {
                panic!("g {g}: {:?}", c.curve);
            };
            assert!(
                c.near.mm() <= ZONE * (1.0 + 1e-9),
                "g {g}: near {:?}",
                c.near
            );
            // Points along it: at z = zone, on the cone (`rho = r + k h` about its axis, `h`
            // the height along it from the frame, the cone moved by `g`).
            let (f, focal) = (l.frame(), l.focal().mm());
            let span = c.span;
            for i in 0..=4 {
                let t = span.min() + (span.max() - span.min()) * f64::from(i) / 4.0;
                let q = f.origin() + *f.x() * (focal * t * t) + *f.y() * (2.0 * focal * t);
                assert!((q.z - ZONE).abs() < 1e-12, "g {g} t {t}: {q:?}");
                let d = q - (o + v(0.0, 0.0, g));
                let h = d.dot(axis);
                let rho = (d - axis * h).length();
                assert!(
                    (rho - (R + SLOPE * h)).abs() < 1e-11,
                    "g {g} t {t}: {rho} at {h}"
                );
                assert!(
                    (-1e-9..=LONG + 1e-9).contains(&h),
                    "g {g} t {t}: off the face at {h}"
                );
            }
        }
    }
}

#[test]
fn a_cone_past_the_zone_or_leaning_has_no_mouth() {
    // The wall at the zone and past it is real (clause (e)); the tip leans the lowest
    // generator by `sin(tip) LONG / cos(a)` over the face, half the zone near 5e-7.
    for (g, tip) in [(1e-5, 0.0), (2e-5, 0.0), (0.0, 6e-7), (0.0, 1e-3)] {
        assert!(mouth(g, tip).is_none(), "g {g} tip {tip}");
    }
}
