// Written for solidcorex. Apache-2.0.
//! PF5775: the opened mouth of a plane square to a torus's axis at its tube's bottom
//! (`scx_ssi::analytic::opened`), against its closed form. The tube of radius `r` about the
//! core circle of radius `R` stands `g` above the plane z = 0 at its bottom. Within the zone
//! either way, the mouth is two circles on the tube where it stands the zone off the plane:
//! at height `zone` above it, radii `R +- sqrt(r^2 - (r - zone + g)^2)`, each recording a
//! bound on its distance from both surfaces within the zone. Past the zone, and for an axis
//! leaning half the zone or more over the tube's reach, no mouth.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::{TURN, frame, p, plane_side, torus, v};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::Closed;

const ZONE: f64 = 1e-5;
const BIG: f64 = 10.0;
const SMALL: f64 = 2.5;

/// The mouth of the plane z = 0 and the torus standing `g` above it, its axis turned `lean`
/// radians about x.
fn mouth(g: f64, lean: f64) -> Option<Closed<Intersection>> {
    let axis = v(0.0, -fmath::sin(lean), fmath::cos(lean));
    let k = torus(
        frame(p(0.0, 0.0, SMALL + g), axis, v(1.0, 0.0, 0.0)),
        BIG,
        SMALL,
        Sense::Forward,
        TURN,
        TURN,
    );
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-20.0, 20.0],
        [-20.0, 20.0],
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
fn a_torus_on_a_plane_within_the_zone_opens_two_circles_the_zone_off_it() {
    for g in [-9e-6, -1e-6, 0.0, 1e-6, 9e-6] {
        let Some(Closed::Solved(Intersection::Pieces { curves, points })) = mouth(g, 0.0) else {
            panic!("g {g}: no mouth");
        };
        assert!(points.is_empty(), "g {g}: {points:?}");
        let h = SMALL - ZONE + g;
        let half = ((SMALL - h) * (SMALL + h)).sqrt();
        let mut radii: Vec<f64> = curves
            .iter()
            .map(|c| {
                let Curve::Circle(l) = &c.curve else {
                    panic!("g {g}: {:?}", c.curve);
                };
                let o = l.frame().origin();
                assert!(o.x.abs() < 1e-12 && o.y.abs() < 1e-12, "g {g}: {o:?}");
                assert!((o.z - ZONE).abs() < 1e-12, "g {g}: {o:?}");
                assert!(
                    c.near.mm() <= ZONE * (1.0 + 1e-9),
                    "g {g}: near {:?}",
                    c.near
                );
                l.radius().mm()
            })
            .collect();
        radii.sort_by(f64::total_cmp);
        assert_eq!(radii.len(), 2, "g {g}: {radii:?}");
        assert!((radii[0] - (BIG - half)).abs() < 1e-12, "g {g}: {radii:?}");
        assert!((radii[1] - (BIG + half)).abs() < 1e-12, "g {g}: {radii:?}");
    }
}

#[test]
fn a_torus_past_the_zone_or_leaning_has_no_mouth() {
    // The wall at the zone and past it is real (clause (e)); the lean tips the circles by
    // `sin(lean) (R + r)` along the normal, half the zone at 5e-6 / 12.5.
    for (g, lean) in [(1e-5, 0.0), (2e-5, 0.0), (0.0, 4.1e-7), (0.0, 1e-3)] {
        assert!(mouth(g, lean).is_none(), "g {g} lean {lean}");
    }
}
