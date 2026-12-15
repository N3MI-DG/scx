// Written for solidcorex. Apache-2.0.
//! `meridian_rail` (row PF4481, the pin's `build_meridian_separator`): two neighbouring
//! pieces of one offset screw flank keep their shared physical meridian.
//!
//! Ported from the pin's `neighboring_offset_flanks_keep_their_shared_physical_meridian`
//! (#27927): the line from `origin + (8.5, 0, -2.8)` to `origin + (10.2, 0, -3.7)` screwed
//! about `z` through `origin = (-1, -64, 0)`, pitch 2.5, cut at the station 0.125 into the
//! pieces over `[0, 0.125]` and `[0.125, 0.25]`, each offset by 0.1 either way (scx's normal
//! is the pin's negated, so the distances are the pin's negated). The rail must lie in the
//! station's meridian plane, on both pieces' offsets within the tolerance, and run from the
//! radius 8.7 to 9.9. As the pin's, the offsets are continued past the station (the rail
//! stands a little past one piece's end, where the offset turns the meridian): the truth wall
//! is the same flank's offset over a turn past both pieces, the same point set as each
//! piece's continued offset.
//!
//! Truth, independent of the rail: the meridian plane is the one through the axis at the
//! angle 0.125 from `x`; each point's distance from each offset is the offset surface's own
//! certified foot ([`Surface::invert`]).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{
    Definition, Generator, Motion, Procedural, Screw, Separator, Surface, Sweep, meridian_rail,
    offset_screwed, screw_line,
};

const STATION: f64 = 0.125;

fn origin() -> Point3 {
    Point3::new(-1.0, -64.0, 0.0)
}

/// The piece of the flank over `stations`.
fn piece(stations: &[f64]) -> Surface {
    let o = origin();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[o.x + 8.5, o.y, -2.8], [o.x + 10.2, o.y, -3.7]],
        None,
    )
    .unwrap();
    let screw = Screw::stationed(
        o,
        Vec3::Z.normalized().unwrap(),
        2.5,
        None,
        stations.to_vec(),
    )
    .unwrap();
    let sweep = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(line)),
        Extent1d::new(0.0, 1.0).unwrap(),
        screw,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

fn screw_of(s: &Surface) -> &Screw {
    let Surface::Procedural(p) = s else { panic!() };
    let Definition::Sweep(w) = p.definition() else {
        panic!()
    };
    let Motion::Screw(m) = w.motion() else {
        panic!()
    };
    m
}

#[test]
fn neighbouring_offset_flanks_keep_their_shared_physical_meridian() {
    let o = origin();
    let radial = Vec3::new(
        scx_num::fmath::cos(STATION),
        scx_num::fmath::sin(STATION),
        0.0,
    );
    let normal = Vec3::Z.cross(radial);
    let sources = [piece(&[0.0, STATION]), piece(&[STATION, 0.25])];
    // the two pieces' offsets continued (the pin's continued targets): one screw sweep of the
    // same offset generator over a turn past both
    let line = screw_line(&sources[0]).expect("a screw-swept line");
    let whole = piece(&[-0.2, 0.0, STATION, 0.25, 0.45]);
    for d in [-0.1, 0.1] {
        let made = sources.each_ref().map(|s| {
            offset_screwed(
                s,
                d,
                1e-6,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .expect("a screw")
        });
        let wall = offset_screwed(
            &whole,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .expect("a screw");
        let sep = Separator {
            targets: [screw_of(&made[0].surface), screw_of(&made[1].surface)],
            stored: [made[0].bound, made[1].bound],
            radial: Vec3::X,
            station: STATION,
            radii: [Ivl::from(8.7), Ivl::from(9.9)],
            tolerance: 1e-5,
            reach: 0.2,
        };
        let rail = meridian_rail(&line, d, &sep, &Stop::new())
            .unwrap()
            .expect("a rail");
        assert!(
            rail.bound + made[0].bound.max(made[1].bound) <= 1e-5,
            "{}",
            rail.bound
        );
        let domain = rail.curve.domain();
        for index in 0..=32 {
            let t = domain.min() + (domain.max() - domain.min()) * f64::from(index) / 32.0;
            let p = Point3::from_array(rail.curve.point(t, Approach::Below).unwrap());
            assert!((p - o).dot(normal).abs() <= 1e-12, "{p:?}");
            let foot = wall
                .surface
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            assert!(
                foot.foot().distance <= 1e-5,
                "{p:?} {}",
                foot.foot().distance
            );
        }
        for (t, radius) in [(domain.min(), 8.7), (domain.max(), 9.9)] {
            let p = Point3::from_array(rail.curve.point(t, Approach::Below).unwrap()) - o;
            assert!((p.dot(radial) - radius).abs() < 1e-10, "{p:?}");
        }
    }
}
