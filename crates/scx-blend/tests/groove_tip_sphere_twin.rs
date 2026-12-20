// Written for solidcorex. Apache-2.0.
//! Row `PF6006` (Brett's case-lab case `groove_tip_in_sphere`, `blend=round rims=both
//! nurbs=on`): a V-groove cut across the top of a sphere, both its rims rounded with 0.3, on
//! the solid's NURBS twin.
//!
//! The sphere has radius 10 about the origin. The groove is two half-spaces' meeting, planes at
//! 45 degrees either side of the vertical through the line `x = 0, z = 8`: its two rims on the
//! sphere meet in a tip at each end of that line, `(0, +-6, 8)`. At each tip the two rims'
//! rounds turn: both touch the sphere, their shared support, and meet tangentially where
//! their rails on it cross. The mitre is the ball touching the sphere and both planes from the
//! material's side, the pin's rail-rail intersection on its offset surfaces. Before, scx
//! solved it with unsigned distances and found the mirrored ball inside the groove, and the
//! round was refused (`blend_mitre`, the contact not traced).
//!
//! Truth: the pin builds the twin's round at 4163.664083836528 (6 faces), within what two
//! builds may differ by: the resolution (1e-5) each side over the rounds' faces, under the two
//! rims' length (circles of radius sqrt(100 - 32) < 8.3, so at most 2 x 2 pi x 8.3 < 105) times
//! a quarter turn of the round (pi/2 x 0.3 < 0.48): 2 x 1e-5 x 50 = 1e-3.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, RegionId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere less the groove, as the case builds it (`zA = 8`, `half = 45`).
fn grooved(proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(10.0), cx).unwrap().body;
        let (sn, c) = fmath::sin_cos(45f64.to_radians());
        let mut slab = |at: Point3, z: Vec3, x: Vec3| {
            let f = Frame::new(at, z, x).unwrap();
            block(&f, [mm(40.0), mm(30.0), mm(40.0)], cx).unwrap().body
        };
        let wa = slab(
            Point3::new(-40.0 * c, -15.0, 8.0 + 40.0 * sn),
            Vec3::new(sn, 0.0, c),
            Vec3::new(c, 0.0, -sn),
        );
        let wb = slab(
            Point3::new(0.0, -15.0, 8.0),
            Vec3::new(-sn, 0.0, c),
            Vec3::new(c, 0.0, sn),
        );
        let groove = boolean(&wa, &wb, BooleanOp::Intersect, cx).unwrap().body;
        boolean(&ball, &groove, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The rims: the edges between the sphere and a plane.
fn rims(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let kinds: Vec<bool> = e
                .fins()
                .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
                .collect();
            kinds.contains(&true) && kinds.contains(&false)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid_at(b: &Brep, p: Point3) -> bool {
    let c = scx_bodyq::classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
    matches!(c, PointClass::In(r) if r != RegionId::OUTSIDE)
}

#[test]
fn a_groove_tip_s_rounds_meet_on_the_sphere_s_nurbs_twin() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = grooved(proofs);
        let edges = rims(&body);
        // the two rims, the one on +x split by the sphere's seam (the meridian through +x)
        assert_eq!(edges.len(), 3, "{proofs:?}");
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(0.3)),
            section: Section::Circle,
        }];
        let out = with_cx(proofs, |cx| {
            blend_with(&twin, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
                .done
                .body
        });
        let found = with_cx(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{proofs:?}: {found:?}"
        );
        let v = vol(&out);
        assert!((v - 4_163.664_083_836_528).abs() <= 1e-3, "{proofs:?}: {v}");
        // the contact: at each tip the rounds' rails meet on the sphere, in the groove's
        // plane of symmetry, outside the groove's own tip (|y| > 6), not on the mirrored
        // ball's foot inside the groove (|y| about 4.96)
        for sign in [1.0, -1.0] {
            let x = out
                .vertices()
                .map(scx_brep::Vertex::point)
                .find(|p| {
                    p.x.abs() < 1e-6
                        && (p.to_vec().length() - 10.0).abs() < 1e-6
                        && sign * p.y > 6.0
                })
                .unwrap_or_else(|| panic!("{proofs:?}: no mitre vertex on the sphere at {sign}"));
            // the material left: just under the mitre's contact the solid stands; just over
            // the groove's tip, between the rounds, it is cut away
            assert!(
                solid_at(&out, Point3::ORIGIN + x.to_vec() * 0.999),
                "{proofs:?}: {x:?}"
            );
            assert!(
                !solid_at(&out, Point3::new(0.0, sign * 5.9, 8.05)),
                "{proofs:?}: {x:?}"
            );
        }
    }
}
