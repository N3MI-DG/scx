// Written for solidcorex. Apache-2.0.
//! The decision site `DecisionSite::MarchCert` in the Boolean (row PF3302; research 104 SP-S3
//! option (c), research 105 §6.1): its twin. A NURBS sphere less an analytic one goes through
//! the general intersector's march. Under `Proofs::Prove` and `Proofs::Defer` every span is
//! proved and nothing is decided; under `Proofs::Sample` the march takes its spans by the
//! pin's span test (`SurfaceIntersector::test_span_accuracy`), and the result records
//! `Basis::Decided` owing `Owed::MarchCert` on the section it traced. Both build the same
//! faces, Full-check clean, at the closed form's volume.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, decided};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;
use scx_testkit::ssi_truth::sphere_lens_volume;

fn ball(c: [f64; 3], r: f64) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::sphere(&f, Length::from_mm(r), &Document::default())
        .unwrap()
        .body
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// `body` with every face rewritten as the NURBS image of its surface over the face's uv box
/// (as `tests/nurbs.rs`'s twin).
fn nurbs(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().unwrap();
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .unwrap();
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(a: &Brep, b: &Brep, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

fn full(body: &Brep, label: &str) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{label}: {:?}", found.undecided);
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The site's twin (named in `Owed::MarchCert`'s doc): the Prove arm under Prove and Defer,
/// unmarked; the sampled arm under Sample only, its decided mark on the traced section's edge,
/// listed by `op::decided`. Each answer is the unit sphere less the lens of the sphere one unit
/// along x, Full-check clean, with the same faces.
#[test]
fn the_march_decides_its_spans_under_sample_only() {
    let (a, b) = (nurbs(&ball([0.0; 3], 1.0)), ball([1.0, 0.0, 0.0], 1.0));
    let want = 4.0 / 3.0 * PI - sphere_lens_volume(1.0, 1.0, 1.0);
    let proved = run(&a, &b, Proofs::Prove);
    for (proofs, sampled) in [
        (Proofs::Prove, false),
        (Proofs::Defer, false),
        (Proofs::Sample, true),
    ] {
        let label = format!("{proofs:?}");
        let out = run(&a, &b, proofs);
        full(&out, &label);
        assert_eq!(out.faces().count(), proved.faces().count(), "{label}");
        assert_eq!(out.edges().count(), proved.edges().count(), "{label}");
        let v = volume(&out);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "{label}: {v} against {want}"
        );
        let marks = decided(&out);
        if !sampled {
            assert!(marks.is_empty(), "{label}: {marks:?}");
            continue;
        }
        // Other decision sites the stage forks (the contact's CoincidenceCheck) may mark
        // their own entities under Sample; the march's marks are its branches' edges.
        let marches: Vec<_> = marks
            .iter()
            .filter(|(_, o)| *o == Owed::MarchCert)
            .collect();
        assert!(!marches.is_empty(), "{label}: no branch decided: {marks:?}");
        for (entity, _) in marches {
            let Entity::Edge(e) = *entity else {
                panic!("{label}: a vertex decided {entity:?}");
            };
            let r = out.edge(e).unwrap().accuracy().unwrap();
            assert_eq!(
                r.basis.decided(),
                Some(Owed::MarchCert),
                "{label}: {:?}",
                r.basis
            );
        }
    }
}
