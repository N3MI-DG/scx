// Written for solidcorex. Apache-2.0.
//! A per-feature check under Defer and Sample never takes a pair on an `Inherited` proof (row
//! PF3765, review F1): `boolean_proved` names two pieces of one operand's faces `Inherited`,
//! which stands on that operand's own check having passed the pair, but under Defer and Sample
//! that check (`scx_check::check_feature`) owed its untouched pairs rather than asking them.
//! The operand here crosses itself (the poking cavity of scx-check's `faces_cross`: the void
//! turned 45 degrees about z and pushed through the outer +x wall), and a slab cut across it
//! splits the crossing faces. Under Prove `check_feature` is `Scope::Full` and finds every
//! crossing; under Defer and Sample the crossings are found or their faces owed, never hidden
//! behind a clean or proved verdict.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::f64::consts::FRAC_PI_4;

use scx_boolean::{BooleanOp, boolean_proved};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, CrossProof, Document, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;
use scx_testkit::bodies::{Kind, generate};

/// How far the void's edge pokes through the wall: ten times the default accuracy, so `Scope::Full`
/// finds each crossing.
const POKE: f64 = 1e-4;

/// The cavity of seed 0 (outer box [0, 3]^3, void [1, 2]^3) with its void turned 45 degrees
/// about z round its centre and pushed along x until its vertical edge pokes `POKE` past the
/// outer wall at x = 3.
fn poking() -> Brep {
    let mut d = generate(Kind::Cavity, 0, 1).unwrap().draft;
    let points: Vec<(VertexId, Point3)> = d.vertices().map(|v| (v.id(), v.point())).collect();
    let inside = |p: Point3| [p.x, p.y, p.z].iter().all(|&c| c > 0.25 && c < 2.75);
    let inner_v: BTreeSet<VertexId> = points
        .iter()
        .filter(|(_, p)| inside(*p))
        .map(|(v, _)| *v)
        .collect();
    assert_eq!(inner_v.len(), 8);
    let inner_e: BTreeSet<EdgeId> = d
        .edges()
        .filter(|e| e.ends().iter().all(|v| inner_v.contains(v)))
        .map(scx_brep::Edge::id)
        .collect();
    let inner_f: BTreeSet<FaceId> = d
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .all(|lp| lp.uses.iter().all(|u| inner_e.contains(&u.edge)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(inner_f.len(), 6);
    let centre = Point3::new(1.5, 1.5, 1.5);
    let turn = Affine::rotation(centre, Vec3::new(0.0, 0.0, 1.0), FRAC_PI_4).unwrap();
    let reach = 1.5 + 0.5 * std::f64::consts::SQRT_2;
    let map = Affine::translation(Vec3::new(3.0 + POKE - reach, 0.0, 0.0)) * turn;
    for (v, p) in &points {
        if inner_v.contains(v) {
            d.vertex_mut(*v).unwrap().point = map.apply(*p);
        }
    }
    for e in &inner_e {
        let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(*e).unwrap().shape else {
            panic!("a cavity's edge is a curve");
        };
        *curve = curve.transformed(&map).unwrap().0;
    }
    for f in &inner_f {
        let rec = d.face_mut(*f).unwrap();
        rec.surface = rec.surface.transformed(&map).unwrap().0;
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A slab across the whole body, z 1.4 to 1.6: it cuts the outer wall and the void's side
/// faces, the ones that cross, into pieces two of one operand's faces.
fn slab() -> Brep {
    let frame = Frame::new(
        Point3::new(-1.0, -1.0, 1.4),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    block(&frame, [mm(5.0), mm(5.0), mm(0.2)], &Document::default())
        .unwrap()
        .body
}

fn with_cx<T>(b: &Brep, proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The faces of each crossing found.
fn crossing_faces(f: &Findings) -> BTreeSet<FaceId> {
    f.list
        .iter()
        .filter_map(|x| match *x {
            Finding::FacesCross { a, b, .. } => Some([a, b]),
            _ => None,
        })
        .flatten()
        .collect()
}

fn owed(f: &Findings) -> BTreeSet<FaceId> {
    f.unchecked
        .iter()
        .filter_map(|&(e, o)| match e {
            Entity::Face(x) if o == Owed::CrossPairs => Some(x),
            _ => None,
        })
        .collect()
}

#[test]
fn an_inherited_pair_is_owed_under_defer_and_sample() {
    let a = poking();
    let full_a = with_cx(&a, Proofs::Prove, |cx| {
        scx_check::check(&a, cx, Scope::Full).unwrap()
    });
    assert_eq!(crossing_faces(&full_a).len(), 5, "{:?}", full_a.list);

    let (body, proof): (Brep, CrossProof) = with_cx(&a, Proofs::Prove, |cx| {
        let (done, proof) = boolean_proved(&a, &slab(), BooleanOp::Subtract, cx).unwrap();
        (done.body, proof)
    });
    let cross = std::slice::from_ref(&proof);
    let full = with_cx(&body, Proofs::Prove, |cx| {
        scx_check::check(&body, cx, Scope::Full).unwrap()
    });
    let crossing = crossing_faces(&full);
    assert!(!crossing.is_empty(), "{:?}", full.list);

    // Prove: `check_feature` is `Scope::Full`.
    let prove = with_cx(&body, Proofs::Prove, |cx| {
        scx_check::check_feature(&body, &a, cross, cx).unwrap()
    });
    assert_eq!(prove.list, full.list);
    assert!(owed(&prove).is_empty());

    for proofs in [Proofs::Defer, Proofs::Sample] {
        let found = with_cx(&body, proofs, |cx| {
            scx_check::check_feature(&body, &a, cross, cx).unwrap()
        });
        assert!(!found.is_proved(), "{proofs:?}");
        // each crossing face is found crossing or owed, never hidden
        let seen: BTreeSet<FaceId> = crossing_faces(&found)
            .union(&owed(&found))
            .copied()
            .collect();
        assert!(
            crossing.is_subset(&seen),
            "{proofs:?}: {crossing:?} vs {seen:?}"
        );
    }
}
