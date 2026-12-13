// Written for solidcorex. Apache-2.0.
//! PF3640: a ball nicked by the corner of a box (six faces) meshes at a display's chord. The
//! box's corner edge runs just inside the ball, so the ball's face is a strip over it 0.03 mm
//! deep; at a chord past that depth the strip's chord between the edge's two ends is the edge
//! itself, and the ball's face splits it rather than lie on the edge.

#![allow(clippy::unwrap_used, missing_docs)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_plan, plan};
use scx_testkit::bodies::made::{block, sphere};

/// The ball of `centre` and `radius` less the box from `min` to `max` (SolidCraft's
/// `box_solid(min, max)` and `boolean(.., Cut)`).
fn cut(centre: [f64; 3], radius: f64, min: [f64; 3], max: [f64; 3]) -> Option<Brep> {
    let doc = Document::default();
    let at = |p: [f64; 3]| Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at(centre), Length::from_mm(radius), &doc)
        .ok()?
        .body;
    let size = [max[0] - min[0], max[1] - min[1], max[2] - min[2]].map(Length::from_mm);
    let bar = block(&at(min), size, &doc).ok()?.body;
    let mut p = PlainCx::new();
    Some(
        boolean(&ball, &bar, BooleanOp::Subtract, &mut p.cx(&doc))
            .ok()?
            .body,
    )
}

/// SolidCraft's case, its proptest's doubles as printed (exact).
fn solidcraft() -> Brep {
    cut(
        [14.938670915913058, 13.171055926570212, 22.792862182703146],
        9.104281534836868,
        [10.966927336824401, 5.007326404301019, 0.0],
        [13.966927336824401, 8.007326404301019, 23.864512514165163],
    )
    .unwrap()
}

/// The diagonal of the box of the body's vertices (SolidCraft's `Body::size`).
fn size(b: &Brep) -> f64 {
    let mut ps = b.vertices().map(scx_brep::Vertex::point);
    let first = ps.next().unwrap();
    let (lo, hi) = ps.fold((first, first), |(lo, hi), p| {
        (
            Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        )
    });
    (hi - lo).length()
}

/// SolidCraft's coarse chord: a hundredth of the body, between 1 µm and 1 mm.
fn coarse(b: &Brep) -> f64 {
    (0.01 * size(b)).clamp(1e-3, 1.0)
}

/// Every face of `b` has triangles in its display plan and its plan at `chord` (the plan's
/// crack check holds), whatever the proofs.
fn meshes(b: &Brep, chord: f64, angle: Option<f64>) -> Result<(), String> {
    let spec = MeshTolerance { chord, angle }
        .spec(size(b), b.resolution())
        .unwrap();
    let slots = b.faces().map(|f| f.id().index() + 1).max().unwrap();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let (p, _) = display_plan(b, &spec, proofs, &mut Budget::new(1 << 32), &Stop::new())
            .map_err(|e| format!("display_plan {chord} {angle:?} {proofs:?}: {e:?}"))?;
        let with = p.faces_with_triangles(slots).iter().filter(|&&h| h).count();
        if !p.unmeshed.is_empty() || with != b.faces().count() {
            return Err(format!("display_plan {chord} {proofs:?}: {:?}", p.unmeshed));
        }
    }
    let (m, stats) = plan(b, &spec, &mut Budget::new(1 << 32), &Stop::new())
        .map_err(|e| format!("plan {chord} {angle:?}: {e:?}"))?;
    let with = m.faces_with_triangles(slots).iter().filter(|&&h| h).count();
    if !stats.unmeshed.is_empty() || with != b.faces().count() {
        return Err(format!("plan {chord}: {:?}", stats.unmeshed));
    }
    Ok(())
}

#[test]
fn solidcraft_ball_less_box_meshes_at_its_coarse_chord() {
    let b = solidcraft();
    assert_eq!(b.faces().count(), 6);
    meshes(&b, coarse(&b), None).unwrap();
}

/// Finer than the strip's depth (the edge's chord is split anyway), about it, and coarser,
/// with and without a display's turn angle.
#[test]
fn solidcraft_ball_less_box_meshes_at_every_chord() {
    let b = solidcraft();
    for chord in [0.01, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.0] {
        meshes(&b, chord, None).unwrap();
        meshes(
            &b,
            chord,
            Some(MeshTolerance::display(chord).angle.unwrap()),
        )
        .unwrap();
    }
}

/// The case's inputs moved by up to 5e-5 (the triage's 300 draws all cracked at chords 0.1 to
/// 0.25): each cut that builds meshes at those chords and at its coarse chord.
#[test]
fn ball_less_box_meshes_when_moved() {
    let mut seed = 12345u64;
    let mut rnd = move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    };
    let mut built = 0;
    for _ in 0..40 {
        let mut v = [
            14.9387, 13.1711, 22.7929, 9.10428, 10.9669, 5.0073, 3.0, 3.0, 23.8645,
        ];
        for x in &mut v {
            *x += rnd() * 1e-4;
        }
        let min = [v[4], v[5], 0.0];
        let Some(b) = cut(
            [v[0], v[1], v[2]],
            v[3],
            min,
            [min[0] + v[6], min[1] + v[7], v[8]],
        ) else {
            continue;
        };
        built += 1;
        for chord in [0.1, 0.18, 0.25, coarse(&b)] {
            meshes(&b, chord, None).unwrap_or_else(|e| panic!("{v:?}: {e}"));
        }
    }
    assert!(built >= 30, "{built} of 40 cuts built");
}
