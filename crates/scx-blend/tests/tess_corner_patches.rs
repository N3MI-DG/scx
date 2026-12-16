// Written for solidcorex. Apache-2.0.
//! PF3866: a cylinder (r 29.786, h 10) less a box 54.8 x 45.6 x 10 centred at z 11, every
//! edge of the pocket's floor (z = 6) rounded r 0.5. The round's eight corner patches are
//! rational splines closed to a point where two walls meet the floor, thin near it; the
//! proved mesher refused each (no bound on the normal's turn at the point), and the display
//! mesh showed a hole through the body. Meshed as SolidCraft asks for its display (its
//! `display_plan` call: the display angle, the body's size, a step budget), on the display
//! ladder's three starting chords and four halvings of each, under `Defer` and `Sample`
//! every face meshes, none lenient, and the mesh is closed with no fold; under `Prove` (slow
//! on these patches, PF3891) the coarsest rung likewise, but for the sliver folds at their
//! points (PF3932).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::face_surface;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_tess::{
    DISPLAY_ANGLE, DISPLAY_ANGLE_FLOOR, MESH_MIN_ANGLE, Mesh, MeshTolerance, display_plan, extent,
    face_id,
};
use scx_testkit::bodies::made;
use scx_testkit::mesh as oracle;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rounded() -> Brep {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cyl = made::cylinder(&frame, mm(29.786), mm(10.0), &doc)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-27.4, -22.8, 6.0), Vec3::Z, Vec3::X).unwrap();
    let pocket = made::block(&at, [mm(54.8), mm(45.6), mm(10.0)], &doc)
        .unwrap()
        .body;
    let mut cx = PlainCx::new();
    let body = boolean(&cyl, &pocket, BooleanOp::Subtract, &mut cx.cx(&doc))
        .unwrap()
        .body;
    // The pocket's floor: the one face whose vertices are all at z = 6.
    let mut edges: Vec<EdgeId> = Vec::new();
    for f in body.faces() {
        let at: Vec<Point3> = f
            .uses()
            .flat_map(|u| u.edge().ends().map(|v| body.vertex(v).unwrap().point()))
            .collect();
        if !at.is_empty() && at.iter().all(|p| (p.z - 6.0).abs() < 1e-9) {
            edges.extend(f.uses().map(|u| u.edge().id()));
        }
    }
    edges.sort();
    edges.dedup();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    blend(&body, &[ask], &mut cx.cx(&doc)).unwrap().done.body
}

fn adapt(mesh: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    }
}

/// The body's display mesh at `chord` under `proofs`, as SolidCraft asks for it: every face
/// meshed, none lenient, closed, no sliver, and no fold (proved, but PF3932's).
fn meshes_whole(body: &Brep, chord: f64, proofs: Proofs) {
    meshes_whole_at(body, chord, DISPLAY_ANGLE, proofs);
}

/// [`meshes_whole`] at the angle `angle`.
fn meshes_whole_at(body: &Brep, chord: f64, angle: f64, proofs: Proofs) {
    let tolerance = MeshTolerance {
        chord,
        angle: Some(angle),
    };
    let spec = tolerance.spec(extent(body), body.resolution()).unwrap();
    let (plan, stats) = display_plan(body, &spec, proofs, &mut Budget::new(1 << 32), &Stop::new())
        .unwrap_or_else(|e| panic!("{chord} {proofs:?}: {e:?}"));
    assert!(
        stats.unmeshed.is_empty() && stats.lenient.is_empty(),
        "{chord} {proofs:?}: unmeshed {:?} lenient {:?}",
        stats.unmeshed,
        stats.lenient
    );
    let v: Vec<oracle::Violation> =
        oracle::violations(&adapt(&plan.mesh), oracle::Limits::default())
            .into_iter()
            .filter(|x| !(proofs == Proofs::Prove && pole_sliver(body, &plan.mesh, chord, x)))
            .collect();
    assert!(v.is_empty(), "{chord} {proofs:?}: {v:?}");
}

/// Whether `fold` is two slivers folded on each other at a corner patch's point, which the
/// proved mesh keeps (PF3932): the pair of one face, each corner within `chord` of a vertex
/// of the face where its surface has no normal (a pole), each triangle's middle within the
/// angle floor of the surface (it bends less than the floor) and each side's middle within
/// the chord of it.
fn pole_sliver(body: &Brep, mesh: &Mesh, chord: f64, fold: &oracle::Violation) -> bool {
    let &oracle::Violation::Fold { a, b } = fold else {
        return false;
    };
    let face = mesh.face_of[a];
    if mesh.face_of[b] != face {
        return false;
    }
    let id = face_id(face);
    let fs = face_surface(body, id).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut off = |p: Point3| {
        fs.closest_point(p, None, &mut budget, &stop)
            .unwrap()
            .distance
            .mm()
    };
    let corners = |k: usize| mesh.triangles[k].map(|i| mesh.positions[i as usize]);
    let (ta, tb) = (corners(a), corners(b));
    let f = body.face(id).unwrap();
    let pole = f
        .uses()
        .flat_map(|u| u.edge().ends())
        .map(|v| body.vertex(v).unwrap().point())
        .find(|q| {
            ta.iter().chain(&tb).all(|p| (*p - *q).length() <= chord)
                && fs
                    .normal(
                        fs.closest_point(*q, None, &mut Budget::unlimited(), &Stop::new())
                            .unwrap()
                            .uv,
                    )
                    .unwrap()
                    .is_none()
        });
    if pole.is_none() {
        return false;
    }
    let floor = chord * DISPLAY_ANGLE_FLOOR;
    [ta, tb].iter().all(|t| {
        let mid = |p: Point3, q: Point3| p + (q - p) * 0.5;
        let centre = t[0] + ((t[1] - t[0]) + (t[2] - t[0])) * (1.0 / 3.0);
        off(centre) <= floor && (0..3).all(|k| off(mid(t[k], t[(k + 1) % 3])) <= chord)
    })
}

/// The display ladder's starting chords (Normal, Fine, Ultra on this body) and four halvings
/// of each.
const STARTS: [f64; 3] = [0.085, 0.0256, 0.0085];

#[test]
fn the_rounds_corner_patches_mesh_on_the_display_ladder() {
    let body = rounded();
    for start in STARTS {
        for k in 0..5 {
            let chord = start / f64::from(1 << k);
            for proofs in [Proofs::Defer, Proofs::Sample] {
                meshes_whole(&body, chord, proofs);
            }
        }
    }
}

#[test]
fn the_rounds_corner_patches_mesh_proved() {
    meshes_whole(&rounded(), STARTS[0], Proofs::Prove);
}

/// PF4069: SolidCraft's display ladder on this body, at its own chords and angles (its quality
/// steps, each finer than the last: the body's size over 16000 at 5 degrees, over 26667 at
/// 4.24 degrees). The disc's wall (r 29.786) was left out with `Defect(Refinement)`: its display
/// rows, the face's size apart along the rulings, stood in an isometric chart as bands many
/// chord steps tall, and the centroids ran fronts along them for 32 rounds.
#[test]
fn the_display_ladders_fine_steps_mesh_every_face() {
    let body = rounded();
    for (chord, angle) in [
        (0.007_362_819_021_448_782, 0.087_266_462_599_716_46),
        (0.004_417_691_412_869_269, 0.074_048_048_969_306_09),
    ] {
        for proofs in [Proofs::Defer, Proofs::Sample] {
            meshes_whole_at(&body, chord, angle, proofs);
        }
    }
}

/// PF4207: SolidCraft's mesh export of this body at its finest quality (a chord of 1e-5 of its
/// size, at least 1 µm: 0.001; no turning bound, shaped to [`MESH_MIN_ANGLE`]), through the
/// sampled display plan: every face meshed, closed, no fold, in fewer triangles than main's
/// 2209508 (221830). The disc's wall in an isometric chart with rows its size apart was left
/// out with `Defect(Refinement)`; squeezed along its rulings (PF4069) the shaping split rows
/// many steps long.
#[test]
fn the_finest_export_meshes_every_face() {
    let body = rounded();
    let size = extent(&body);
    let spec = MeshTolerance {
        chord: (size * 1e-5).max(1e-3),
        angle: None,
    }
    .spec(size, body.resolution())
    .unwrap()
    .with_min_angle(MESH_MIN_ANGLE)
    .unwrap();
    let (plan, stats) = display_plan(
        &body,
        &spec,
        Proofs::Sample,
        &mut Budget::new(1 << 32),
        &Stop::new(),
    )
    .unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let v = oracle::violations(&adapt(&plan.mesh), oracle::Limits::default());
    assert!(v.is_empty(), "{v:?}");
    let n = plan.mesh.triangles.len();
    assert!(n < 500_000, "{n} triangles");
}

/// PF4768: SolidCraft's whole display ladder on this body, as its viewport asks for it: each
/// quality's chord (its fraction of the body's size, 117.805 as SolidCraft measures it here)
/// and angle, then four refinement steps, each halving the chord and dividing the angle by
/// the square root of 2, down to Ultra's fourth step (chord 0.000736, angle 1.75 degrees).
/// Every step's sampled display (`Defer`, SolidCraft's) meshes every face, none lenient, and
/// so does `Sample` at Ultra's fourth step (the two take the same route at every other step).
/// SolidCraft gives up on a step whose sampled display takes past its 5 s budget; Ultra's
/// fourth step cost 20.8G instructions here against the pin's 7.6G at the same tolerance;
/// 13.4G once the sampled display stopped mending folds (PF4723).
#[test]
fn solidcrafts_display_ladder_meshes_every_face_at_every_refinement() {
    let body = rounded();
    let size: f64 = 117.805_104_343_180_5;
    let ladder = [(3e-3f64, 30.0f64), (1e-3, 20.0), (3e-4, 12.0), (1e-4, 7.0)];
    for (quality, (fraction, degrees)) in ladder.into_iter().enumerate() {
        for k in 0..=4 {
            let chord = size * fraction / f64::from(1u32 << k);
            let angle = (0..k).fold(degrees.to_radians(), |a, _| a / std::f64::consts::SQRT_2);
            let spec = MeshTolerance {
                chord,
                angle: Some(angle),
            }
            .spec(size, body.resolution())
            .unwrap();
            let finest = quality == 3 && k == 4;
            let modes: &[Proofs] = if finest {
                &[Proofs::Defer, Proofs::Sample]
            } else {
                &[Proofs::Defer]
            };
            for &proofs in modes {
                let (_, stats) = display_plan(
                    &body,
                    &spec,
                    proofs,
                    &mut Budget::new(1 << 32),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("chord {chord} angle {angle} {proofs:?}: {e:?}"));
                assert!(
                    stats.unmeshed.is_empty() && stats.lenient.is_empty(),
                    "chord {chord} angle {angle} {proofs:?}: unmeshed {:?} lenient {:?}",
                    stats.unmeshed,
                    stats.lenient
                );
            }
        }
    }
}

/// PF4723: SolidCraft's finest display step of this body (Ultra, refined 4 times: a chord of
/// 1e-4 of its size and 7 degrees, halved and over `sqrt 2` four times) through the sampled
/// display plan: every face meshed, none lenient, and the corner patches' folds kept as the
/// pin's display plan keeps them (`mesher::plan_face` reads no fold), named in
/// `folds_held`. Mended, each mend took a patch's whole triangulation again (11 times each, 13k
/// points), past SolidCraft's sampled time budget.
#[test]
fn the_finest_display_step_keeps_its_folds_unmended() {
    let body = rounded();
    // The body's size as SolidCraft measures it (as in the PF4768 ladder above).
    let size: f64 = 117.805_104_343_180_5;
    let tolerance = MeshTolerance {
        chord: size * 1e-4 / 16.0,
        angle: Some(7f64.to_radians() / 4.0),
    };
    let spec = tolerance.spec(size, body.resolution()).unwrap();
    let (_, stats) = display_plan(
        &body,
        &spec,
        Proofs::Sample,
        &mut Budget::new(1 << 32),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        stats.unmeshed.is_empty() && stats.lenient.is_empty(),
        "unmeshed {:?} lenient {:?}",
        stats.unmeshed,
        stats.lenient
    );
    assert!(!stats.folds_held.is_empty() && stats.folds_basis.is_some());
}
