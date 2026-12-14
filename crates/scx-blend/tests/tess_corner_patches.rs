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
    DISPLAY_ANGLE, DISPLAY_ANGLE_FLOOR, Mesh, MeshTolerance, display_plan, extent, face_id,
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
    let tolerance = MeshTolerance {
        chord,
        angle: Some(DISPLAY_ANGLE),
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
