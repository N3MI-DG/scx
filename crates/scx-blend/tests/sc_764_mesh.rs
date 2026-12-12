// Written for solidcorex. Apache-2.0.
//! PF3378: SolidCraft `blend_variable::tests::variable_radius_from_a_spline` measures the round
//! by the volume of a fine tessellation (`fine_volume`, chord 5e-4). At gate 764 the mesh at
//! that chord left one face out (a duplicate point where a boundary sample was moved onto a
//! crease, PF3190), so it read 5552.5 where the exact body is 5957.7. The round is the box
//! 10 x 20 x 30 less the cubic law (knots 0 0 0 0 .5 1 1 1 1, radii 2 2 6 3 0) on its top edge
//! x = 10, z = 30 from y = 0; 5957.718504743572 is the truth
//! (`sc_variable::variable_radius_from_a_spline`'s quadrature of the balls). Every chord from
//! 1e-4 to 1e-2 must mesh every face, to the truth within the chord times the body's area
//! (each triangle within the chord of its face).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_tess::{MeshTolerance, spec_for, tessellate};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(hi: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::block(&f, hi.map(mm), cx))
        .unwrap()
        .body
}

fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let near =
        scx_bodyq::closest_to_point(b, &[], &edges, q, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
    match near.member {
        Entity::Edge(e) => e,
        other => panic!("{q:?}: {other:?}"),
    }
}

fn vertex_at(b: &Brep, q: Point3) -> VertexId {
    b.vertices()
        .find(|v| (v.point() - q).length() < 1e-6)
        .unwrap()
        .id()
}

fn mesh_volume(b: &Brep, chord: f64) -> Result<f64, String> {
    let spec = spec_for(&MeshTolerance::chord(chord), b).map_err(|e| format!("{e:?}"))?;
    let m = tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new())
        .map_err(|e| format!("{e:?}"))?;
    Ok(m.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|k| m.positions[k as usize].to_vec());
            a.dot(b.cross(c)) / 6.0
        })
        .sum())
}

#[test]
fn the_spline_round_meshes_to_its_volume() {
    let b = block([10.0, 20.0, 30.0]);
    let from = vertex_at(&b, Point3::new(10.0, 0.0, 30.0));
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let radii = [2.0, 2.0, 6.0, 3.0, 0.0].map(mm);
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        3,
        &knots,
        &radii,
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![edge_at(&b, Point3::new(10.0, 10.0, 30.0))],
        size: Size::law(law),
        section: Section::Circle,
    };
    let f = with_cx(|cx| scx_blend::blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body;
    let want = 5_957.718_504_743_572;
    // The box's area bounds the round's: the round's face is shorter than the two it replaces.
    let area = 2.0 * (10.0 * 20.0 + 20.0 * 30.0 + 10.0 * 30.0);
    let mut bad = Vec::new();
    for chord in [1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2] {
        match mesh_volume(&f, chord) {
            Ok(v) if (v - want).abs() <= chord * area => {}
            Ok(v) => bad.push(format!("chord {chord}: mesh volume {v} against {want}")),
            Err(e) => bad.push(format!("chord {chord}: {e}")),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
