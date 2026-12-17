// Written for solidcorex. Apache-2.0.
//! PF5275: an upright cylinder less a cross cylinder whose wall touches the upright one's wall
//! at one point (SolidCraft's kernel `boolean_identity_on_tangent_primitives`, seed 169). The
//! edge between the two walls turns sharply beside the touching point, and each wall cut the
//! corner there by the same triangle. The mend that splits such a chord in one face was
//! skipped where a sampled plan keeps a face as its capped refinement leaves it, so the
//! sampled display plan (SolidCraft's validity plan) refused the sound body as `Doubled`.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_plan, face_index};
use scx_testkit::bodies::made::cylinder;

/// SolidCraft's seam angle: its circles start this far round from the frame's x axis.
const SEAM: f64 = 0.6131;

/// Upright: r 7.5, h 17.5 from (15, 17.5, 20) up +Z. Cross: r 5, h 30 from (12.5, 15, 22.5)
/// along +Y; its wall touches the upright one's at (7.5, 17.5, 22.5).
const UPRIGHT: f64 = PI * 7.5 * 7.5 * 17.5;
const CROSS: f64 = PI * 5.0 * 5.0 * 30.0;
const TOUCH: Point3 = Point3::new(7.5, 17.5, 22.5);

/// The upright cylinder `op` the cross one, Full-checked, and its volume.
fn touching(doc: Document, op: BooleanOp) -> (Brep, f64) {
    let (s, c) = scx_num::fmath::sin_cos(SEAM);
    // As SolidCraft frames them: x turned from world X toward Y; from -X toward +Z.
    let f = Frame::new(Point3::new(15.0, 17.5, 20.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let a = cylinder(&f, Length::from_mm(7.5), Length::from_mm(17.5), &doc)
        .unwrap()
        .body;
    let f = Frame::new(
        Point3::new(12.5, 15.0, 22.5),
        Vec3::Y,
        Vec3::new(-c, 0.0, s),
    )
    .unwrap();
    let b = cylinder(&f, Length::from_mm(5.0), Length::from_mm(30.0), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = boolean(&a, &b, op, &mut cx).unwrap().body;
    let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    // The cut's two lobes meet at the touching point alone, a true pinch: its one finding
    // (the non-manifold build rule, 12-12/12-15). The others are clean.
    match op {
        BooleanOp::Subtract => match found.list[..] {
            [Finding::VertexNotManifold { vertex, pieces: 2 }] => {
                let at = out.vertex(vertex).unwrap().point();
                assert!((at - TOUCH).length() < 1e-9, "{at:?}");
            }
            _ => panic!("{op:?}: {:?}", found.list),
        },
        _ => assert!(found.is_clean(), "{op:?}: {:?}", found.list),
    }
    assert!(found.undecided.is_empty(), "{op:?}: {:?}", found.undecided);
    let v = scx_mass::volume(
        &out,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (out, v)
}

#[test]
fn a_cylinder_less_a_cross_one_touching_its_wall_meshes_in_every_mode() {
    let doc = Document::default();
    let (cut, v_cut) = touching(doc, BooleanOp::Subtract);
    let (_, v_both) = touching(doc, BooleanOp::Intersect);
    let (_, v_either) = touching(doc, BooleanOp::Union);
    // The pieces add up: A = (A - B) + (A n B) and A u B = A + B - (A n B).
    assert!(
        (v_cut + v_both - UPRIGHT).abs() < 1e-6 * UPRIGHT,
        "{v_cut} {v_both}"
    );
    assert!(
        (v_either - (UPRIGHT + CROSS - v_both)).abs() < 1e-6 * UPRIGHT,
        "{v_either}"
    );
    let faces = cut.faces().count();
    assert_eq!(
        faces, 6,
        "the upright's wall and caps; the cross one's wall in two, its cap"
    );
    let slots = cut
        .faces()
        .map(|f| face_index(f.id()).index() + 1)
        .max()
        .unwrap();
    let size = cut.bounding_box().unwrap().size().length();
    // SolidCraft's validity plan (a hundredth of the size, sampled) and a display's.
    for chord in [0.01 * size, 0.001 * size] {
        let spec = MeshTolerance { chord, angle: None }
            .spec(size, cut.resolution())
            .unwrap();
        for mode in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let (plan, _) =
                display_plan(&cut, &spec, mode, &mut Budget::new(1 << 32), &Stop::new())
                    .unwrap_or_else(|e| panic!("{mode:?} chord {chord}: {e}"));
            assert!(
                plan.unmeshed.is_empty(),
                "{mode:?} chord {chord}: {:?}",
                plan.unmeshed
            );
            let with = plan
                .faces_with_triangles(slots)
                .iter()
                .filter(|&&b| b)
                .count();
            assert_eq!(with, faces, "{mode:?} chord {chord}");
        }
    }
}
