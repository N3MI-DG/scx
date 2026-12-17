// Written for solidcorex. Apache-2.0.
//! PF5276: a post (a cylinder of radius 10, `h` tall, about z from the origin) with a boss
//! embossed 1 out on its wall: the annular sector between radii 10 and 11, 0.4 rad wide about
//! -y, over `5 <= z <= 8` (SolidCraft's `emboss_on_a_cylinder_wall_keeps_the_cap_attachable`,
//! a 4 x 3 rectangle wrapped onto the wall, the post then made 24 tall). The union is the
//! post's wall with a hole 3 tall, the boss's four sides and its wall.
//!
//! At `h = 24` SolidCraft's coarse check chord (a hundredth of the vertices' box diagonal,
//! 0.29) lays the sampled plan's rows on the wall 8 apart, one through `z = 8`, the hole's top
//! edge: the row's lattice point at the hole's middle was not kept clear of the edge (the
//! crossings at the row and 3.2 either side of it miss a hole 3 tall whose top is on the row),
//! and the triangulation refused the wall, two points at one place. Every face now meshes in
//! every mode, at 20 tall as before and at 24.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{MeshTolerance, display_plan, face_index};
use scx_testkit::bodies::made::cylinder;

/// The post `h` tall with the boss on its wall.
fn embossed(h: f64) -> Brep {
    let doc = Document::default();
    let post = cylinder(
        &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body;
    let p = Point2::new;
    let section = Region::new(
        vec![
            Segment::line(p(10.0, 5.0), p(11.0, 5.0)),
            Segment::line(p(11.0, 5.0), p(11.0, 8.0)),
            Segment::line(p(11.0, 8.0), p(10.0, 8.0)),
            Segment::line(p(10.0, 8.0), p(10.0, 5.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // Revolved about the frame's y axis, z x x = (-x) x (-y) = +z, from -y.
    let about = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::X, -Vec3::Y).unwrap();
    let boss = revolve(
        &section,
        &about,
        Turn::Partial {
            from: -0.2,
            to: 0.2,
        },
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    boolean(&post, &boss, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The body's size as SolidCraft reads it: its vertices' box diagonal.
fn size(b: &Brep) -> f64 {
    let points: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
    let span = |coord: fn(&Point3) -> f64| {
        let (lo, hi) = points
            .iter()
            .map(coord)
            .fold((f64::MAX, f64::MIN), |(l, h), x| (l.min(x), h.max(x)));
        hi - lo
    };
    let (dx, dy, dz) = (span(|p| p.x), span(|p| p.y), span(|p| p.z));
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[test]
fn an_embossed_post_meshes_at_its_check_chord_in_every_mode() {
    let doc = Document::default();
    for h in [20.0, 24.0] {
        let b = embossed(h);
        let r = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(r.list.is_empty() && r.undecided.is_empty(), "h {h}: {r:?}");
        // The post, `100 pi h`, and the boss, `0.4 / 2 (11^2 - 10^2) 3 = 12.6`.
        let truth = 100.0 * core::f64::consts::PI * h + 12.6;
        let volume = scx_mass::volume(
            &b,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (volume - truth).abs() <= 1e-6 * truth,
            "h {h}: {volume} for {truth}"
        );
        assert_eq!(b.faces().count(), 8, "h {h}");
        // SolidCraft's check chord: a hundredth of the size.
        let s = size(&b);
        let chord = (0.01 * s).clamp(1e-3, 1.0);
        let spec = MeshTolerance { chord, angle: None }
            .spec(s, b.resolution())
            .unwrap();
        let slots = b
            .faces()
            .map(|f| face_index(f.id()).index() + 1)
            .max()
            .unwrap();
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let (plan, _) =
                display_plan(&b, &spec, proofs, &mut Budget::new(1 << 32), &Stop::new())
                    .unwrap_or_else(|e| panic!("h {h} {proofs:?}: {e}"));
            assert!(
                plan.unmeshed.is_empty(),
                "h {h} {proofs:?}: {:?}",
                plan.unmeshed
            );
            let with = plan
                .faces_with_triangles(slots)
                .iter()
                .filter(|&&f| f)
                .count();
            assert_eq!(with, 8, "h {h} {proofs:?}");
        }
    }
}
