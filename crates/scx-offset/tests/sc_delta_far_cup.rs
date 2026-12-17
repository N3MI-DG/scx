// Written for solidcorex. Apache-2.0.
//! SolidCraft `crates/kernel-solidcore/tests/blend_definition_record.rs::issue_32292_fillet_small_shelled_cylinder_far_from_origin`
//! (row `PF5057`, batch D1): a small cylinder shelled open at its top and rounded on its outer
//! base edge, at the origin, far from it and tilted, passes the full check with the closed-form
//! volume.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn sound(case: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{case}: {r:?}");
}

/// The face of `b` whose surface holds `p` (within 1e-9) and nothing of which is farther
/// than `reach` from it: the cylinder's top cap.
fn face_at(b: &Brep, p: Point3, reach: f64) -> FaceId {
    b.faces()
        .find(|f| f.uses().all(|u| (u.start().point() - p).length() <= reach))
        .unwrap_or_else(|| panic!("no face at {p:?}"))
        .id()
}

/// The edge of `b` (not a seam) passing nearest `p` (within 1e-6).
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let all: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let mut fs = e.fins().map(|f| f.face);
            fs.next().is_none_or(|f0| fs.any(|f| f != f0))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let near = scx_bodyq::closest_to_point(b, &[], &all, p, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "no edge at {p:?}");
    let scx_brep::Entity::Edge(e) = near.member else {
        panic!("not an edge: {near:?}")
    };
    e
}

/// SolidCraft's `issue_32292_fillet_small_shelled_cylinder_far_from_origin`: a cylinder of
/// radius `r`, height `h`, shelled open at its top with the wall `w`, its outer base edge
/// rounded `rf`. A base round of radius `rf` on a cylinder of radius `r` takes the section
/// `A = rf^2 (1 - pi/4)` whose moment about the wall is `M = rf^3 (5/6 - pi/4)`, so by Pappus
/// `2 pi (r A - M)`; the cup is `pi r^2 h - pi (r - w)^2 (h - w)`.
#[test]
fn issue_32292_fillet_small_shelled_cylinder_far_from_origin() {
    let removed = |r: f64, rf: f64| {
        let area = rf * rf * (1.0 - PI / 4.0);
        let moment = rf * rf * rf * (5.0 / 6.0 - PI / 4.0);
        2.0 * PI * (r * area - moment)
    };
    let cup = |r: f64, h: f64, w: f64| PI * r * r * h - PI * (r - w) * (r - w) * (h - w);
    // the issue's closed form
    let issue = cup(0.2, 0.3, 0.05) - removed(0.2, 0.02);
    assert!((issue - 0.019_922_192_002_547_64).abs() < 1e-14, "{issue}");
    let far = Point3::new(100_000.0, -200_000.0, 50_000.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let (tilted, tilted_x) = (
        Vec3::new(1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0),
        Vec3::new(2.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0),
    );
    let z_x = Vec3::new(0.6, 0.8, 0.0);
    let cases = [
        (
            "origin",
            Point3::new(0.0, 0.0, 0.0),
            z,
            z_x,
            0.2,
            0.3,
            0.05,
            0.02,
        ),
        ("far", far, z, z_x, 0.2, 0.3, 0.05, 0.02),
        (
            "far_xy",
            Point3::new(100_000.0, -200_000.0, 0.0),
            z,
            z_x,
            0.2,
            0.3,
            0.05,
            0.02,
        ),
        ("far_tilted", far, tilted, tilted_x, 0.2, 0.3, 0.05, 0.02),
        ("far_smaller", far, z, z_x, 0.05, 0.08, 0.01, 0.005),
    ];
    for (case, base, axis, x, r, h, w, rf) in cases {
        let f = Frame::new(base, axis, x).unwrap();
        let cyl = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
            .unwrap()
            .body;
        let top = face_at(&cyl, base + axis * h, r * 1.001);
        let shelled = with_cx(|cx| scx_offset::shell(&cyl, &[top], mm(-w), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{case}: shell {e:?}"))
            .body;
        sound(&format!("{case} cup"), &shelled);
        let cup_vol = cup(r, h, w);
        assert!(
            (vol(&shelled) - cup_vol).abs() <= 1e-9 * cup_vol,
            "{case}: cup {} vs {cup_vol}",
            vol(&shelled)
        );
        let edge = edge_at(&shelled, base + x * r);
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(rf)),
            section: Section::Circle,
        };
        let rounded = with_cx(|cx| blend(&shelled, &[ask], cx))
            .unwrap_or_else(|e| panic!("{case}: round {e:?}"))
            .done
            .body;
        sound(case, &rounded);
        let (got, want) = (cup_vol - vol(&rounded), removed(r, rf));
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{case}: removed {got:.15} vs {want:.15}"
        );
    }
}
