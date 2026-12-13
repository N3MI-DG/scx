// Written for solidcorex. Apache-2.0.
//! A lump parted from a body it touched along a line keeps no slit (row `PF3770`).
//!
//! A 100 x 100 x 10 slab and a cylinder of radius 20 standing beside it, `z` -10 to 20,
//! its wall on the slab's face `x = 50` along one line (SolidCraft's
//! `a_face_attachment_follows_its_face_into_the_piece_a_join_splits_off` at d = 40). The
//! union is two solids sharing the line's edge of four fins (PF3404): the cylinder's side
//! face runs on across the line and uses its edge twice, out and back on one pcurve, the
//! slab's faces parting the two uses. [`Brep::part`] of either lump removes the other's
//! faces; the edge then bounds nothing but that one face on both sides, a slit
//! ([`scx_check::Finding::Slit`], PF3668), where the lump alone has no edge at all. The part
//! takes it out: the cylinder is its three faces again, every check clean, and the slab is
//! the slab. With the cylinder's seam on the line the edge is a seam (its uses a period
//! apart) and stays.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn slab() -> Brep {
    let f = Frame::new(Point3::new(-50.0, -50.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    made::block(
        &f,
        [100.0, 100.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cylinder beside the slab, its frame's `x` (where its seam lies) along `seam`.
fn cylinder(seam: Vec3) -> Brep {
    let f = Frame::new(Point3::new(70.0, 0.0, -10.0), Vec3::Z, seam).unwrap();
    made::cylinder(
        &f,
        Length::from_mm(20.0),
        Length::from_mm(30.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn clean(b: &Brep, what: &str) {
    for scope in [Scope::Feature, Scope::Full] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = check(b, &mut cx, scope).unwrap();
        assert!(found.list.is_empty(), "{what} {scope:?}: {:?}", found.list);
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges a face of `b` uses twice.
fn used_twice(b: &Brep) -> usize {
    b.faces()
        .map(|f| {
            let mut e: Vec<_> = f.uses().map(|u| u.edge().id()).collect();
            e.sort();
            e.windows(2).filter(|w| w[0] == w[1]).count()
        })
        .sum()
}

/// Each lump of the union of the slab and the cylinder (seam along `seam`), in both orders:
/// the cylinder's part is its three faces with only its own seam's `seams` edges used twice,
/// the slab's part the slab's volume, both clean under Feature and Full.
fn parts_are_clean(seam: Vec3, seams: usize, what: &str) {
    let doc = Document::default();
    let (s, c) = (slab(), cylinder(seam));
    for (x, y, order) in [(&s, &c, "slab cyl"), (&c, &s, "cyl slab")] {
        let body = union(x, y);
        let what = format!("{what} {order}");
        assert_eq!(body.lumps().count(), 2, "{what}");
        assert_eq!(
            body.edges().filter(|e| e.fins().len() == 4).count(),
            1,
            "{what}"
        );
        for r in body.lumps() {
            let (part, _) = body.part(&[r], &doc).unwrap();
            let v = volume(&part);
            let what = format!("{what} part {r:?}");
            clean(&part, &what);
            if (v - 12_000.0 * PI).abs() <= 1e-9 * v {
                assert_eq!(part.faces().count(), 3, "{what}");
                assert_eq!(used_twice(&part), seams, "{what}: the seam alone");
            } else {
                assert!((v - 100_000.0).abs() <= 1e-9 * v, "{what}: volume {v}");
                assert_eq!(used_twice(&part), 0, "{what}");
            }
        }
    }
}

/// The SolidCraft case: the seam off the line (at `+x`, the far side), the line a slit
/// once the slab is parted away; taken out.
#[test]
fn a_cylinder_parted_from_a_slab_it_touched_along_a_line_keeps_no_slit() {
    parts_are_clean(Vec3::X, 1, "seam +x");
}

/// The seam on the line (at `-x`): the edge is the cylinder's seam, a period apart in its
/// face, and stays as the seam, in three edges (cut where the slab's top and bottom met it).
#[test]
fn a_cylinder_whose_seam_was_the_touch_line_keeps_its_seam() {
    parts_are_clean(-Vec3::X, 3, "seam -x");
}
