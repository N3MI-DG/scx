// Written for solidcorex. Apache-2.0.
//! Rounds on a post cut across by a cylinder (row PF5460, a user's `cylinder_intersect`): a
//! cylinder of radius 10 and height 20 on +z, cut by a cylinder of radius 10 along +y
//! through `(10, *, 15)`. The two walls meet in one smooth curve from the top cap's corners
//! `(10 - sqrt 75, +-sqrt(100 - (10 - sqrt 75)^2), 20)` down through `(10, 0, 5)`. Made with its
//! seam at +x, the post's seam ruling would end on that curve at `(10, 0, 5)`; the Boolean
//! puts it on the free ruling at 180 degrees instead (`scx-boolean`'s `seam_off`), where a
//! post made with its seam at -x has it anyway. So the two bodies are one, and so are their
//! rounds.
//!
//! - The cut's curve, picked on either half, is one edge, and its round (radius 2, the
//!   user's) is one face: five faces, the volume of the round on the post made with its seam
//!   at -x (to 1e-6 relative), Full clean with nothing undecided under both proof settings.
//! - The top rim, which the moved seam now splits at `(-10, 0, 20)` as any cylinder's seam
//!   splits its rim, is picked as one tangent chain of its two arcs and rounds (radius 1)
//!   as on the post made with its seam at -x, Full clean.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_bodyq::{ChainAngles, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The post cut across, its seam made toward `seam` (+x or -x).
fn cut_post(seam: f64, proofs: Proofs) -> Brep {
    with(proofs, |cx| {
        let post = made::cylinder(
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(seam, 0.0, 0.0)).unwrap(),
            mm(10.0),
            mm(20.0),
            cx.doc,
        )
        .unwrap()
        .body;
        let cutter = made::cylinder(
            &Frame::new(Point3::new(10.0, -15.0, 15.0), Vec3::Y, Vec3::X).unwrap(),
            mm(10.0),
            mm(30.0),
            cx.doc,
        )
        .unwrap()
        .body;
        boolean(&post, &cutter, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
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

fn full_clean(b: &Brep, proofs: Proofs, tag: &str) {
    let found = with(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty(),
        "{tag} {proofs:?}: {found:?}"
    );
}

/// The tangent chain of the edge nearest `at`.
fn chain_at(body: &Brep, at: Point3) -> Vec<EdgeId> {
    let found = pick_at(
        body,
        &[at],
        EntityKind::Edge,
        mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let edge = match found
        .first()
        .unwrap()
        .iter()
        .min_by(|a, b| a.distance.total_cmp(&b.distance))
        .map(|n| n.entity)
    {
        Some(Entity::Edge(e)) => e,
        other => panic!("no edge at {at:?}: {other:?}"),
    };
    let mut chain = tangent_edge_chain(
        body,
        &[edge],
        &[],
        ChainAngles::one(2f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    chain.edges.sort_unstable();
    chain.edges.dedup();
    chain.edges
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with(proofs, |cx| blend(body, &[ask], cx)).unwrap()
}

/// A point of the cut's curve on the post's wall at `x` (in `(0, 10)`), on the side `y`
/// takes: `y = +-sqrt(100 - x^2)`, `z = 15 - sqrt(20 x - x^2)` (the lower branch).
fn on_curve(x: f64, side: f64) -> Point3 {
    Point3::new(
        x,
        side * (100.0 - x * x).sqrt(),
        15.0 - (20.0 * x - x * x).sqrt(),
    )
}

#[test]
fn the_cut_picked_on_either_half_rounds_as_one_face() {
    for proofs in PROOFS {
        let clear = cut_post(-1.0, proofs);
        let body = cut_post(1.0, proofs);
        full_clean(&body, proofs, "cut");
        let reference = {
            let edges = chain_at(&clear, on_curve(3.039, -1.0));
            assert_eq!(edges.len(), 1, "{proofs:?}: the seam at -x");
            round(&clear, edges, 2.0, proofs)
        };
        let v0 = vol(&reference.done.body);
        for side in [-1.0, 1.0] {
            // the user's pick, (3.039, -9.527, 7.821), and its mirror
            let edges = chain_at(&body, on_curve(3.039, side));
            assert_eq!(edges.len(), 1, "{proofs:?} side {side}: one edge");
            let done = round(&body, edges, 2.0, proofs);
            let b = &done.done.body;
            assert_eq!(done.made.len(), 1, "{proofs:?} side {side}: one round face");
            assert_eq!(b.faces().count(), 5, "{proofs:?} side {side}");
            let v = vol(b);
            assert!(
                (v - v0).abs() <= 1e-6 * v0,
                "{proofs:?} side {side}: {v} against {v0}"
            );
            full_clean(b, proofs, "round");
        }
    }
}

#[test]
fn the_top_rim_split_by_the_moved_seam_rounds_as_one_chain() {
    for proofs in PROOFS {
        let at = Point3::new(-10.0 * 0.5f64.sqrt(), 10.0 * 0.5f64.sqrt(), 20.0);
        let rounded: Vec<f64> = [-1.0, 1.0]
            .into_iter()
            .map(|seam| {
                let body = cut_post(seam, proofs);
                let edges = chain_at(&body, at);
                assert_eq!(edges.len(), 2, "{proofs:?} seam {seam}: the rim's two arcs");
                let done = round(&body, edges, 1.0, proofs);
                full_clean(&done.done.body, proofs, "rim round");
                vol(&done.done.body)
            })
            .collect();
        assert!(
            (rounded[0] - rounded[1]).abs() <= 1e-6 * rounded[0],
            "{proofs:?}: {rounded:?}"
        );
    }
}
