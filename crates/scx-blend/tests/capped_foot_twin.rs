// Written for solidcorex. Apache-2.0.
//! Row `PF6388`: the foot of a low box on a ball, as nets, rounded past the box's own height:
//! the rounds stop at the top's plane, as on the analytic body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The ball's radius, and the box's rise over it.
const R: f64 = 10.0;
const RISE: f64 = 0.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A context that keeps nets as nets.
fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The NURBS twin of the ball at the origin and a `w` by `d` box standing on it, its top `RISE`
/// over the ball's, and the edges where they meet.
fn twin(w: f64, d: f64, proofs: Proofs) -> (Brep, Vec<EdgeId>) {
    let solid = with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let half = w.hypot(d) / 2.0;
        let bottom = (R * R - half * half).sqrt() - 1.0;
        let at = Point3::new(-0.5 * w, -0.5 * d, bottom);
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let b = block(&f, [w, d, R + RISE - bottom].map(mm), cx)
            .unwrap()
            .body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    });
    let on_ball = |f| matches!(solid.face(f).unwrap().surface(), Surface::Sphere(_));
    let edges = solid
        .edges()
        .filter(|e| {
            let on: Vec<bool> = e.fins().map(|f| on_ball(f.face)).collect();
            on.len() == 2 && on[0] != on[1]
        })
        .map(scx_brep::Edge::id)
        .collect();
    (scx_bodyq::nurbs_twin(&solid, &[]).unwrap().body, edges)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The round of `r` at the foot of a `w` by `d` box: a valid body of the closed form's volume.
fn capped(w: f64, d: f64, r: f64, truth: f64, proofs: Proofs) {
    let (body, edges) = twin(w, d, proofs);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{w} x {d}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{w} x {d}, {proofs:?}: {found:?}"
    );
    // a round's net stands within the resolution (1e-5) of its surface over some 30 mm2
    let v = vol(&out);
    assert!(
        (v - truth).abs() < 3e-4,
        "{w} x {d}, {proofs:?}: {v} against {truth}"
    );
}

/// A 2 by 8 box, round 1: only the middles of the long rounds pass the top. The volume is the
/// closed form of the rounds mitred at the uprights and kept under the top's plane, by
/// quadrature (as the analytic body's rows `PF6346` and `PF5763` take it).
#[test]
fn a_foot_round_on_nets_past_a_low_box_s_top_is_capped_by_it() {
    capped(2.0, 8.0, 1.0, 4_204.226_831_932_7, Proofs::Sample);
}

/// The same under Prove.
#[test]
fn a_foot_round_on_nets_past_a_low_box_s_top_is_capped_by_it_in_prove() {
    capped(2.0, 8.0, 1.0, 4_204.226_831_932_7, Proofs::Prove);
}
