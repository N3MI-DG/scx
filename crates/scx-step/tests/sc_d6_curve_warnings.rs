// Written for solidcorex. Apache-2.0.
//! SolidCraft `crates/kernel-solidcore/src/validation.rs::an_imported_part_failing_only_curve_warnings_is_cut_on_every_side`
//! and `a_part_failing_only_curve_warnings_can_be_cut_away_from_them` (solidcore#3653; row
//! `PF5057`, batch D6), restated over scx's STEP reader and its boolean.
//!
//! `curve_warnings_block.step` is a 12-face block cut from an imported part around one of its
//! B-spline edges, an edge SMLib's check flags only with warnings (near-kinks, slow and
//! zero-speed points, repeated control points). A 1 mm slab cut off each of its six sides, clear
//! of that edge and through the faces beside it, builds, takes material, and leaves the block
//! no less sound than it came in: the Full check finds nothing the part did not have. scx has
//! no warning-level curve tests (its check reports findings, and a zero-speed point on a curve
//! that is still the straight edge is no finding), so the pin's warnings-carried-over rule is
//! restated as "nothing new"; the pin's second test (a box whose straight edge is written as a
//! spline that stops at its middle) claims the same of a made part, and this file holds it on
//! the real one.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_p21::parse;
use scx_step::{ReadOptions, import};
use scx_testkit::bodies::made::block;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    run_under(Proofs::Prove, f)
}

fn run_under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

/// The kinds of the Full check's findings (their variant names) under `Proofs::Sample`,
/// SolidCraft's default, the body solid.
fn findings(b: &Brep, what: &str) -> Vec<String> {
    let r = run_under(Proofs::Sample, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.undecided.is_empty(), "{what}: {:?}", r.undecided);
    r.list
        .iter()
        .map(|f| {
            let text = format!("{f:?}");
            text.split([' ', '{', '(']).next().unwrap().to_string()
        })
        .collect()
}

/// Under `Proofs::Sample`, SolidCraft's default ("Certify geometry" off): under Prove the
/// part's own Full check stays undecided (faces 1 and 4's intersection, edge 5 against
/// itself), questions the pin never asks (row PF5138). The B-spline edge lies 2.2e-4 off the
/// R60 cylinder it bounds, so its pcurve there is fitted as under Prove (row PF5147): the
/// sampled fit's `2 s` would raise the edge, and three of the six cuts refused for it.
#[test]
fn an_imported_part_failing_only_curve_warnings_is_cut_on_every_side() {
    let text = include_str!("data/curve_warnings_block.step");
    let ex = parse(text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let mut imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let part = imp.built.remove(0).body;
    assert_eq!(part.faces().count(), 12);
    let had = findings(&part, "the part");
    let whole = vol(&part);
    let bx = run(|cx| scx_bodyq::tight_body_box(&part, cx)).unwrap();
    let (lo, hi) = (bx.min(), bx.max());
    let axes = [Axis::X, Axis::Y, Axis::Z];
    for (i, axis) in axes.into_iter().enumerate() {
        for top in [false, true] {
            let what = format!("axis {i} top {top}");
            let (mut from, mut to) = (
                [lo.x - 1.0, lo.y - 1.0, lo.z - 1.0],
                [hi.x + 1.0, hi.y + 1.0, hi.z + 1.0],
            );
            if top {
                from[i] = bx.max_at(axis) - 1.0;
            } else {
                to[i] = bx.min_at(axis) + 1.0;
            }
            let slab = run(|cx| {
                block(
                    &Frame::new(
                        Point3::new(from[0], from[1], from[2]),
                        Vec3::new(0.0, 0.0, 1.0),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap(),
                    [0, 1, 2].map(|k| Length::from_mm(to[k] - from[k])),
                    cx.doc,
                )
                .unwrap()
                .body
            });
            let cut = run_under(Proofs::Sample, |cx| {
                boolean(&part, &slab, BooleanOp::Subtract, cx)
            })
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
            let removed = whole - vol(&cut);
            assert!(removed > 0.0, "{what}: the slab cuts the block ({removed})");
            for f in findings(&cut, &what) {
                assert!(
                    had.contains(&f),
                    "{what}: a new finding {f} (the part had {had:?})"
                );
            }
        }
    }
}

/// The imported part (row `PF5138`). Its B-spline edge has slow and zero-speed points and
/// near-kinks, and the Full check's search of that edge against itself, a test the pin never
/// asks (its loop test pairs two different edges), ends at the precision on both of its faces.
/// Under `Proofs::Sample` the edge is owed (`Owed::OwnEdgeCross`), not undecided; under Prove
/// it stays undecided. The one curve finding is the same in both modes.
#[test]
fn the_part_s_own_edge_search_is_owed_under_sample_only() {
    let text = include_str!("data/curve_warnings_block.step");
    let ex = parse(text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let mut imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let part = imp.built.remove(0).body;
    let own = |u: &Undecided| matches!(u, Undecided::LoopsCross { a, b, .. } if a == b);
    let proved = run(|cx| scx_check::check(&part, cx, Scope::Full)).unwrap();
    let edges: Vec<_> = proved
        .undecided
        .iter()
        .filter_map(|u| match u {
            Undecided::LoopsCross { a, b, .. } if a == b => Some(*a),
            _ => None,
        })
        .collect();
    assert!(!edges.is_empty(), "{:?}", proved.undecided);
    assert!(proved.unchecked.is_empty(), "{:?}", proved.unchecked);
    let sampled = run_under(Proofs::Sample, |cx| {
        scx_check::check(&part, cx, Scope::Full)
    })
    .unwrap();
    assert_eq!(sampled.class, Class::Solid);
    assert!(sampled.undecided.is_empty(), "{:?}", sampled.undecided);
    assert!(!sampled.undecided.iter().any(own));
    for e in edges {
        assert!(
            sampled
                .unchecked
                .contains(&(Entity::Edge(e), Owed::OwnEdgeCross)),
            "{e:?}: {:?}",
            sampled.unchecked
        );
    }
    assert_eq!(proved.list.len(), sampled.list.len(), "{:?}", sampled.list);
}
