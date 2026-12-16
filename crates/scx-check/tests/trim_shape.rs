// Written for solidcorex. Apache-2.0.
//! The trim pass of `check` (row `R10K1`, the pin's `assert_valid` tests 11 and 13 on each
//! use's UV trim) on a testkit block: a use whose pcurve turns sharply in a small bump is found
//! under `Scope::Full` only, and a block's own pcurves are clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, UseGeom};
use scx_check::{CheckError, Finding, Findings, Scope, TrimFault};
use scx_curve::Curve2;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::{Kind, generate};

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

fn trims(f: &Findings) -> Vec<&Finding> {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::TrimShape { .. }))
        .collect()
}

/// The quadratic on `interval` that keeps the line `l`'s parameter (control points at its
/// Greville abscissae), among knots `w` apart about the middle, but for one control point
/// moved `h` aside.
fn bump(
    l: &scx_curve::Line2,
    interval: scx_num::extent1d::Extent1d,
    w: f64,
    h: f64,
) -> NurbsCurve<2> {
    let (a, b) = (interval.min(), interval.max());
    let m = 0.5 * (a + b);
    let knots = vec![a, a, a, m - 2.0 * w, m - w, m, m + w, m + 2.0 * w, b, b, b];
    let dir = l.direction();
    let pts = (0..knots.len() - 3)
        .map(|i| {
            let g = 0.5 * (knots[i + 1] + knots[i + 2]);
            let q = l.point(g);
            let off = if g == m - 0.5 * w { h } else { 0.0 };
            [q.x - dir.y * off, q.y + dir.x * off]
        })
        .collect();
    NurbsCurve::<2>::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap()
}

/// A block's first use, its line pcurve replaced by a quadratic that keeps the line's
/// parameter (control points at the line's Greville abscissae) but for one control point
/// moved `H` aside, among knots `W` apart: a bump below the edge's allowance in height whose
/// radius in (u, v), about `W^2 / 2H`, is below the tolerance. Under `Full` it is `Sharp`
/// there, Sampled and owing `TrimShape`; under `Import` there is no trim finding. The
/// unchanged block has none.
#[test]
fn a_sharp_bump_in_a_pcurve_is_found_under_full_only() {
    const W: f64 = 2e-5;
    const H: f64 = 4e-6;
    let clean = finish(generate(Kind::Block, 0, 1).unwrap().draft);
    assert_eq!(trims(&found(&clean, Scope::Full)), Vec::<&Finding>::new());

    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let f = d.faces().next().unwrap().id();
    let u = &mut d.face_mut(f).unwrap().loops[0].uses[0];
    let UseGeom::Pcurve {
        curve: Curve2::Line(l),
        interval,
    } = &u.geom
    else {
        panic!("a block's use is a line");
    };
    let (a, b) = (interval.min(), interval.max());
    let m = 0.5 * (a + b);
    let bumped = bump(l, *interval, W, H);
    u.geom = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(bumped)),
        interval: *interval,
    };
    let edge = u.edge;
    let body = finish(d);

    assert_eq!(trims(&found(&body, Scope::Import)), Vec::<&Finding>::new());
    let full = found(&body, Scope::Full);
    let got = trims(&full);
    assert!(!got.is_empty(), "{:?}", full.list);
    for x in got {
        let Finding::TrimShape {
            face,
            edge: e,
            fault,
            at,
            value,
            tol,
            basis,
        } = x
        else {
            unreachable!()
        };
        assert_eq!((*face, *e, *fault), (f, edge, TrimFault::Sharp), "{x:?}");
        assert!((m - 2.0 * W..=m + 2.0 * W).contains(at), "{x:?}");
        assert!(value < tol, "{x:?}");
        assert_eq!(
            *basis,
            Basis::Sampled {
                owed: Owed::TrimShape
            }
        );
    }
}

/// `trim_shape` (one pcurve offered in place of a use's, as the cusp heal asks of each trim
/// fit): on the unchanged block's first use, the bump of the test above is read as `Full`
/// reads it once installed (the same findings), and the same quadratic with no bump passes.
#[test]
fn a_pcurve_offered_in_place_of_a_use_is_read_as_the_check_reads_it_there() {
    const W: f64 = 2e-5;
    const H: f64 = 4e-6;
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let f = d.faces().next().unwrap().id();
    let (l, interval) = match &d.face_mut(f).unwrap().loops[0].uses[0].geom {
        UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval,
        } => (*l, *interval),
        _ => panic!("a block's use is a line"),
    };
    let clean = finish(d.clone());
    let face = clean.face(f).unwrap();
    let u = face.loops().next().unwrap().uses().next().unwrap();
    let mut budget = scx_num::budget::Budget::unlimited();
    let stop = Stop::new();
    let offered = |c: &NurbsCurve<2>, budget: &mut scx_num::budget::Budget| {
        scx_check::trim_shape(u, c, interval, budget, &stop).unwrap()
    };
    assert_eq!(
        offered(&bump(&l, interval, W, 0.0), &mut budget),
        Vec::new()
    );
    let sharp = offered(&bump(&l, interval, W, H), &mut budget);
    assert!(!sharp.is_empty());
    assert!(budget.used() > 0);

    d.face_mut(f).unwrap().loops[0].uses[0].geom = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(bump(&l, interval, W, H))),
        interval,
    };
    let full = found(&finish(d), Scope::Full);
    assert_eq!(trims(&full), sharp.iter().collect::<Vec<_>>());
}

/// `b` checked under `scope` and `proofs` with `budget` units, in `scratch`.
fn checked_in(
    b: &Brep,
    scratch: &mut Scratch,
    scope: Scope,
    proofs: Proofs,
    budget: Option<u64>,
) -> Result<Findings, CheckError> {
    let doc = Document::with_resolution(b.resolution());
    let mut settings = Settings::new().with_proofs(proofs);
    if let Some(limit) = budget {
        settings = settings.with_budget(limit);
    }
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope)
}

/// Bodies with NURBS trims (row PF4571's memo): the block's first use as the quadratic with
/// no bump (it passes) and with the bump (`Sharp`).
fn nurbs_trimmed() -> Vec<(&'static str, Brep)> {
    const W: f64 = 2e-5;
    const H: f64 = 4e-6;
    let made = |h: f64| {
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        let f = d.faces().next().unwrap().id();
        let u = &mut d.face_mut(f).unwrap().loops[0].uses[0];
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval,
        } = &u.geom
        else {
            panic!("a block's use is a line");
        };
        let trim = bump(l, *interval, W, h);
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(trim)),
            interval: *interval,
        };
        finish(d)
    };
    vec![("smooth", made(0.0)), ("bump", made(H))]
}

const PROOFS: [Proofs; 3] = [Proofs::Prove, Proofs::Defer, Proofs::Sample];

/// The trim readings kept in the scratch give the cold answer, in each proofs mode and under
/// `Full` and `Feature`, with one scratch across them all, and a second check adds no entry.
#[test]
fn a_warm_trim_check_gives_the_cold_answer() {
    for (what, b) in nurbs_trimmed() {
        let mut warm = Scratch::default();
        for scope in [Scope::Full, Scope::Feature] {
            for proofs in PROOFS {
                let cold = checked_in(&b, &mut Scratch::default(), scope, proofs, None);
                let first = checked_in(&b, &mut warm, scope, proofs, None);
                let kept = warm.len();
                let again = checked_in(&b, &mut warm, scope, proofs, None);
                assert_eq!(
                    warm.len(),
                    kept,
                    "{what} {scope:?} {proofs:?}: the second check hits"
                );
                assert_eq!(cold, first, "{what} {scope:?} {proofs:?}");
                assert_eq!(cold, again, "{what} {scope:?} {proofs:?}");
            }
        }
        assert!(!warm.is_empty(), "{what}: nothing kept");
    }
}

/// A kept reading charges its recorded work: at every limit the warm check gives the cold
/// one's answer, running out where the cold one does.
#[test]
fn a_warm_trim_check_runs_out_where_the_cold_one_does() {
    for (what, b) in nurbs_trimmed() {
        let full = checked_in(
            &b,
            &mut Scratch::default(),
            Scope::Full,
            Proofs::Sample,
            None,
        )
        .unwrap()
        .spent
        .work;
        let mut warm = Scratch::default();
        checked_in(&b, &mut warm, Scope::Full, Proofs::Sample, None).unwrap();
        let step = (full / 40).max(1);
        for limit in (0..=full).step_by(step as usize).chain([full]) {
            let cold = checked_in(
                &b,
                &mut Scratch::default(),
                Scope::Full,
                Proofs::Sample,
                Some(limit),
            );
            let hot = checked_in(&b, &mut warm, Scope::Full, Proofs::Sample, Some(limit));
            assert_eq!(cold, hot, "{what} limit {limit}");
        }
    }
}

/// A scratch filled by one body gives each other body its cold answer: the bumped block's
/// readings are kept, then the smooth block (the same faces, one trim another) is checked in
/// that scratch, and the bumped block again.
#[test]
fn a_scratch_filled_by_one_body_gives_another_its_cold_answer() {
    let bodies = nurbs_trimmed();
    let mut warm = Scratch::default();
    checked_in(&bodies[1].1, &mut warm, Scope::Full, Proofs::Sample, None).unwrap();
    for (what, b) in &bodies {
        let cold = checked_in(
            b,
            &mut Scratch::default(),
            Scope::Full,
            Proofs::Sample,
            None,
        );
        let hot = checked_in(b, &mut warm, Scope::Full, Proofs::Sample, None);
        assert_eq!(cold, hot, "{what}");
    }
}
