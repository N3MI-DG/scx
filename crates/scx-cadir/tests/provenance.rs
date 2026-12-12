// Written for solidcorex. Apache-2.0.
//! Export of bodies that are not certified (research 105 §5.3, PF3480/PF3474; the owner 12-12:
//! export indicates, never rejects). Both writers, scx-cadir's model and scx-step's file, write
//! a body whatever its records' basis, and hand back a `Provenance` counted per kind from the
//! written entities and nets, which a re-read of the output gives back from its `not
//! certified` line:
//!
//! - a certified body (a box, built under Prove): empty provenance, no line, the caller's own
//!   description lines only;
//! - Sampled records: the counts are `op::sampled_warnings`' per owed proof;
//! - Deferred records: the counts are `op::deferred`'s;
//! - a round built under `Proofs::Defer` (SolidCraft's slab): its blend nets are
//!   `NetProof::Deferred`, which the model writes with the estimate (`basis` set, never within
//!   aim) where it used to refuse `Unbounded`; each such face counts once beside its edges.
//!
//! There is no Decided basis yet (PF3301 adds it), so `decided` stays empty here.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{
    Cx, NoTrace, Outcome, Proofs, Scratch, Settings, WarningKind, deferred, sampled_warnings,
};
use scx_brep::{Brep, Document, EdgeId};
use scx_cadir::write::Provenance;
use scx_cadir::{Gaps, write};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_surface::blend::Section;
use scx_surface::{NetProof, Surface};

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    with_cx(Proofs::Prove, |cx| {
        scx_make::block(&at, [mm(2.0), mm(3.0), mm(4.0)], cx)
            .unwrap()
            .body
    })
}

fn rec(basis: Basis) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(2.0e-6)).unwrap(),
        basis,
    })
}

/// `b` with the first face's use bounds and the first edge's and vertex's records `basis`, as
/// a ported method building them records them (the producer of `scx-brep`'s sampled tests).
fn marked(b: &Brep, basis: Basis) -> Brep {
    let f = b.faces().next().unwrap().id();
    let e = b.edges().next().unwrap().id();
    let v = b.vertices().next().unwrap().id();
    let mut d = b.edit();
    for u in d
        .face_mut(f)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        u.bound = Some(rec(basis));
    }
    d.edge_mut(e).unwrap().accuracy = Some(rec(basis));
    d.vertex_mut(v).unwrap().accuracy = Some(rec(basis));
    d.finish(&Document::default()).unwrap().0
}

/// The STEP file's description lines and provenance, `caller` the caller's own lines.
fn step(b: &Brep, caller: &[&str]) -> (Vec<String>, Provenance, String) {
    let mut opts = WriteOptions::default();
    opts.description = caller.iter().map(|s| (*s).to_owned()).collect();
    let w = with_cx(Proofs::Prove, |cx| {
        write_bodies("part", &[Body::new("body", b)], &opts, cx)
    })
    .unwrap();
    let (file, provenance) = w.into_parts();
    // re-read: the text parsed, its header's lines
    let lines = scx_p21::parse(&file.text)
        .unwrap()
        .exchange
        .header
        .file_description()
        .unwrap()
        .description;
    (lines, provenance, file.text)
}

/// The model's description lines and provenance; the model reads back.
fn cadir(b: &Brep) -> (Vec<String>, Provenance, scx_cadir::Written) {
    let w = with_cx(Proofs::Prove, |cx| write(b, cx)).unwrap();
    let (model, provenance) = w.clone().into_parts();
    let read = with_cx(Proofs::Prove, |cx| {
        scx_cadir::read(&model, Gaps::AsWritten, cx)
    })
    .unwrap();
    assert_eq!(read.bodies.len(), 1);
    assert!(
        read.bodies[0].outcome.is_ok(),
        "{:?}",
        read.bodies[0].outcome
    );
    (model.description, provenance, w)
}

fn count(owed: impl IntoIterator<Item = Owed>) -> BTreeMap<Owed, usize> {
    let mut m = BTreeMap::new();
    for o in owed {
        *m.entry(o).or_default() += 1;
    }
    m
}

fn sampled_counts(b: &Brep) -> BTreeMap<Owed, usize> {
    count(sampled_warnings(b).into_iter().map(|w| match w.kind {
        WarningKind::Sampled { owed } => owed,
        k => panic!("{k:?}"),
    }))
}

#[test]
fn a_certified_body_exports_with_no_provenance_and_no_line() {
    let b = block();
    let (lines, p, _) = step(&b, &["a caller's line"]);
    assert!(p.is_certified(), "{p:?}");
    assert_eq!(p, Provenance::default());
    assert_eq!(lines, ["a caller's line"]);
    assert_eq!(Provenance::read(&lines), None);
    let (lines, p, w) = cadir(&b);
    assert!(p.is_certified(), "{p:?}");
    assert!(lines.is_empty(), "{lines:?}");
    assert!(w.approximations.is_empty());
}

#[test]
fn a_sampled_body_exports_and_says_so() {
    let b = marked(
        &block(),
        Basis::Sampled {
            owed: Owed::RibTrace,
        },
    );
    let want = sampled_counts(&b);
    assert!(!want.is_empty());
    let (lines, p, _) = step(&b, &["mine"]);
    assert!(!p.is_certified());
    assert_eq!(p.sampled, want);
    assert!(p.deferred.is_empty() && p.decided.is_empty() && p.export.is_empty());
    assert_eq!(lines[0], "mine");
    assert_eq!(lines.len(), 2, "{lines:?}");
    assert!(
        lines[1].starts_with("not certified: sampled rib_trace "),
        "{lines:?}"
    );
    assert_eq!(Provenance::read(&lines), Some(p.clone()));
    let (lines, q, _) = cadir(&b);
    assert_eq!(q, p);
    assert_eq!(Provenance::read(&lines), Some(q));
}

#[test]
fn a_deferred_body_exports_and_says_so() {
    let b = marked(
        &block(),
        Basis::Deferred {
            owed: Owed::PcurveEdgeGap,
        },
    );
    let want = count(deferred(&b).into_iter().map(|(_, o)| o));
    assert!(!want.is_empty());
    let (lines, p, _) = step(&b, &[]);
    assert_eq!(p.deferred, want);
    assert!(p.sampled.is_empty() && p.decided.is_empty() && p.export.is_empty());
    assert_eq!(lines.len(), 1, "{lines:?}");
    assert!(lines[0].starts_with("not certified: deferred pcurve_edge_gap "));
    assert_eq!(Provenance::read(&lines), Some(p.clone()));
    let (lines, q, _) = cadir(&b);
    assert_eq!(q, p);
    assert_eq!(Provenance::read(&lines), Some(q));
}

/// SolidCraft's slab (scx-blend's `round_on_earlier_round` data) rounded under `Proofs::Defer`.
fn deferred_round() -> Brep {
    let text = include_str!("../../scx-blend/tests/data/round_on_earlier_round.txt");
    let slab =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(1)],
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    with_cx(Proofs::Defer, |cx| {
        blend_with(&slab, &[ask], &opts, cx).unwrap().body().clone()
    })
}

#[test]
fn a_deferred_net_is_written_with_its_estimate() {
    let b = deferred_round();
    let nets: Vec<(f64, Basis)> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.proof() {
                NetProof::Deferred { estimate, basis } => Some((estimate, basis)),
                _ => None,
            },
            _ => None,
        })
        .collect();
    assert!(!nets.is_empty(), "the round under Defer has a deferred net");
    let mut want = count(deferred(&b).into_iter().map(|(_, o)| o));
    for (_, basis) in &nets {
        *want.entry(basis.deferred().unwrap()).or_default() += 1;
    }
    // the model: written (no Unbounded), each net with its estimate, never within aim
    let (lines, p, w) = cadir(&b);
    assert_eq!(p.deferred, want);
    assert_eq!(p.unbounded, 0);
    let estimated: Vec<_> = w
        .approximations
        .iter()
        .filter(|a| a.basis.is_some())
        .collect();
    assert_eq!(estimated.len(), nets.len());
    for a in estimated {
        assert!(!a.within_aim);
        assert!(
            nets.iter()
                .any(|(e, basis)| *e == a.bound && Some(*basis) == a.basis)
        );
    }
    assert_eq!(Provenance::read(&lines), Some(p.clone()));
    // the file: the same counts
    let (lines, q, _) = step(&b, &[]);
    assert_eq!(q.deferred, p.deferred);
    assert_eq!(Provenance::read(&lines), Some(q));
}
