// Written for solidcorex. Apache-2.0.
//! `scx_check::faulty` (PF4877): the body it makes finishes and the check fails it by the
//! named finding, and only that one, under every scope; the body it starts from is clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::faulty::{EDGE_OFF_FACE_ZONES, EdgeOffFace, edge_off_face};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_testkit::bodies::{Kind, generate};

fn block(seed: u64) -> Brep {
    generate(Kind::Block, seed, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::default());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

#[test]
fn an_edge_lifted_off_its_face_fails_the_check_by_name() {
    for seed in 0..3 {
        let good = block(seed);
        let EdgeOffFace {
            body,
            edge,
            face,
            gap,
        } = edge_off_face(&good).unwrap();
        assert_eq!(
            gap.mm(),
            good.resolution().zone().mm() * EDGE_OFF_FACE_ZONES
        );
        for scope in [Scope::Import, Scope::Stitched, Scope::Feature, Scope::Full] {
            let clean = found(&good, scope);
            assert!(
                clean.is_clean(),
                "seed {seed} {scope:?}: the block itself: {:?} {:?}",
                clean.list,
                clean.undecided
            );
            let f = found(&body, scope);
            let [
                Finding::EdgeOffFace {
                    edge: e,
                    face: g,
                    gap: measured,
                    ..
                },
            ] = f.list[..]
            else {
                panic!("seed {seed} {scope:?}: {:?} {:?}", f.list, f.undecided);
            };
            assert_eq!((e, g), (edge, face), "seed {seed} {scope:?}");
            let lift = gap.mm();
            assert!(
                measured.lower() <= lift * (1.0 + 1e-9) && lift * (1.0 - 1e-9) <= measured.upper(),
                "seed {seed} {scope:?}: {measured:?} holds the lift {lift}"
            );
            assert!(
                f.undecided.is_empty(),
                "seed {seed} {scope:?}: {:?}",
                f.undecided
            );
        }
    }
}
