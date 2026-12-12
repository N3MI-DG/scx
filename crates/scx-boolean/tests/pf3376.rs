// Written for solidcorex. Apache-2.0.
//! SolidCraft's weld tack cut back by its plate (row `PF3376`), with the operands its
//! `weld_build::tests::tacks_build_from_their_record` and
//! `weld_motion_tests::tacks_follow_their_stem_and_plate_read_back` tests hand the kernel
//! (written by `scx_record::write_text`). The dome is the unit ball mapped to an ellipsoid
//! whose pole lies a rounding past the plate's end face; the plate is the same block in both.
//! Both cuts refused with `Loops` (the pcurve writer refused a traced loop) once a loop closed
//! by a join was shut to the bit (PF3055).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::Stop;

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The cut as SolidCraft runs it: proved, with its budget.
fn cut(dome: &Brep, plate: &Brep) -> Brep {
    let doc = Document::default();
    let settings = Settings::new()
        .with_budget(1 << 30)
        .with_proofs(Proofs::Prove);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(dome, plate, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    body
}

#[test]
fn the_tack_dome_is_cut_back_by_its_plate() {
    let plate = read(include_str!("data/pf3376/plate.txt"));
    cut(&read(include_str!("data/pf3376/build-dome.txt")), &plate);
}

#[test]
fn the_moved_tack_dome_is_cut_back_by_its_plate() {
    let plate = read(include_str!("data/pf3376/plate.txt"));
    cut(&read(include_str!("data/pf3376/motion-dome.txt")), &plate);
}
