// Written for solidcorex. Apache-2.0.
//! SolidCraft's moved form shelled 0.8 mm in with no face open (row PF3365; the peer's input
//! of row PF3341): a closed body of 18 bicubic form patches, face 0's Ruled continuation
//! turning back on itself past its `v = 1` side. Under `Proofs::Prove` the offset was refused
//! `Unbounded` there before any fit (row PF3139); under `Proofs::Defer` the same check runs
//! before the sampled fit, which across that curve halved its cells towards the cap for more
//! than 17 minutes. Since row PF5792 the creases are met on the faces' implicit offsets before
//! any net is fitted (the pin's order: `close_loop_gap` decides a loop's gap before
//! `replace_implicit_offsets` fits anything), and the crease at edge 13 does not settle there,
//! so both modes refuse at that crease before any fit reaches past face 0. The pin refuses this
//! shell too (offset normal folds, 13.7 s).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_offset::{Join, JoinWhy, OffsetError, OffsetUnsupported, shell};

/// The shell of the moved form by -0.8 mm under `proofs` (no time asserted: the test runner
/// times each call).
fn shelled(proofs: Proofs) -> OffsetError {
    let doc = Document::default();
    let body = scx_record::read_text(
        include_str!("data/moved_form_shell.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!((body.faces().len(), body.edges().len()), (18, 36));
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(&body, &[], Length::from_mm(-0.8), Join::Extend, &mut cx)
        .map(|d| d.body)
        .unwrap_err()
}

/// Both modes name the same cause at the same edge: the crease is decided on the exact
/// offsets before any fit, whatever the fit's proof (row PF5792).
#[test]
fn the_moved_form_is_refused_at_a_crease_before_any_fit_in_either_mode() {
    let proved = shelled(Proofs::Prove);
    let deferred = shelled(Proofs::Defer);
    assert!(
        matches!(
            deferred,
            OffsetError::Unsupported(OffsetUnsupported::Join {
                edge: Some(e),
                why: JoinWhy::Crease,
            }) if e == EdgeId::from_raw(13)
        ),
        "{deferred:?}"
    );
    assert_eq!(proved, deferred);
}
