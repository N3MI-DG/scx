// Written for solidcorex. Apache-2.0.
//! SolidCraft's moved form shelled 0.8 mm in with no face open (row PF3365; the peer's input
//! of row PF3341): a closed body of 18 bicubic form patches, face 0's Ruled continuation
//! turning back on itself past its `v = 1` side. Under `Proofs::Prove` the offset is refused
//! `Unbounded` there before any fit (row PF3139); under `Proofs::Defer` the same check runs
//! before the sampled fit, which across that curve halved its cells towards the cap for more
//! than 17 minutes.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_offset::{Join, OffsetError, shell};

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

/// Both modes name the same cause at the same cell, outside face 0's own box: whether the
/// offset exists past the face is decided before the fit, whatever the fit's proof.
#[test]
fn the_moved_form_is_refused_where_its_continuation_turns_back_in_either_mode() {
    let proved = shelled(Proofs::Prove);
    let deferred = shelled(Proofs::Defer);
    let OffsetError::ContinuationUndefined { face, wall, cell } = &deferred else {
        panic!("{deferred:?}");
    };
    assert_eq!(*face, FaceId::from_raw(0), "{deferred:?}");
    assert!((wall.mm() - 0.8).abs() < 1e-12, "{deferred:?}");
    let (lo, hi) = (cell.min(), cell.max());
    assert!(
        !(lo.x >= 0.0 && lo.y >= 0.0 && hi.x <= 1.0 && hi.y <= 1.0),
        "{cell:?}"
    );
    assert_eq!(proved, deferred);
}
