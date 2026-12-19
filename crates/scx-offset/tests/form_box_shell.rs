// Written for solidcorex. Apache-2.0.
//! SolidCraft's unfitted form box shelled in (rows PF5743, PF5792): a 40 mm box cage evaluated
//! to six bicubic patches, closed, edges creased with star-point corners. The pin kernel
//! refuses every wall from 0.125 to 1 (`LoopGapUncertified`, deciding the loop's gap on its
//! implicit offsets in 0.3-7 s) and folds from 2 (`WallFolds`, largest 1.598375).
//!
//! scx decides the crease meets on the faces' implicit offsets before any net is fitted (the
//! pin's order, row PF5792): 0.25 and 0.5 are refused at their first crease without a fit
//! (before, every face's offset was fitted over its margin-grown Ruled continuation first,
//! which folds past the star corners: 25 s and 447 s under `Proofs::Sample`). 0.125 builds
//! (docs/12 `form-box-shell-loop-gap`, row PF5794). No time is asserted: the test runner times
//! each call.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_offset::{Join, JoinWhy, OffsetError, OffsetUnsupported, WallLimit, shell};

/// The box shelled by `wall` mm in, no face open, under `Proofs::Sample`.
fn shelled(wall: f64) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let body = scx_record::read_text(
        include_str!("data/form_box.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!((body.faces().len(), body.edges().len()), (6, 12));
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(&body, &[], Length::from_mm(-wall), Join::Extend, &mut cx).map(|d| d.body)
}

/// 0.25 and 0.5 in: a crease's meet on the implicit offsets does not settle, so the join is
/// refused there, before any face's net is fitted (as the pin refuses the loop's gap first).
#[test]
fn a_quarter_and_a_half_in_are_refused_at_the_crease_before_any_fit() {
    for wall in [0.25, 0.5] {
        let refused = shelled(wall).unwrap_err();
        assert!(
            matches!(
                refused,
                OffsetError::Unsupported(OffsetUnsupported::Join {
                    edge: Some(_),
                    why: JoinWhy::Crease,
                })
            ),
            "{wall}: {refused:?}"
        );
    }
}

/// An eighth in builds a solid of two shells (the box and its cavity), with no fault in a Full
/// check, of the
/// volume measured when it first built (before row PF5792, on nets fitted over each face's
/// whole margin): the meets decided on the implicit offsets are the same. The pin kernel
/// refuses this wall (docs/12 `form-box-shell-loop-gap`).
#[test]
fn an_eighth_in_builds() {
    let body = shelled(0.125).unwrap();
    assert_eq!(body.faces().len(), 12);
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid);
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // to 1e-6 of the measured value (no closed form: the patches are the cage's evaluation)
    assert!((v - 457.444_980).abs() < 5e-4, "{v}");
}

/// Two in: refused as too thin, the face folding at the pin's largest wall (`WallFolds`,
/// 1.598375 on the same body), the star-point corners' least radius.
#[test]
fn two_in_is_refused_at_the_pins_fold_room() {
    let refused = shelled(2.0).unwrap_err();
    let OffsetError::WallTooThin {
        room, asked, limit, ..
    } = refused
    else {
        panic!("{refused:?}");
    };
    assert_eq!(limit, WallLimit::Fold);
    assert!((asked.mm() - 2.0).abs() < 1e-12);
    assert!((room.mm() - 1.598_375).abs() < 5e-7, "{room:?}");
}
