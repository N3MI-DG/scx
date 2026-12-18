// Written for solidcorex. Apache-2.0.
//! SolidCraft's folding form wall (row PF3139; SolidCraft's
//! `eval::form_offset::tests::a_wall_that_folds_says_which_fit_of_the_form_it_was_and_keeps_its_code`):
//! a closed body of six faces whose face 0 is a 19 x 19 bicubic wall, shelled inward with no
//! face open under `Proofs::Prove`, as SolidCraft asks it: first 12 mm, then 0.95 of the room
//! the first refusal names.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_offset::{Join, OffsetError, WallLimit, shell};

fn wall(doc: Document) -> Brep {
    scx_record::read_text(
        include_str!("data/folding_form_wall.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// The shell of the wall by `by` mm under `Proofs::Prove` (no time asserted: the test runner
/// times each call).
fn shelled(by: f64) -> Result<Brep, OffsetError> {
    shelled_within(by, Settings::new().budget)
}

/// [`shelled`] within a budget of `limit` units.
fn shelled_within(by: f64, limit: u64) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let body = wall(doc);
    let settings = Settings::new()
        .with_proofs(Proofs::Prove)
        .with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(&body, &[], Length::from_mm(by), Join::Extend, &mut cx).map(|d| d.body)
}

/// SolidCraft's first ask: 12 mm inward is more than the wall's room, the least radius of
/// curvature on the inward side of face 0 (the pin's room, 7.184398, too). A fold's room is
/// the wall at which it folds, an upper bound on any wall that builds (PF3342), unshifted: only
/// a collapsing face's room is shifted by two zones (PF3061).
#[test]
fn twelve_millimetres_in_is_too_thin_a_wall() {
    let e = shelled(-12.0).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { room, .. } if (room.mm() - 7.184_398).abs() < 1e-5),
        "{e:?}"
    );
}

/// The fold refuses before anything past the faces is read (row PF4465): the pin tests each
/// face's offset for a fold as it is made (`refuse_singular_or_folding_offset`), so the shell
/// asks face 0's fold first, ahead of the join's continuations ([`scx_offset`]'s `keeps_normal`
/// and the nets). Within 2000 units of budget it names the same room; before PF4465 the
/// continuations were read first and the same ask ran out of budget there (it needed between
/// 3000 and 10 000 units).
#[test]
fn twelve_millimetres_in_refuses_at_the_fold_before_the_continuations_are_read() {
    let e = shelled_within(-12.0, 2_000).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { face: Some(f), room, .. }
            if f == FaceId::from_raw(0) && (room.mm() - 7.184_398).abs() < 1e-5),
        "{e:?}"
    );
}

/// SolidCraft's second ask, 0.95 of that room: the face's own offset is clear of folds, but
/// the pin's Ruled continuation of the wall, which the meets need far past two of its sides,
/// turns back on itself there (its normal flips across a curve near `v = 0.04`), so the
/// offset is not defined over the fit's box. It is refused by that cause before any fit
/// (row PF3139: `ProceduralError::Unbounded`, the cause the fit would at last have ended
/// with), where the certified fit ran past 300 s. The pin refuses too, after 14 s:
/// its certified normal query reads no offset surface.
#[test]
fn ninety_five_hundredths_of_the_room_is_refused_where_the_continuation_turns_back() {
    let e = shelled(-6.825_178).unwrap_err();
    let OffsetError::ContinuationUndefined { face, wall, cell } = &e else {
        panic!("{e:?}");
    };
    assert_eq!(*face, FaceId::from_raw(0), "{e:?}");
    assert!((wall.mm() - 6.825_178).abs() < 1e-9, "{e:?}");
    // Not within the face's own box, [0, 1] x [0, 1].
    let (lo, hi) = (cell.min(), cell.max());
    assert!(
        !(lo.x >= 0.0 && lo.y >= 0.0 && hi.x <= 1.0 && hi.y <= 1.0),
        "{cell:?}"
    );
}

/// Walls between the fold's room and 2.7: the same cause at 5.0 (the wall is under the room,
/// so not `WallTooThin`, which names a wall at or past it), the room's own upper bound at
/// 7.3 (face 0's fold, 7.184398, unshifted: PF3342), and a wall that builds at
/// 2.0, a solid of volume 6531.271.
#[test]
fn the_room_bounds_the_walls_that_build_and_the_cause_past_it_is_named() {
    let e = shelled(-7.3).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { face: Some(f), room, asked, limit: WallLimit::Fold }
            if f == FaceId::from_raw(0)
                && (room.mm() - 7.184_398).abs() < 1e-5
                && (asked.mm() - 7.3).abs() < 1e-12),
        "{e:?}"
    );
    let e = shelled(-5.0).unwrap_err();
    assert!(
        matches!(e, OffsetError::ContinuationUndefined { face, wall, .. }
            if face == FaceId::from_raw(0) && (wall.mm() - 5.0).abs() < 1e-12),
        "{e:?}"
    );
    assert_eq!(e.name(), "offset_continuation_undefined");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
    let body = shelled(-2.0).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(&body, &mut cx, scx_check::Scope::Full).map(|r| r.class);
    assert!(matches!(class, Ok(scx_check::Class::Solid)), "{class:?}");
    let v = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 6531.271).abs() < 1e-3, "{v}");
}
