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

/// The volume of the wall `t` mm thick shelled inward from this body, where `t` is under its
/// least radius of curvature on the inward side: Steiner's formula for the inner parallel body
/// of a closed smooth surface, `V(t) = A t - M t^2 + (4 pi / 3) t^3`, `A` the area and `M` the
/// integral of the mean curvature. `A` and `M` are solved from the pin's builds at 3 and 6 mm
/// (9214.494433 and 15236.108897, SolidCraft main bbb1e5b47b); the cubic then gives the pin's
/// builds at 0.25, 0.5, 2, 4 and 5 mm within 7e-4, and `A` is the body's area, 3679.04.
fn steiner(t: f64) -> f64 {
    let (a, m) = (3_679.043_029_519_489, 215.081_332_343_077_6);
    a * t - m * t * t + 4.0 / 3.0 * std::f64::consts::PI * t * t * t
}

/// The shell of `by` mm is a solid, Full clean (no finding; undecided only across its own
/// near-tangent edges), of the volume `steiner` gives; returns the volume.
fn builds_on_the_cubic(by: f64) -> f64 {
    let body = shelled(-by).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        r.class == scx_check::Class::Solid && r.list.is_empty(),
        "{by}: {r:?}"
    );
    // What the check leaves undecided is only where two faces meet at one of the twelve
    // near-tangent edges (0.1 degrees): the section of a pair across its own edge, one at most
    // per edge. Main's 2 mm shell (before row PF5741) leaves the same twelve; the input none.
    let shares_an_edge = |a: FaceId, b: FaceId| {
        body.edges().any(|e| {
            let f: Vec<FaceId> = e.uses().map(|u| u.face().id()).collect();
            f.contains(&a) && f.contains(&b)
        })
    };
    assert!(
        r.undecided.len() <= body.edges().len()
            && r.undecided.iter().all(|u| matches!(u,
                scx_check::Undecided::SsiRefused { a, b, .. } if shares_an_edge(*a, *b))),
        "{by}: {:?}",
        r.undecided
    );
    let v = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - steiner(by)).abs() < 1e-3,
        "{by}: {v} against {}",
        steiner(by)
    );
    v
}

/// SolidCraft's second ask, 0.95 of that room, builds (row PF5741). Its edges are tangent
/// sectors between two nets (normals within 0.11 degrees): their offsets cross at the edges'
/// images, within each face's box, so no face is grown past its sides. Grown by the wall, the
/// continuation past a star-point corner turned back on itself within half a millimetre of
/// the corner, and every wall from about 2.8 mm was refused there (`ContinuationUndefined`).
/// The pin refuses this wall on its own spline cusp ("not a closed solid"); the volume is the
/// cubic's, so the hint SolidCraft offers under a fold now builds.
#[test]
fn ninety_five_hundredths_of_the_room_builds() {
    let _ = builds_on_the_cubic(6.825_178);
}

/// The first wall refused before row PF5741, which the pin builds (9214.494433).
#[test]
fn three_millimetres_in_builds() {
    let _ = builds_on_the_cubic(3.0);
}

/// Five millimetres in, refused before row PF5741, builds the pin's volume (13541.780618,
/// SolidCraft main bbb1e5b47b on the same body), a check apart from the cubic's fit.
#[test]
fn five_millimetres_in_builds_the_pins_volume() {
    let v = builds_on_the_cubic(5.0);
    assert!((v - 13_541.780_618).abs() < 1e-3, "{v}");
}

/// The room's own upper bound at 7.3 (face 0's fold, 7.184398, unshifted: PF3342; the pin's
/// largest wall, 7.184398, too), and a wall that builds at 2.0, a solid of volume 6531.271.
#[test]
fn the_room_bounds_the_walls_that_build() {
    let e = shelled(-7.3).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { face: Some(f), room, asked, limit: WallLimit::Fold }
            if f == FaceId::from_raw(0)
                && (room.mm() - 7.184_398).abs() < 1e-5
                && (asked.mm() - 7.3).abs() < 1e-12),
        "{e:?}"
    );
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
