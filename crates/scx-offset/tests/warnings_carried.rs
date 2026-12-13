// Written for solidcorex. Apache-2.0.
//! An offset made of steps keeps every step's warnings (row PF3482): a feature thinner than
//! the resolution that a step removes is named by its `FeatureRemoved` warning in the result's
//! report, not only by the record on the body. Each test takes one composing route with a
//! step under the resolution inside it: a step's tread raised to within half a zone of its
//! top (`step_landing`), which lands on the top with a warning on the riser.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Removal, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{extrude_xy, face_at, fillet, mm, polygon, sound, with_cx};

/// An L-section bar 10 deep: a floor 20 wide at `y = 10`, its left half raised by a riser 3
/// zones tall; with its tread, its riser and the tread's raise that leaves half a zone.
fn step() -> (Brep, FaceId, FaceId, f64) {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * zone, 5.0]);
    (b, tread, riser, 2.5 * zone)
}

/// The faces `warnings` name as removed (collapsed).
fn removed(made: &scx_brep::op::Done<scx_offset::Offset>) -> Vec<Entity> {
    made.report
        .warnings
        .iter()
        .filter(|w| {
            w.kind
                == WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                }
        })
        .map(|w| w.entity)
        .collect()
}

/// A round on the bar's far bottom edge, its end face asked with the tread: the round is
/// carried (taken off, the faces moved, made again: `blends::follow`) and the move lands the
/// tread. The move's warning on the riser reaches the result.
#[test]
fn the_move_under_a_carried_round_keeps_its_warning() {
    let (bar, _, _, d) = step();
    let b = fillet(&bar, &[[20.0, 0.0, 5.0]], 1.0);
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * d / 2.5, 5.0]);
    let end = face_at(&b, [20.0, 5.0, 5.0]);
    let made =
        with_cx(|cx| offset_faces(&b, &[(tread, mm(d)), (end, mm(d))], Join::Extend, cx)).unwrap();
    sound("round", &made.body);
    assert_eq!(
        removed(&made),
        vec![Entity::Face(riser)],
        "{:?}",
        made.report
    );
    assert_eq!(made.body.removed().len(), 1, "{:?}", made.body.removed());
}
