// Written for solidcorex. Apache-2.0.
//! Row `PF3794`: a shortened edge's piece ([`crate::points::Shortened`]) is held by another
//! record only where that record stands within the piece's reach of its place. Two distinct
//! removals on one face pair are two records: a record elsewhere on the same pair (or a
//! touch's sliver elsewhere along the same edge) does not hold the piece, whose bound it does
//! not cover.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::build::{Place, shortened_held as held};
use crate::geom::Side;
use crate::points::Shortened;

/// `a`'s edge 4, of `a`'s faces 1 and 2, its crossings on `b`'s faces 7 and 8, merged at
/// `(20, 20, 0)` within the reach `1e-5`.
fn short() -> Shortened {
    Shortened {
        side: Side::A,
        edge: EdgeId::from_raw(4),
        at: Point3::new(20.0, 20.0, 0.0),
        crossed: vec![FaceId::from_raw(7), FaceId::from_raw(8)],
        reach: 1e-5,
    }
}

fn faces() -> Vec<FaceId> {
    vec![FaceId::from_raw(1), FaceId::from_raw(2)]
}

/// A record on the edge's face 1 and the crossed face 7: one at the piece's place holds it,
/// one at the pair's other end (10 away, its own removal) does not.
#[test]
fn a_record_on_the_same_pair_holds_the_piece_only_at_its_place() {
    let pair = [FaceId::from_raw(1), FaceId::from_raw(7)];
    let none = BTreeMap::new();
    let here = Place::Ball(Point3::new(20.0, 20.0 - 4e-6, 0.0), 2e-6);
    assert!(held(&short(), &faces(), &[], &[(pair, here)], &none));
    let there = Place::Ball(Point3::new(20.0, 10.0, 0.0), 2e-6);
    assert!(!held(
        &short(),
        &faces(),
        &[],
        &[(pair, there.clone())],
        &none
    ));
    // Both on the pair: the one at the place holds it.
    let here = Place::Ball(Point3::new(20.0, 20.0, 1e-6), 0.0);
    assert!(held(
        &short(),
        &faces(),
        &[],
        &[(pair, there), (pair, here)],
        &none
    ));
}

/// A record by its pieces: held where a piece's box stands within the reach of the place,
/// not where every piece of the pair lies elsewhere, and never by a piece with no box read.
#[test]
fn a_record_by_its_pieces_holds_the_piece_only_where_a_box_reaches_it() {
    let pair = [FaceId::from_raw(2), FaceId::from_raw(8)];
    let (near, far, unread) = (
        FaceId::from_raw(30),
        FaceId::from_raw(31),
        FaceId::from_raw(32),
    );
    let mut boxes = BTreeMap::new();
    boxes.insert(
        near,
        Extent3d::from_corners(
            Point3::new(19.0, 20.0 + 5e-6, -1.0),
            Point3::new(20.0 - 5e-6, 21.0, 1.0),
        )
        .unwrap(),
    );
    boxes.insert(
        far,
        Extent3d::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(5.0, 5.0, 5.0)).unwrap(),
    );
    let at_far = Place::Pieces(vec![far, unread]);
    assert!(!held(&short(), &faces(), &[], &[(pair, at_far)], &boxes));
    let at_near = Place::Pieces(vec![far, near]);
    assert!(held(&short(), &faces(), &[], &[(pair, at_near)], &boxes));
}

/// A record at the place but on a pair the piece is not bounded by (a face neither of the
/// edge's nor crossed) does not hold it.
#[test]
fn a_record_at_the_place_on_another_pair_does_not_hold_the_piece() {
    let at = Place::Ball(Point3::new(20.0, 20.0, 0.0), 1e-6);
    let none = BTreeMap::new();
    let other = [FaceId::from_raw(1), FaceId::from_raw(9)];
    assert!(!held(
        &short(),
        &faces(),
        &[],
        &[(other, at.clone())],
        &none
    ));
    // `b`'s face first is the other side's order: `a`'s face is the pair's first.
    let turned = [FaceId::from_raw(7), FaceId::from_raw(1)];
    assert!(!held(&short(), &faces(), &[], &[(turned, at)], &none));
}

/// A touch's sliver along the same edge holds the piece only where the sliver (crossing to
/// vertex) stands within the reach; one at the edge's other end is another removal.
#[test]
fn a_touch_along_the_same_edge_holds_the_piece_only_at_its_place() {
    let none = BTreeMap::new();
    let key = (Side::A, EdgeId::from_raw(4));
    let here = Place::Ball(Point3::new(20.0, 20.0 + 3e-6, 0.0), 3e-6);
    assert!(held(&short(), &faces(), &[(key, here)], &[], &none));
    let there = Place::Ball(Point3::new(20.0, -1.0 + 3e-6, 0.0), 3e-6);
    assert!(!held(&short(), &faces(), &[(key, there)], &[], &none));
    let other_edge = (Side::A, EdgeId::from_raw(5));
    let here = Place::Ball(Point3::new(20.0, 20.0, 0.0), 0.0);
    assert!(!held(&short(), &faces(), &[(other_edge, here)], &[], &none));
}
