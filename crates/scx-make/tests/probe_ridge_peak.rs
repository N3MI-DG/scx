// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own cases of #28352 (solidcore#16356's
//! ridge), a trimmed face's tight box reaches a peak on a crease between two rising cells.
//!
//! The height field `z = t(u) g(v)` over the unit square (`x = u`, `y = v`): a tent `t` (degree
//! 1, 0 at u = 0 and 1, 1 at the C0 knot u = 1/2) and a quintic `g` with control values `RIDGE`,
//! trimmed to a polygon in `(u, v)`. `g` rises to 1.2791354208441552 at v = 0.20863 (exact in
//! rationals), dips and rises to 1.45 near v = 0.89.
//!
//! The pin's third test, `cells_that_pass_their_sides_round_a_corner_hold_it`, drives its
//! private `hold_set_aside_sides` with hand-made cells: not portable (scx's tight box has no
//! such step; its cells are covered by the two cases here and `tight_box.rs`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_bodyq::tight_box;
use scx_brep::Document;
use scx_brep::Entity;
use scx_brep::op::PlainCx;
use scx_make::{Bound, face};
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The ridge of the pin's tests.
const RIDGE: [f64; 6] = [0.2, 2.8, 0.2, 0.2, 2.2, 1.2];

/// The top of the box of the face of the height field with control values `g`, trimmed to the
/// polygon `corners` (counter-clockwise), and the zone of its body.
fn ridge_face_top(g: [f64; 6], corners: &[(f64, f64)]) -> (f64, f64) {
    let tent = [0.0, 1.0, 0.0];
    let mut pts = Vec::new();
    for (i, t) in tent.iter().enumerate() {
        for (j, h) in g.iter().enumerate() {
            pts.push([0.5 * i as f64, j as f64 / 5.0, t * h]);
        }
    }
    let ku = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(
        5,
        vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let surface = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(ku, kv, Net::new(3, 6, pts).unwrap(), None).unwrap(),
    ));
    let doc = Document::default();
    let n = corners.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let made = face(
        &surface,
        &Bound::Region(region),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let boxed = tight_box(
        &made.body,
        Entity::Face(made.faces),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    (boxed.max().z, made.body.resolution().zone().mm())
}

/// Pin `tight_box_finds_a_peak_on_a_ridge_between_two_monotone_cells` (#28352): the face is the
/// square `[0.05, 0.95]^2` with a notch from its top side down to (0.5, 0.62) that takes the
/// higher peak out, so its own highest point is the lower one, 1.2791354208441552, inside it
/// (its edges reach only 1.0214); mirrored in v (the notch from the bottom side) the ridge
/// outside the face is searched from its other end and its points there, up to 1.45, must not
/// count.
#[test]
fn tight_box_finds_a_peak_on_a_ridge_between_two_monotone_cells() {
    let peak = 1.279_135_420_844_155;
    let notched_top = [
        (0.05, 0.05),
        (0.5, 0.05),
        (0.95, 0.05),
        (0.95, 0.95),
        (0.75, 0.95),
        (0.5, 0.62),
        (0.25, 0.95),
        (0.05, 0.95),
    ];
    let mut mirrored = RIDGE;
    mirrored.reverse();
    let notched_bottom = [
        (0.05, 0.05),
        (0.25, 0.05),
        (0.5, 0.38),
        (0.75, 0.05),
        (0.95, 0.05),
        (0.95, 0.95),
        (0.5, 0.95),
        (0.05, 0.95),
    ];
    for (g, corners) in [(RIDGE, &notched_top), (mirrored, &notched_bottom)] {
        let (top, zone) = ridge_face_top(g, corners);
        assert!(
            top >= peak - 1e-9,
            "{g:?}: box top {top} below the face's peak {peak}"
        );
        assert!(
            top <= peak + 3.0 * zone,
            "{g:?}: box top {top} above the face's peak {peak} by more than {zone:e}"
        );
    }
}

/// Pin `a_ridge_that_rises_on_outside_the_face_adds_nothing` (#28352): the face cut to `v >=
/// 0.45` below the notch holds the ridge only from v = 0.45 (0.979) down through its dip and
/// up to the notch's tip at v = 0.62 (1.0212): its highest point is on the notch's side,
/// 1.0213745651426607 at a quarter of the way up it. The ridge rises on in the notch to 1.45,
/// outside the face: searched, it adds nothing.
#[test]
fn a_ridge_that_rises_on_outside_the_face_adds_nothing() {
    let corners = [
        (0.05, 0.45),
        (0.5, 0.45),
        (0.95, 0.45),
        (0.95, 0.95),
        (0.75, 0.95),
        (0.5, 0.62),
        (0.25, 0.95),
        (0.05, 0.95),
    ];
    let (top, zone) = ridge_face_top(RIDGE, &corners);
    let side = 1.021_374_565_142_660_7;
    assert!(
        top >= side - 1e-9,
        "box top {top} below the notch's side {side}"
    );
    assert!(
        top <= side + 3.0 * zone,
        "box top {top} above the notch's side {side} by more than {zone:e}"
    );
}
