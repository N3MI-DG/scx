// Written for solidcorex. Apache-2.0.
//! `rebase_preview` (the 12-10 sub-resolution ruling's clause (g), row `PF2790`): what a
//! coarser resolution would hold as under it, listed before any rebase. A wall, a gap, a
//! short edge and its vertex pairs under the new zone are listed; the same features above it,
//! and any resolution at or finer than the body's, list nothing.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{Across, Under};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_stitch::{RebasePreview, rebase_preview};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn res(x: f64) -> Resolution {
    Resolution::new(mm(x)).unwrap()
}

fn preview(b: &Brep, to: f64) -> RebasePreview {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    rebase_preview(b, res(to), &mut cx).unwrap()
}

fn polygon(points: &[[f64; 2]]) -> Vec<Segment> {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(p(a), p(b)))
        .collect()
}

fn extruded(outer: &[[f64; 2]], holes: &[&[[f64; 2]]], h: f64) -> made::Made<made::ExtrudeFaces> {
    let doc = Document::default();
    let region = Region::new(
        polygon(outer),
        holes.iter().map(|h| polygon(h)).collect(),
        doc.resolution(),
    )
    .unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc).unwrap()
}

/// A 10 x 10 x 2 plate with a pocket through it whose side at x = `wall` leaves a wall
/// `wall` thick against the plate's side at x = 0. Returns the body, the two faces of the
/// wall (the plate's side, the pocket's side), lower id first, and the plate's side.
fn plate_with_wall(wall: f64) -> (Brep, [FaceId; 2], FaceId) {
    let outer = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let hole = [[wall, 1.0], [wall, 9.0], [5.0, 9.0], [5.0, 1.0]];
    let m = extruded(&outer, &[&hole], 2.0);
    // outer segment 3 runs (0,10) -> (0,0); the hole's segment 0 runs along x = wall
    let a = m.faces.walls[0][3];
    let b = m.faces.walls[1][0];
    (m.body, [a.min(b), a.max(b)], a)
}

#[test]
fn a_plate_with_a_5e_5_wall_rebased_to_1e_4_lists_the_wall() {
    let (b, wall, side) = plate_with_wall(5.0e-5);
    let p = preview(&b, 1.0e-4);
    assert_eq!(p.from, Document::default().resolution());
    assert_eq!(p.to, res(1.0e-4));
    // the wall itself, and the pocket's two ends against the plate's side: their faces
    // come within 5e-5 of it at the pocket's corners
    assert_eq!(p.walls.len(), 3, "{p:?}");
    let w = p
        .walls
        .iter()
        .find(|w| w.faces == wall)
        .expect("the wall is listed");
    assert_eq!(w.across, Across::Material);
    assert_eq!(w.under, Under::Proved);
    assert!(w.closest.gap.lower() <= 5.0e-5 && 5.0e-5 <= w.closest.gap.upper());
    for w in &p.walls {
        assert_eq!(w.across, Across::Material);
        assert!(w.faces.contains(&side), "{p:?}");
    }
    assert!(p.gaps.is_empty() && p.narrows.is_empty(), "{p:?}");
    assert!(p.faces.is_empty() && p.edges.is_empty() && p.points.is_empty());
    assert!(!p.is_empty());
}

#[test]
fn the_wall_above_the_new_resolution_is_not_listed() {
    let (b, _, _) = plate_with_wall(5.0e-5);
    // clause (e): nothing at or above the resolution is removed
    assert!(preview(&b, 4.0e-5).is_empty());
    // the body's own resolution and a finer one list nothing
    assert!(preview(&b, 1.0e-5).is_empty());
    assert!(preview(&b, 1.0e-6).is_empty());
}

#[test]
fn a_slot_5e_5_wide_is_a_gap() {
    // a 10 x 10 plate with a slot 5e-5 wide cut in from its top side down to y = 2
    let s = 5.0 + 5.0e-5;
    let outer = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [s, 10.0],
        [s, 2.0],
        [5.0, 2.0],
        [5.0, 10.0],
        [0.0, 10.0],
    ];
    let m = extruded(&outer, &[], 2.0);
    let (a, c) = (m.faces.walls[0][3], m.faces.walls[0][5]);
    let p = preview(&m.body, 1.0e-4);
    assert!(p.walls.is_empty() && p.narrows.is_empty(), "{p:?}");
    // the slot's sides, and the sides along its mouth (the plate's top side either side of
    // it, and each against the slot's other side), all across air
    assert!(
        p.gaps.iter().any(|g| g.faces == [a.min(c), a.max(c)]),
        "{p:?}"
    );
    assert!(p.gaps.iter().all(|g| g.across == Across::Air), "{p:?}");
    // the slot's floor edges are 5e-5 long: each a short edge, its ends a pair of points;
    // the mouth's corners are pairs of points with no edge between them
    assert_eq!(p.edges.len(), 2, "{p:?}");
    for e in &p.edges {
        let [s, t] = m.body.edge(*e).unwrap().ends();
        assert!(p.points.contains(&if s < t { [s, t] } else { [t, s] }));
    }
    assert_eq!(p.points.len(), 4, "{p:?}");
    assert!(p.faces.is_empty());
    assert!(preview(&m.body, 4.0e-5).is_empty());
}

#[test]
fn a_plate_5e_5_thick_lists_its_wall_its_short_edges_and_their_ends() {
    let doc = Document::default();
    let b = made::block(&Frame::WORLD, [mm(10.0), mm(10.0), mm(5.0e-5)], &doc)
        .unwrap()
        .body;
    let p = preview(&b, 1.0e-4);
    // top and bottom: one wall, the whole body (a rebuild refuses it by clause (c))
    assert_eq!(p.walls.len(), 1, "{p:?}");
    assert_eq!(p.walls[0].across, Across::Material);
    // the four upright edges and the four pairs of corners they join
    assert_eq!(p.edges.len(), 4, "{p:?}");
    assert_eq!(p.points.len(), 4, "{p:?}");
    for e in &p.edges {
        let e = b.edge(*e).unwrap();
        let [s, t] = e.ends();
        let pair = if s < t { [s, t] } else { [t, s] };
        assert!(p.points.contains(&pair));
    }
    // no face is small: each side is 10 long
    assert!(p.faces.is_empty());
}

#[test]
fn a_tiny_block_is_a_face_list() {
    let doc = Document::default();
    let b = made::block(&Frame::WORLD, [mm(3.0e-5); 3], &doc)
        .unwrap()
        .body;
    let p = preview(&b, 1.0e-4);
    assert_eq!(p.faces.len(), 6, "{p:?}");
    assert_eq!(p.edges.len(), 12, "{p:?}");
    // every two of the 8 corners
    assert_eq!(p.points.len(), 28, "{p:?}");
}

#[test]
fn the_preview_is_deterministic() {
    let (b, _, _) = plate_with_wall(5.0e-5);
    assert_eq!(preview(&b, 1.0e-4), preview(&b, 1.0e-4));
}
