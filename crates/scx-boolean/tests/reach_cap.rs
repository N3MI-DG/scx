// Written for solidcorex. Apache-2.0.
//! A cut edge's record is raised only at a merged point, within that merge's own reach
//! (PF3564, narrowing PF3538's `imprint::reaching`).
//!
//! PF3538 raises the record of a cut operand edge's piece where its end stands off the
//! piece's curve past the zone: a closed crevice's mouth line ends at a merged point the zone
//! off a face's boundary edge by construction. Main read every end of every piece, at any
//! vertex, within the zone past that vertex's own record, so a piece ending at an operand's
//! own uncut vertex took that vertex's record as its own: an edge no merge touches recorded
//! the vertex's slack, not its own fit. Only an end at a merged point is read now, within
//! the zone past the merge's gap (or a crossing it holds).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&at, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn recorded(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A 10 mm block whose corner at the origin stands `off` along the diagonal (into the
/// block), recording `rec`: its three edges' curves still end at the origin, each within the
/// vertex's record of it (a corner left loose by an import), each edge exact.
fn loose_corner(off: f64, rec: f64) -> Brep {
    let doc = Document::default();
    let body = blk([0.0; 3], [10.0; 3]);
    let mut d = body.edit();
    let corner = body
        .vertices()
        .find(|v| v.point().to_vec().length() < 1e-12)
        .unwrap()
        .id();
    let vx = d.vertex_mut(corner).unwrap();
    vx.point = Point3::new(off, off, off);
    vx.accuracy = Some(recorded(rec));
    d.finish(&doc).unwrap().0
}

/// The loose corner block united with a block across its edge along x, 4 to 6 mm along it:
/// the edge is cut there, and its piece from the loose corner to the cut ends at no merged
/// point on the corner's side. Main raised that piece to the corner's distance off the
/// curve (`3.46e-5`, inside the corner's `1e-4`); the piece keeps its own record (exact),
/// as the uncut edge did, and the union is Full clean with the same volume either way round.
#[test]
fn a_cut_edge_keeps_its_own_record_at_an_uncut_loose_vertex() {
    let off = 2e-5;
    let a = loose_corner(off, 1e-4);
    let b = blk([4.0, -1.0, -1.0], [2.0, 2.0, 2.0]);
    let want = 1000.0 + 8.0 - 2.0;
    for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let u = boolean(x, y, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        scx_check::contract(&u, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let v = volume(&u);
        assert!((v - want).abs() < 1e-3, "{what}: volume {v} vs {want}");
        let corner = Point3::new(off, off, off);
        let piece = u
            .edges()
            .find(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                let along_x = |p: Point3, q: Point3| {
                    p.distance(corner) < 1e-12 && (q.x - 4.0).abs() < 1e-9 && q.y.abs() < 1e-9
                };
                along_x(p, q) || along_x(q, p)
            })
            .unwrap_or_else(|| panic!("{what}: no piece from the corner to the cut"));
        let rec = piece.accuracy().map(|r| r.acc.length().mm());
        assert_eq!(rec, None, "{what}: the piece's record");
    }
}

/// The loose corner merged with a 0.2 block's corner set exactly on it, the block turned
/// to stand along the diagonal: the merged point's gap is nought, but its vertex records
/// `1e-4` (the loose corner's own). The block's faces cross the corner's faces `z = 0` and
/// `y = 0` in two sections ending at the merged corner, which stands `2e-5` off those
/// planes, so each section's curve ends `2e-5` and `2.19e-5` off the vertex. Main read those
/// ends within the vertex's record and raised both sections to that distance: a merge of no
/// width widened two edges by the vertex's slack. Every edge at the corner keeps its own
/// record (exact), and the union is Full clean, in both orders, of one volume (it was clean
/// with main's records too: the raise held nothing). With the block first its corner is the
/// merged point, and the loose corner a member `4.9e-5` off it: that merge's reach holds
/// the ends, whose raise is unchanged.
#[test]
fn a_merged_corner_widens_no_edge_past_its_merge() {
    let off = 2e-5;
    let a = loose_corner(off, 1e-4);
    let f = Frame::new(
        Point3::new(off, off, off),
        Vec3::new(1.0, 1.0, 1.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap();
    let b = block(&f, [0.2; 3].map(Length::from_mm), &Document::default())
        .unwrap()
        .body;
    let mut vols = Vec::new();
    for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let u = boolean(x, y, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        scx_check::contract(&u, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        vols.push(volume(&u));
        let corner = Point3::new(off, off, off);
        let at: Vec<_> = u
            .edges()
            .filter(|e| {
                e.start().point().distance(corner) < 1e-12
                    || e.end().point().distance(corner) < 1e-12
            })
            .map(|e| e.accuracy().map(|r| r.acc.length().mm()))
            .collect();
        if what == "a, b" {
            assert_eq!(at, [None; 6], "{what}: the corner's edges");
        }
    }
    assert!((vols[0] - vols[1]).abs() < 1e-8, "{vols:?}");
}

/// A 0.2 block with its corner on the loose corner (`2e-5` along the diagonal, recording
/// `1e-4`), turned to stand along `dir` (its second axis along `(1, -1, 0)`).
fn turned(dir: [f64; 3]) -> Brep {
    let off = 2e-5;
    let f = Frame::new(
        Point3::new(off, off, off),
        Vec3::new(dir[0], dir[1], dir[2]),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap();
    block(&f, [0.2; 3].map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// `op` on `x` and `y`, Full clean: its volume, or `None` for an empty result.
fn clean_volume(x: &Brep, y: &Brep, op: BooleanOp, what: &str) -> Option<f64> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let u = boolean(x, y, op, &mut cx)
        .unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"))
        .body;
    u.faces().next()?;
    scx_check::contract(&u, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"));
    Some(volume(&u))
}

/// The loose corner with the 0.2 block turned to `(-1, -1, -1)`, out of the big block: the
/// corner's z edge runs `6e-5` within the small block's base face, from the merged corner to
/// where it crosses that block's edge, `4.9e-5` from the corner and inside its record, so
/// stage 3 merged the crossing into the corner and the span's other end had no cut. Main
/// refused it as a loose span (`LooseSpan`); the piece stands within the corner's
/// coincidence, so the merged corner is the whole piece (PF4244). The blocks touch at the
/// corner alone: the union is both, each difference its first operand, the intersection
/// empty, Full clean in both orders.
#[test]
fn a_corner_edge_crossing_merged_into_its_corner_ends_the_span() {
    let (a, b) = (loose_corner(2e-5, 1e-4), turned([-1.0, -1.0, -1.0]));
    for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        let u = clean_volume(x, y, BooleanOp::Union, what).unwrap();
        assert!((u - 1000.008).abs() < 1e-8, "{what}: union {u}");
        let i = clean_volume(x, y, BooleanOp::Intersect, what);
        assert_eq!(i, None, "{what}: intersection");
    }
    let d = clean_volume(&a, &b, BooleanOp::Subtract, "a, b").unwrap();
    assert!((d - 1000.0).abs() < 1e-8, "a - b {d}");
    let d = clean_volume(&b, &a, BooleanOp::Subtract, "b, a").unwrap();
    assert!((d - 0.008).abs() < 1e-8, "b - a {d}");
}

/// The loose corner with the 0.2 block turned to `(-1, 3, 2)`: the small block's x edge runs
/// from the merged corner across the big block's face `y = 0` to `(1.2e-4, 0, 1e-4)`, `1e-4`
/// off that face's z edge. Main read the piece at the face's accuracy for the whole edge,
/// widened to the corner's `1e-4` because the corner ends the edge, so the piece lay along
/// the z edge, which the merge does not cut there: `Piece`. The corner's record counts only
/// where the piece stays within it (PF4244). Union, intersection and the small block less the
/// big are Full clean in both orders, and the union is the sum less the intersection. The
/// big block less the small one leaves a sliver under the resolution and is refused.
#[test]
fn a_piece_leaving_a_loose_corner_is_read_past_its_record() {
    let (a, b) = (loose_corner(2e-5, 1e-4), turned([-1.0, 3.0, 2.0]));
    let mut vols = Vec::new();
    for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        let u = clean_volume(x, y, BooleanOp::Union, what).unwrap();
        let i = clean_volume(x, y, BooleanOp::Intersect, what).unwrap();
        assert!(
            (u + i - 1000.008).abs() < 1e-8,
            "{what}: union {u}, intersection {i}"
        );
        assert!(i > 0.006 && i < 0.0065, "{what}: intersection {i}");
        vols.push((u, i));
    }
    assert!((vols[0].0 - vols[1].0).abs() < 1e-9, "{vols:?}");
    let d = clean_volume(&b, &a, BooleanOp::Subtract, "b, a").unwrap();
    assert!((d + vols[0].1 - 0.008).abs() < 1e-8, "b - a {d}");
}

/// The same with the block turned to `(1, -3, -2)`, out of the big block: both differences
/// are Full clean, each its first operand.
#[test]
fn a_piece_leaving_a_loose_corner_cuts_no_edge_it_does_not_meet() {
    let (a, b) = (loose_corner(2e-5, 1e-4), turned([1.0, -3.0, -2.0]));
    let d = clean_volume(&a, &b, BooleanOp::Subtract, "a, b").unwrap();
    assert!((d - 1000.0).abs() < 1e-8, "a - b {d}");
    let d = clean_volume(&b, &a, BooleanOp::Subtract, "b, a").unwrap();
    assert!((d - 0.008).abs() < 1e-8, "b - a {d}");
}

/// A 0.2 block with its corner at `o`, its third axis along `z` and its first along `x`.
fn block_at(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    block(&f, [0.2; 3].map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// `op` on `x` and `y`: `None` where refused, else the volume of the result (`0` for an empty
/// one), which must be Full clean.
fn built_volume(x: &Brep, y: &Brep, op: BooleanOp, what: &str) -> Option<f64> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let u = boolean(x, y, op, &mut cx).ok()?.body;
    if u.faces().next().is_none() {
        return Some(0.0);
    }
    scx_check::contract(&u, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"));
    Some(volume(&u))
}

/// The loose corner with a 0.2 block poking `1.7e-4` into it along x, its faces `2e-5` inside
/// the block's faces `y = 0` and `z = 0`, turned `1e-3` about x, its corner `1.5e-4` from the
/// loose vertex, outside the vertex's ball. Its edge from that corner runs `2.8e-5` from the
/// block's x edge into the ball, a piece with one open end: main reads it along that edge at
/// the face's accuracy for the whole edge (the corner's `1e-4`), and builds every op Full clean.
/// A piece reads its samples where they are only between two points the merge holds, one in
/// the ball and one outside it (PF4244): read so, this piece left an open end (`LooseSpan`, the
/// first round of PF4244). Every op builds, in both orders, with one volume.
#[test]
fn an_open_piece_into_a_loose_corner_is_read_as_its_span_was() {
    let a = loose_corner(2e-5, 1e-4);
    let (s, c) = scx_num::fmath::sin_cos(1e-3);
    let b = block_at([1.7e-4, 2e-5, 2e-5], [-1.0, 0.0, 0.0], [0.0, -s, c]);
    let (va, vb) = (volume(&a), volume(&b));
    let mut vols = Vec::new();
    for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        let u = built_volume(x, y, BooleanOp::Union, what).expect("union");
        let i = built_volume(x, y, BooleanOp::Intersect, what).expect("intersection");
        assert!(
            (u + i - va - vb).abs() < 1e-8,
            "{what}: union {u}, intersection {i}"
        );
        assert!(i > 6e-6 && i < 7e-6, "{what}: intersection {i}");
        vols.push((u, i));
    }
    assert!((vols[0].0 - vols[1].0).abs() < 1e-9, "{vols:?}");
    let d = built_volume(&a, &b, BooleanOp::Subtract, "a, b").expect("a - b");
    assert!((d + vols[0].1 - va).abs() < 1e-8, "a - b {d}");
    let d = built_volume(&b, &a, BooleanOp::Subtract, "b, a").expect("b - a");
    assert!((d + vols[0].1 - vb).abs() < 1e-8, "b - a {d}");
}

/// The loose corner with a 0.2 block standing along x below the block's face `z = 0`, its
/// corner `5e-5` from the loose vertex towards `(-1, -1, -1)`, turned `3e-4` about x so its
/// top rises `5.1e-5` above that face across its width. The small block's edge along y leaves
/// the face `z = 0` `0.03` from the corner, far outside the vertex's ball; read where its
/// samples are, it lies on the face `x = 0` alone, and the union in one order built a body
/// whose face `x = 0` took the small block's plane `8.9e-6` off over the whole face: volume
/// `1000.008886`, past the sum of both (the first round of PF4244). Main refuses every op
/// here (`Piece`). Whatever builds is Full clean and agrees with the rest: no union past the
/// sum, both orders one volume, union and intersection summing to both.
#[test]
fn a_piece_far_from_a_loose_corner_builds_nothing_past_the_sum() {
    let a = loose_corner(2e-5, 1e-4);
    let (s, c) = scx_num::fmath::sin_cos(3e-4);
    let o = 2e-5 - 5e-5 / 3.0_f64.sqrt();
    let b = block_at([o; 3], [1.0, 0.0, 0.0], [0.0, s, -c]);
    let (va, vb) = (volume(&a), volume(&b));
    let mut unions = Vec::new();
    for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        let u = built_volume(x, y, BooleanOp::Union, what);
        let i = built_volume(x, y, BooleanOp::Intersect, what);
        if let Some(u) = u {
            assert!(u <= va + vb + 1e-8, "{what}: union {u} past {}", va + vb);
            unions.push(u);
        }
        if let (Some(u), Some(i)) = (u, i) {
            assert!(
                (u + i - va - vb).abs() < 1e-8,
                "{what}: union {u}, intersection {i}"
            );
        }
    }
    if let [u, w] = unions[..] {
        assert!((u - w).abs() < 1e-8, "unions {u} {w}");
    }
}

/// `v` turned by `th` about the unit axis `k`, as the review sweep turned it.
fn turn_about(k: [f64; 3], th: f64, v: [f64; 3]) -> [f64; 3] {
    let (s, c) = scx_num::fmath::sin_cos(th);
    let xk = [[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]];
    let m: [[f64; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (if i == j { c } else { 0.0 }) + (1.0 - c) * k[i] * k[j] + s * xk[i][j]
        })
    });
    m.map(|r| r[0] * v[0] + r[1] * v[1] + r[2] * v[2])
}

/// The loose corner (moved `off` along the diagonal) with a 0.2 block on it, out of the big
/// block along `+x`, `-y` and `-z`, turned `0.01` about `(0, 1, -1)`: its edge from the corner
/// leans out of the big block's faces `y = 0` and `z = 0` alike and meets the big block's x
/// edge `2.9e-3` along (`5e-3` for `off = 5e-5`), where the merge holds a point. The piece of
/// that edge between the two merged points stands within a few zones inside both faces, and
/// its middle (`off / 2` inside each) was the point main placed the whole small block by: in
/// the big block. So the union lost the small block (`1000`), the intersection was all of it
/// and `a - b` a cavity outside its solid (`999.992`, which `scx-check`'s nest test refuses
/// once it no longer reads the merged corner, PF4244). Such an edge is passed over: the rest
/// of the block is well outside. The pin (`b, a`) builds the union `1000.008` and `b - a`
/// `0.008`, and refuses `a, b`. Both orders: union the sum, each difference its first
/// operand, intersection empty, Full clean.
#[test]
fn an_edge_between_two_merged_points_does_not_place_its_block() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let k = [0.0, h, -h];
    for off in [2e-5, 5e-5] {
        let a = loose_corner(off, 1e-4);
        let b = block_at(
            [off; 3],
            turn_about(k, 0.01, [0.0, -1.0, 0.0]),
            turn_about(k, 0.01, [0.0, 0.0, -1.0]),
        );
        let (va, vb) = (volume(&a), volume(&b));
        for (what, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
            let u = built_volume(x, y, BooleanOp::Union, what).expect("union");
            assert!((u - va - vb).abs() < 1e-8, "{off} {what}: union {u}");
            let i = built_volume(x, y, BooleanOp::Intersect, what).expect("intersection");
            assert!(i.abs() < 1e-12, "{off} {what}: intersection {i}");
        }
        let d = built_volume(&a, &b, BooleanOp::Subtract, "a, b").expect("a - b");
        assert!((d - va).abs() < 1e-8, "{off} a - b {d}");
        let d = built_volume(&b, &a, BooleanOp::Subtract, "b, a").expect("b - a");
        assert!((d - vb).abs() < 1e-8, "{off} b - a {d}");
    }
}
