// Written for solidcorex. Apache-2.0.
//! An inward shell thicker than a chamfer that runs round rounded corners (the pin's #32038,
//! solidcraft#31609; row `PF4092`). A chamfer of `d` between two faces at a right angle closes
//! at a wall of `d / (2 - √2)`, 1.707 d, along its straight strips and round its corners'
//! cone sectors alike; past it the sides' and the bottom's insets meet in one sharp edge of
//! lines and arcs and the hollow is the unchamfered block's. From a wall of the corners'
//! radius on the hollow's corners are sharp too. Ported from the pin's `solidcore-ops` offset
//! tests of that PR.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

use scx_check::{Class, Scope};

use crate::sc_b11::{block, cut, edge_at, face_at, mm, rel, vol, with_cx};

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| {
        blend(b, &[ask], cx)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .done
            .body
    })
}

/// The pin's `rounded_block_with_a_chamfered_bottom`: a block from the origin, `size`, less
/// the notch `cut` (x and y) at its far corner where that is not zero, every upright edge
/// rounded `r`, then every edge of its bottom chamfered `d`: straight strips between the sides
/// and the bottom, joined round each corner by a sector of a cone.
fn rounded_block_with_a_chamfered_bottom(size: [f64; 3], notch: [f64; 2], r: f64, d: f64) -> Brep {
    let [l, w, h] = size;
    let mut body = block([0.0; 3], size);
    let mut corners = vec![[0.0, 0.0], [l, 0.0], [0.0, w]];
    if notch == [0.0; 2] {
        corners.push([l, w]);
    } else {
        let (x, y) = (l - notch[0], w - notch[1]);
        body = cut(
            &body,
            &block([x, y, -1.0], [notch[0] + 1.0, notch[1] + 1.0, h + 2.0]),
        );
        corners.extend([[l, y], [x, w], [x, y]]);
    }
    let upright: Vec<EdgeId> = corners
        .iter()
        .map(|&[x, y]| edge_at(&body, [x, y, h / 2.0]))
        .collect();
    let body = blended(&body, upright, Size::Radius(mm(r)), Section::Circle);
    let bottom: Vec<EdgeId> = body
        .edges()
        .filter(|e| e.start().point().z.abs() < 1e-9 && e.end().point().z.abs() < 1e-9)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(bottom.len(), 2 * corners.len());
    blended(
        &body,
        bottom,
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    )
}

/// The pin's `chamfered_bottom_volume`: the volume of [`rounded_block_with_a_chamfered_bottom`]
/// with the radius `r` at its corners and `inner` at its notch's. Its section `d - s` above the
/// bottom is the outline inset by `s`: the sharp outline's area `(l - 2s)(w - 2s)` less the
/// notch, less `(1 - π/4) (r - s)²` at each outward corner (square once `s` reaches `r`), more
/// `(1 - π/4) (inner + s)²` in the notch's.
fn chamfered_bottom_volume(size: [f64; 3], notch: [f64; 2], r: f64, inner: f64, d: f64) -> f64 {
    let [l, w, h] = size;
    let cube = |x: f64| x * x * x;
    let corner = 1.0 - PI / 4.0;
    let notched = notch != [0.0; 2];
    let outward = if notched { 5.0 } else { 4.0 };
    let left = r - r.min(d);
    let block = l * w * h - (l + w) * d * d + 4.0 / 3.0 * d * d * d - notch[0] * notch[1] * h;
    let convex = r * r * (h - d) + (cube(r) - cube(left)) / 3.0;
    let concave = inner * inner * (h - d) + (cube(inner + d) - cube(inner)) / 3.0;
    block - outward * corner * convex + if notched { corner * concave } else { 0.0 }
}

/// `b` moved by `a`.
fn mapped(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's `chamfered_bottom_shell_misses`: shells [`rounded_block_with_a_chamfered_bottom`]
/// `t` inward for each `(r, d, t)`, open at its top and closed, turned by `turn`, and compares
/// the volume (the hollow is the same shape with every side moved in by `t`: outward corners
/// of `r - t`, the notch's of `r + t`, a chamfer of `d - (2 - √2) t` or none), the counts and
/// the full check. The misses.
fn chamfered_bottom_shell_misses(
    size: [f64; 3],
    notch: [f64; 2],
    turn: Option<&Affine>,
    cases: &[(f64, f64, f64)],
) -> Vec<String> {
    let [l, w, h] = size;
    let sides = if notch == [0.0; 2] { 4 } else { 6 };
    let mut misses = Vec::new();
    for &(r, d, t) in cases {
        let kept = (d - (2.0 - SQRT_2) * t).max(0.0);
        // the round corners of the hollow: none but the notch's once the wall reaches r
        let round = if t < r { sides } else { sides - 4 - sides / 6 };
        for open in [true, false] {
            let body = rounded_block_with_a_chamfered_bottom(size, notch, r, d);
            let whole = chamfered_bottom_volume(size, notch, r, r, d);
            assert!(rel(vol(&body), whole) < 1e-9, "r {r}, d {d}: {whole}");
            let top: FaceId = face_at(&body, [l / 2.0, w / 4.0, h]);
            let body = turn.map_or_else(|| body.clone(), |m| mapped(&body, m));
            let floor = if open { t } else { 2.0 * t };
            let hollow = [l - 2.0 * t, w - 2.0 * t, h - floor];
            let want =
                whole - chamfered_bottom_volume(hollow, notch, (r - t).max(0.0), r + t, kept);
            let opened = if open { vec![top] } else { Vec::new() };
            let case = format!("r {r}, d {d}, wall {t}, open {open}");
            let s = match with_cx(|cx| shell(&body, &opened, mm(-t), Join::Extend, cx)) {
                Ok(s) => s.body,
                Err(e) => {
                    misses.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            // a ring of `n` sides between two flats, and a ring of `n` below it where the
            // chamfer is there
            let (n, outline) = (2 * sides, sides + round);
            let rings = if kept > 0.0 { 2 } else { 1 };
            let want_counts = [
                2 * n + 2 + rings * outline + 2 - usize::from(open),
                5 * n + (2 * rings + 1) * outline,
                3 * n + (rings + 1) * outline,
            ];
            let got = vol(&s);
            if rel(got, want) >= 1e-9 || counts(&s) != want_counts {
                misses.push(format!(
                    "{case}: {got} for {want}, {:?} for {want_counts:?}",
                    counts(&s)
                ));
                continue;
            }
            let report = with_cx(|cx| scx_check::check(&s, cx, Scope::Full).unwrap());
            if !report.is_clean() || report.class != Class::Solid {
                misses.push(format!("{case}: {report:?}"));
            }
        }
    }
    misses
}

/// The pin's `a_shell_thicker_than_a_chamfer_round_rounded_corners_drops_it_from_its_cavity`
/// (solidcraft#31609): short of `d / (2 - √2)` the chamfer's inset is there, round and all;
/// past it the hollow is the unchamfered block's; from a wall of the corners' radius on the
/// corners are sharp too, and from √2 times it the cone has no offset of its own.
#[test]
fn a_shell_thicker_than_a_chamfer_round_rounded_corners_drops_it_from_its_cavity() {
    let size = [60.0, 40.0, 20.0];
    let cases = [
        (4.0, 0.5, 0.85),
        (4.0, 0.5, 0.86),
        (4.0, 0.5, 1.0),
        (4.0, 0.5, 4.0),
        (4.0, 0.5, 4.5),
        (4.0, 0.5, 6.0),
        (4.0, 1.0, 1.71),
        (4.0, 1.0, 2.0),
        (2.0, 0.5, 0.86),
        (2.0, 1.0, 2.5),
        (8.0, 1.0, 1.7),
        (8.0, 1.0, 2.0),
        (8.0, 1.0, 8.5),
        // the corner's radius is gone before the chamfer is
        (4.0, 3.0, 5.3),
    ];
    let misses = chamfered_bottom_shell_misses(size, [0.0; 2], None, &cases);
    assert!(misses.is_empty(), "{}", misses.join("\n"));
    let turn = Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let turned = [(4.0, 0.5, 1.0), (2.0, 1.0, 2.5)];
    let misses = chamfered_bottom_shell_misses(size, [0.0; 2], Some(&turn), &turned);
    assert!(misses.is_empty(), "turned:\n{}", misses.join("\n"));
}

/// The pin's `a_shell_thicker_than_a_chamfer_round_a_notch_drops_it_from_its_cavity`
/// (solidcraft#31609): round a notch's corner too, where the cone opens the other way and the
/// wall's inset has the larger radius, `r + t`.
#[test]
fn a_shell_thicker_than_a_chamfer_round_a_notch_drops_it_from_its_cavity() {
    let cases = [
        (4.0, 0.5, 0.85),
        (4.0, 0.5, 1.0),
        (4.0, 1.0, 2.0),
        (4.0, 0.5, 4.5),
    ];
    let misses = chamfered_bottom_shell_misses([60.0, 40.0, 20.0], [25.0, 15.0], None, &cases);
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// The pin's `a_shell_of_half_a_chamfered_rounded_block_is_refused` (solidcraft#31609): a
/// wall of half the block's height or width has no hollow, and is still refused for that.
#[test]
fn a_shell_of_half_a_chamfered_rounded_block_is_refused() {
    for (open, t) in [(false, 10.0), (false, 12.0), (true, 20.0), (true, 25.0)] {
        let body = rounded_block_with_a_chamfered_bottom([60.0, 40.0, 20.0], [0.0; 2], 4.0, 0.5);
        let top = face_at(&body, [30.0, 10.0, 20.0]);
        let opened = if open { vec![top] } else { Vec::new() };
        let got = with_cx(|cx| shell(&body, &opened, mm(-t), Join::Extend, cx));
        assert!(got.is_err(), "{open}: {t}");
    }
}
