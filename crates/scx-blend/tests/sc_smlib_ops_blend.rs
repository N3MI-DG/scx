// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel tests of a blend that scx held no case of (rows PF6481 and PF6484),
//! restated on scx's blend and judged against closed forms:
//!
//! - a rim blended on a cap that seals a hole into a void (`crates/smlib` `blend_tests.rs`);
//! - every top edge of a tabbed plate rounded at once, the arc's round and the tab's sides'
//!   mitred on the arc wall's continuation (same file);
//! - a ledge that thins to a point: its straight rim's chamfer runs off it, its curved rim's
//!   builds (same file);
//! - a sloped rib's round, the rib's mirror image's and its half turn's (`#23148`,
//!   `crates/kernel-solidcore` `corner_g2_tests.rs`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use crate::sc::b4::base::{
    chamfer, close, cut, cylinder, extrude_on, faces, fillet, full_clean, p2, p3, plane_xy,
    plane_xz, polygon, round_or_chamfer, shells, union, vol,
};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_planar::{Segment, Sense};
use scx_surface::Surface;

/// SolidCraft's `a_blend_on_a_cap_that_seals_a_hole_keeps_the_void`: a cylinder of radius 10
/// and height 20 with a blind hole of radius 1 and depth 4 in its top, and a cap 5 thick joined
/// on top, so the hole is a void. The top or the bottom rim chamfered or rounded by 2 keeps the
/// void: its three faces and the outside's four, two shells. Pappus on the rim: the chamfer
/// takes the triangle `d^2 / 2`, its centroid `d / 3` in from the rim, the round the spandrel
/// `(1 - pi / 4) d^2`, its centroid `d (10 - 3 pi) / (12 - 3 pi)` in.
#[test]
fn a_rim_blended_on_a_cap_that_seals_a_hole_keeps_the_void() {
    const Z: [f64; 3] = [0.0, 0.0, 1.0];
    let (big, d) = (10.0, 2.0);
    let drilled = cut(
        &cylinder([0.0; 3], Z, big, 20.0),
        &cylinder([-4.0, 0.0, 16.0], Z, 1.0, 4.0),
    );
    let sealed = union(&drilled, &cylinder([0.0, 0.0, 20.0], Z, big, 5.0));
    let whole = PI * big * big * 25.0 - PI * 4.0;
    close(vol(&sealed), whole, 1e-10, "sealed");
    assert_eq!((faces(&sealed), shells(&sealed)), (6, 2));
    for (round, area, inset) in [
        (false, d * d / 2.0, d / 3.0),
        (
            true,
            (1.0 - FRAC_PI_4) * d * d,
            d * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
        ),
    ] {
        for z in [25.0, 0.0] {
            let what = format!("round {round} at z {z}");
            let b = round_or_chamfer(&sealed, &[p3(0.0, -big, z)], d, round)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(&b, &what);
            let want = whole - 2.0 * PI * (big - inset) * area;
            close(vol(&b), want, 1e-9, &what);
            assert_eq!((faces(&b), shells(&b)), (7, 2), "{what}");
            let planes = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)))
                .count();
            assert_eq!(planes, 4, "{what}");
        }
    }
}

/// SolidCraft's `tabbed_plate_rounds_mitred_on_the_arcs_continuation`: a plate 2 thick, its
/// outline an R25 arc to the sides `x = +-4` of a tab whose top is 4 wide with R2 corners,
/// every top edge rounded 0.5. Removed: the outline's area less the area of the outline moved
/// in by `d = r (1 - cos phi)`, at the height `r sin phi` into the round. The outline moved in
/// is the arc of radius `25 - d` up to the sides `x = +-(4 - d)` and the tab's corners of
/// radius `2 - d`; its area by Green's theorem, the height by the midpoint rule.
#[test]
fn every_top_edge_of_a_tabbed_plate_rounds_mitred_where_the_tab_meets_the_arc() {
    let (y, cy) = (f64::sqrt(609.0), 280.0 / 9.0);
    let outline = vec![
        Segment::arc(p2(0.0, 0.0), p2(-4.0, y), p2(4.0, y), Sense::Forward),
        Segment::line(p2(4.0, y), p2(4.0, cy)),
        Segment::arc(p2(2.0, cy), p2(4.0, cy), p2(2.0, cy + 2.0), Sense::Forward),
        Segment::line(p2(2.0, cy + 2.0), p2(-2.0, cy + 2.0)),
        Segment::arc(
            p2(-2.0, cy),
            p2(-2.0, cy + 2.0),
            p2(-4.0, cy),
            Sense::Forward,
        ),
        Segment::line(p2(-4.0, cy), p2(-4.0, y)),
    ];
    let plate = extrude_on(&plane_xy(), outline, vec![], 0.0, 2.0);
    let area = |d: f64| {
        let (big, small, half) = (25.0 - d, 2.0 - d, 4.0 - d);
        let foot = f64::sqrt(big * big - half * half);
        let turn = PI + 2.0 * fmath::atan2(foot, half);
        // the disc's part below the tab's foot, the tab's sides, its corners and its top
        0.5 * big * big * turn
            + half * foot
            + 2.0 * half * (cy - foot)
            + PI * small * small / 2.0
            + 4.0 * small
    };
    close(vol(&plate), 2.0 * area(0.0), 1e-10, "plate");
    let (r, n) = (0.5, 8192);
    let step = FRAC_PI_2 / f64::from(n);
    let removed: f64 = (0..n)
        .map(|i| {
            let phi = (f64::from(i) + 0.5) * step;
            let d = r * (1.0 - fmath::cos(phi));
            (area(0.0) - area(d)) * r * fmath::cos(phi) * step
        })
        .sum();
    let corner = 2.0 + 2.0 / f64::sqrt(2.0);
    let picks = [
        p3(0.0, -25.0, 2.0),
        p3(4.0, 0.5 * (y + cy), 2.0),
        p3(corner, cy + corner - 2.0, 2.0),
        p3(0.0, cy + 2.0, 2.0),
        p3(-corner, cy + corner - 2.0, 2.0),
        p3(-4.0, 0.5 * (y + cy), 2.0),
    ];
    let b = fillet(&plate, &picks, r).unwrap();
    full_clean(&b, "tabbed plate");
    assert_eq!(faces(&b), 14);
    let got = vol(&plate) - vol(&b);
    close(got, removed, 1e-6, "removed");
}

/// The parabola of control points `c` at `t`.
fn parabola(c: [[f64; 2]; 3], t: f64) -> [f64; 2] {
    let w = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
    [0, 1].map(|k| c[0][k] * w[0] + c[1][k] * w[1] + c[2][k] * w[2])
}

/// That parabola's piece from `t0` to `t1` as a cubic segment.
fn parabola_piece(c: [[f64; 2]; 3], t0: f64, t1: f64) -> Segment {
    let slope =
        |t: f64| [0, 1].map(|k| 2.0 * ((1.0 - t) * (c[1][k] - c[0][k]) + t * (c[2][k] - c[1][k])));
    let (a, b, da, db) = (parabola(c, t0), parabola(c, t1), slope(t0), slope(t1));
    let h = (t1 - t0) / 3.0;
    Segment::Cubic {
        start: p2(a[0], a[1]),
        c1: p2(a[0] + h * da[0], a[1] + h * da[1]),
        c2: p2(b[0] - h * db[0], b[1] - h * db[1]),
        end: p2(b[0], b[1]),
    }
}

/// The outer parabola of the ledge, and the parameter where it crosses `y = -10`: there
/// `-12.5 + 25 t^2 = -10`. By symmetry about `y = -x` it crosses `x = 10` at `1 - t`.
const OUTER: [[f64; 2]; 3] = [[-12.5, -12.5], [12.5, -12.5], [12.5, 12.5]];
const INNER: [[f64; 2]; 3] = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0]];

/// SolidCraft's ledge (`a_chamfer_ending_where_its_face_comes_to_a_point_is_refused_with_a_reason`):
/// a 20 square cut by the outer parabola, 10 high, under the same square cut by the inner one,
/// 10 more. The ledge between the two parabolas at `z = 10` thins to nothing at `(-10, -10)`
/// and at `(10, 10)`.
fn ledge() -> (scx_brep::Brep, f64) {
    let t0 = f64::sqrt(0.1);
    let (a, b) = (parabola(OUTER, t0), parabola(OUTER, 1.0 - t0));
    let lower = vec![
        Segment::line(p2(-10.0, -10.0), p2(a[0], a[1])),
        parabola_piece(OUTER, t0, 1.0 - t0),
        Segment::line(p2(b[0], b[1]), p2(10.0, 10.0)),
        Segment::line(p2(10.0, 10.0), p2(-10.0, 10.0)),
        Segment::line(p2(-10.0, 10.0), p2(-10.0, -10.0)),
    ];
    let upper = vec![
        parabola_piece(INNER, 0.0, 1.0),
        Segment::line(p2(10.0, 10.0), p2(-10.0, 10.0)),
        Segment::line(p2(-10.0, 10.0), p2(-10.0, -10.0)),
    ];
    let low = extrude_on(&plane_xy(), lower, vec![], 0.0, 10.0);
    let high = extrude_on(&plane_xy(), upper, vec![], 10.0, 20.0);
    (union(&low, &high), t0)
}

/// The area between the outer parabola and its offset `s` in, below `y = -x`'s mirror line and
/// above `y = -10`, twice (the ledge is symmetric about `y = -x`): Green's theorem round the
/// parabola, the mirror line, the offset and `y = -10`.
fn strip(s: f64) -> f64 {
    let offset = |t: f64| {
        let p = parabola(OUTER, t);
        // the parabola runs along (1 - t, t), its inside on the left
        let l = fmath::hypot(1.0 - t, t);
        [p[0] - s * t / l, p[1] + s * (1.0 - t) / l]
    };
    let (mut lo, mut hi) = (0.0, 0.5);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if offset(m)[1] < -10.0 { lo = m } else { hi = m }
    }
    let (t0, ts, n) = (f64::sqrt(0.1), 0.5 * (lo + hi), 4000);
    let along = |from: f64, to: f64, k: i32| from + (to - from) * f64::from(k) / f64::from(n);
    let mut ring: Vec<[f64; 2]> = (0..=n)
        .map(|k| parabola(OUTER, along(t0, 0.5, k)))
        .collect();
    ring.extend((0..=n).map(|k| offset(along(0.5, ts, k))));
    let twice: f64 = (0..ring.len())
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum();
    twice.abs()
}

/// The ledge's curved rim chamfered by 1 where the ledge is wide: a slice at the depth
/// `1 - s` below the ledge loses the strip within `s` of the parabola, so the chamfer takes
/// the integral of [`strip`] over `s` from 0 to 1 (Simpson).
#[test]
fn a_ledges_curved_rim_chamfers_where_the_ledge_is_wide() {
    let (body, _) = ledge();
    let mid = parabola(OUTER, 0.5);
    let b = chamfer(&body, &[p3(mid[0], mid[1], 10.0)], 1.0).unwrap();
    full_clean(&b, "curved rim");
    assert_eq!(faces(&b), faces(&body) + 1);
    let want = crate::sc::b4::simpson(strip, 0.0, 1.0, 64);
    close(vol(&body) - vol(&b), want, 1e-5, "removed");
}

/// The ledge's straight rim, `y = -10` from the ledge's point to the outer parabola: a chamfer
/// of 1 needs the ledge 1 wide there and it thins to nothing, so its rail leaves the ledge
/// before the corner.
#[test]
fn a_chamfer_that_runs_off_a_ledge_thinning_to_a_point_is_refused() {
    let (body, t0) = ledge();
    let a = parabola(OUTER, t0);
    let got = chamfer(&body, &[p3(0.5 * (a[0] - 10.0), -10.0, 10.0)], 1.0);
    match got {
        Ok(b) => {
            full_clean(&b, "straight rim");
            panic!(
                "built: {} removed, {} faces",
                vol(&body) - vol(&b),
                faces(&b)
            );
        }
        Err(e) => panic!("refused: {e:?}: {e}"),
    }
}

/// `#23148`'s rib on a block: the block `[-20, 0] x [-10, 10] x [-5, 0]` and a rib 2 thick on it
/// from `(0, 0)` up the slope to `(run, top)` and back to `x = -back`, both with x scaled by
/// `mirror`.
fn sloped_rib(mirror: f64, top: f64, run: f64, back: f64) -> scx_brep::Brep {
    let drawn = |pts: [[f64; 2]; 4]| polygon(&pts.map(|p| [mirror * p[0], p[1]]));
    let profile =
        |pts: [[f64; 2]; 4], half: f64| extrude_on(&plane_xz(), drawn(pts), vec![], -half, half);
    union(
        &profile([[0.0, -5.0], [0.0, 0.0], [-20.0, 0.0], [-20.0, -5.0]], 10.0),
        &profile([[0.0, 0.0], [run, top], [-back, top], [-back, 0.0]], 1.0),
    )
}

/// The volume of the rib rounded `r` along its sloped edge and its foot on the side `y = side`,
/// less the rib's own.
fn rib_rounded(mirror: f64, side: f64, back: f64, (top, run, r): (f64, f64, f64)) -> f64 {
    let what = format!("{top}:{run} r{r}, x {mirror}, side {side}, back {back}");
    let body = sloped_rib(mirror, top, run, back);
    let slope: Point3 = p3(mirror * run / 2.0, side, top / 2.0);
    let foot = p3(-5.0 * mirror, side, 0.0);
    let b = fillet(&body, &[slope, foot], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(&b, &what);
    vol(&b) - vol(&body)
}

/// SolidCraft's `a_sloped_ribs_mirror_image_rounds_alike` and
/// `a_sloped_rib_turned_a_half_turn_rounds_alike` (`#23148`): the rib, its mirror image in x and
/// its half turn about z (rounded on the other side) round to one volume. Along its length the
/// slope's round takes the spandrel `(1 - pi / 4) r^2` and the foot's round puts as much. What
/// the rounds do where they meet and at their far ends depends on the angles and `r` alone, so
/// a rib of the same slope half as high, its foot 10 long and not 15, differs from the given
/// one by the spandrel along the 5 of foot less half the slope, exactly.
#[test]
fn a_sloped_rib_its_mirror_image_and_its_half_turn_round_alike() {
    for case in [
        (6.0, 6.0, 0.3),
        (6.0, 2.0, 0.3),
        (5.0, 3.0, 0.5),
        (6.0, 1.5, 0.3),
        (6.0, 2.0, 0.5),
        (5.0, 3.0, 0.3),
    ] {
        let (top, run, r) = case;
        let given = rib_rounded(1.0, 1.0, 15.0, case);
        for (mirror, side) in [(-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)] {
            let other = rib_rounded(mirror, side, 15.0, case);
            assert!(
                (given - other).abs() <= 1e-8,
                "{case:?} x {mirror} side {side}: {given} vs {other}"
            );
        }
        let small = rib_rounded(1.0, 1.0, 10.0, (top / 2.0, run / 2.0, r));
        let want = (1.0 - FRAC_PI_4) * r * r * (5.0 - fmath::hypot(run, top) / 2.0);
        assert!(
            (given - small - want).abs() <= 1e-8,
            "{case:?}: {given} less {small} is not {want}"
        );
    }
}
