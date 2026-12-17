// Written for solidcorex. Apache-2.0.
//! Two chorded curves of the operands lying within the section tolerance
//! ([`Resolution::xsect`], twice the zone) of each other are one curve (PF4746, SolidCraft sc-911
//! G26 [45], `an_elliptical_cut_out_crosses_a_fold_across_slanted_edges`).
//!
//! From the case's dump: `a` is a zone piece of a folded sheet (a cubic, SolidCraft's refit of an
//! ellipse arc, and two lines), `b` the elliptical cut-out, here cut down to the one cubic of
//! the ellipse that `a`'s cubic runs along, closed by lines well clear of `a`. `a`'s cubic lies
//! outside `b`'s by 3.9e-6 at one end, 9.7e-6 at the other and 1.47e-5 at most between: past the
//! zone (1e-5), within the section tolerance (2e-5), and the rest of `a` lies inside `b`. The pin
//! (`planar_regions_boolean`) answers `a - b` empty at every call tolerance from 1e-7 to 1e-4,
//! and still empty with `a` moved 5e-6 farther out (the gap at most 1.97e-5); moved 6e-6 out (the
//! gap 2.07e-5 at its widest) it keeps a piece: its 2D Boolean takes edges within its kernel's
//! `xsect_tol_3d` (`Tolerances::default`, twice the zone whatever the call's tolerance) as one.
//! The truth within the data's accuracy agrees: the difference is a sliver no thicker than the
//! refit's error. Before PF4746 scx answered undecided: the two chord chains ran side by side
//! past the zone, nearly tangent where they came within it at `a`'s ends.
//!
//! Moved 6e-6 out or farther, `a - b` is the sliver between the cubics (PF4769): the pin keeps it
//! at the case's call tolerance (1.887e-5), 2.327237e-6 at 6e-6, the truth's 2.3276e-6 within its
//! readback, and scx refused it undecided at every shift from 6e-6 to 5e-5.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, RegionOp, Segment, boolean_chorded};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `b`'s cubic (the 90th of the ellipse's 124), as the dump has it.
fn ellipse_cubic() -> Segment {
    Segment::cubic(
        p(99.212_886_311_613_56, -2.777_813_867_799_594_5),
        p(99.317_080_680_523_23, -2.598_158_094_659_417_4),
        p(99.410_609_884_924_85, -2.416_589_800_956_278_3),
        p(99.492_712_709_752_91, -2.237_976_274_172_635_4),
    )
}

/// `a`, moved `out` mm farther outside `b` (along `b`'s outward normal at its middle).
fn zone_piece(out: f64) -> Region {
    let n = Vec2::new(0.903_485_279_279_942_8, -0.428_619_120_110_668_5) * out;
    let q = |x: f64, y: f64| p(x, y) + n;
    let (c0, c3, top) = (
        q(99.432_155_301_293_59, -2.365_974_252_626_066),
        q(99.487_685_851_756_95, -2.248_894_175_448_659_5),
        q(99.460_822_884_942_66, 0.045_349_916_634_017_44),
    );
    Region::new(
        vec![
            Segment::cubic(
                c0,
                q(99.451_068_335_756_76, -2.327_140_252_278_556_3),
                q(99.469_582_668_644_46, -2.288_112_208_346_280_6),
                c3,
            ),
            Segment::line(c3, top),
            Segment::line(top, c0),
        ],
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap()
}

/// The cut-out near `a`: its cubic, then lines round `a` well clear of it.
fn cut_out() -> Region {
    let e = ellipse_cubic();
    let (s, t) = (e.start(), e.end());
    Region::new(
        vec![
            e,
            Segment::line(t, p(99.6, 1.0)),
            Segment::line(p(99.6, 1.0), p(98.0, 1.0)),
            Segment::line(p(98.0, 1.0), s),
        ],
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap()
}

/// How far outside `b`'s cubic `a`'s cubic lies, least and most, at 201 points along it.
fn gaps(a: &Region) -> (f64, f64) {
    let (cubic, e) = (a.outer().segments()[0], ellipse_cubic());
    (0..=200).fold((f64::INFINITY, 0.0_f64), |(lo, hi), i| {
        let x = cubic.point_at(f64::from(i) / 200.0);
        let foot = e.point_at(e.closest_param(x).unwrap());
        let d = (x - foot).length();
        (lo.min(d), hi.max(d))
    })
}

fn op(a: &Region, b: &Region, op: RegionOp) -> Vec<scx_planar::RegionPiece> {
    let res = Resolution::DEFAULT;
    boolean_chorded(&[a], &[b], op, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The dump's operands and `a` moved 5e-6 farther out: the cubics are one curve, so `a - b` is
/// empty and `a` and `b` share all of `a`, as the pin answers.
#[test]
fn a_refit_within_the_section_tolerance_of_a_cut_out_is_cut_away_whole() {
    let (zone, xsect) = (
        Resolution::DEFAULT.zone().mm(),
        Resolution::DEFAULT.xsect().mm(),
    );
    for out in [0.0, 5e-6] {
        let (a, b) = (zone_piece(out), cut_out());
        let (lo, hi) = gaps(&a);
        assert!(
            lo < zone && hi > zone && hi < xsect,
            "{out}: gaps {lo:e}..{hi:e}"
        );
        assert!(op(&a, &b, RegionOp::Subtract).is_empty(), "{out}: a - b");
        let both = op(&a, &b, RegionOp::Intersect);
        assert_eq!(both.len(), 1, "{out}: a and b");
        // At most the sliver between the cubics, 0.13 long and `hi` thick, apart from `a`.
        let off = (both[0].region.area() - a.area()).abs();
        assert!(
            off <= 0.13 * hi,
            "{out}: a and b {} vs a {}",
            both[0].region.area(),
            a.area()
        );
    }
}

/// `a` moved 6e-6 to 5e-5 out: the cubics part by more than the section tolerance between their
/// ends, so `a - b` is the sliver between them, one piece (PF4769).
///
/// The truth is the area between `a`'s cubic and `b`'s, cut off by `a`'s lines: in the frame
/// along and across `n` (both curves single-valued over it), the trapezoid rule over 400000 steps
/// of the height between `a`'s top boundary and the higher of `b`'s cubic and `a`'s lower line,
/// each curve tabulated at 200000 to 800000 points; it grows by the cubic's length, 0.1296, per
/// unit of shift, as a strip that wide should. Within 1%: at 6e-6 the sliver's tip at `c3` is
/// 9.9e-6 wide, inside the zone, and `b`'s curve is carried to `c3` over the stretch where the
/// sliver is narrower than 1.1 zones (a cubic part moved at its end, the curve by up to the gap
/// times `(1 - t)^3`), 1.2e-8 of area (0.53%); from 8e-6 out the answers are within 3e-10.
#[test]
fn a_refit_past_the_section_tolerance_of_a_cut_out_leaves_the_sliver() {
    for (out, truth) in [
        (6e-6, 2.327_600e-6),
        (8e-6, 2.586_738e-6),
        (1e-5, 2.845_876e-6),
        (2e-5, 4.141_561e-6),
        (5e-5, 8.028_595e-6),
    ] {
        let (a, b) = (zone_piece(out), cut_out());
        let left = op(&a, &b, RegionOp::Subtract);
        assert_eq!(left.len(), 1, "{out}: a - b");
        let area = left[0].region.area();
        assert!(
            (area - truth).abs() <= 0.01 * truth,
            "{out}: a - b {area:e} vs {truth:e}"
        );
    }
}

/// A drawing of the ellipse centred at (80, 0), 20 by 10 (SolidCraft sc-911 G26 [45]'s
/// elliptical cut-out), as `n` cells from `phase`: a cubic, then a chord line whose middle lies
/// `sag` inside the ellipse. Each cubic is the 4/3 tan rule's arc (the affine image of a circle's,
/// its middle on the ellipse, within 1e-9 elsewhere); the line's span in the ellipse's angle is
/// that of a chord of the osculating circle with that sag.
fn ellipse_cells(n: usize, phase: f64, sag: f64) -> Vec<Segment> {
    let on = |t: f64| p(80.0 + 20.0 * fmath::cos(t), 10.0 * fmath::sin(t));
    let along = |t: f64| Vec2::new(-20.0 * fmath::sin(t), 10.0 * fmath::cos(t));
    let cell = core::f64::consts::TAU / n as f64;
    let mut segs = Vec::with_capacity(2 * n);
    for i in 0..n {
        let (t0, t3) = (phase + i as f64 * cell, phase + (i + 1) as f64 * cell);
        // the chord's span: sag = h^2 / (8 r) for a chord of length h, r = |x'|^3 / (20 * 10)
        let t1 = t3 - (8.0 * sag * along(t3).length() / 200.0).sqrt();
        let k = 4.0 / 3.0 * fmath::tan((t1 - t0) / 4.0);
        let (c0, c3) = (on(t0), on(t1));
        segs.push(Segment::cubic(
            c0,
            c0 + along(t0) * k,
            c3 - along(t1) * k,
            c3,
        ));
        segs.push(Segment::line(
            c3,
            if i + 1 == n { on(phase) } else { on(t3) },
        ));
    }
    segs
}

/// SolidCraft's sheet (a trapezoid) with the elliptical hole drawn as [`ellipse_cells`].
fn sheet_with_hole(n: usize, phase: f64, sag: f64) -> Region {
    let c = [p(160.0, -50.0), p(160.0, 50.0), p(0.0, 25.0), p(0.0, -25.0)];
    let outer = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let hole = ellipse_cells(n, phase, sag)
        .into_iter()
        .rev()
        .map(|s| s.reversed())
        .collect();
    Region::new(outer, vec![hole], Resolution::DEFAULT).unwrap()
}

/// The elliptical hole drawn twice, each its own way (SolidCraft sc-911 G26 [45],
/// `sheet_surface_cuts::flat_gone`'s square walls, PF4840): cubics and chord lines whose middles
/// lie 1.4e-5 inside the ellipse, 64 cells against 72 from another start, so no vertex is shared
/// and each line runs 1.4e-5 at most from the other drawing's cubics and lines (past the zone,
/// within the section tolerance). The pin (`planar_regions_boolean`) answers `a - b` empty, as it
/// does on the case's own dump (448 cubics and 352 lines against 448 and 432); the two holes lie
/// within its `xsect_tol_3d` of each other all along, one edge by its whole-edge rule. scx
/// answered undecided: the PF4746 reading took only chord ends of chorded curves past the zone,
/// and a line's piece between the other's vertices lay 1e-5 to 1.4e-5 from the other's chain,
/// which no point test decides.
#[test]
fn two_drawings_of_a_hole_with_chord_lines_are_one_curve() {
    let sag = 1.4e-5;
    let (a, b) = (
        sheet_with_hole(64, 0.0, sag),
        sheet_with_hole(72, 0.037, sag),
    );
    assert!(op(&a, &b, RegionOp::Subtract).is_empty(), "a - b");
    assert!(op(&b, &a, RegionOp::Subtract).is_empty(), "b - a");
    let both = op(&a, &b, RegionOp::Intersect);
    assert_eq!(both.len(), 1, "a and b");
    // The holes differ by slivers no thicker than the sag along the ellipse's length (96.9).
    let off = (both[0].region.area() - a.area()).abs();
    assert!(
        off <= 96.9 * sag,
        "a and b {} vs a {}",
        both[0].region.area(),
        a.area()
    );
}

/// The two drawings with chord lines 2.2e-5 deep, past the section tolerance (PF4874): each of
/// `a`'s lines bounds a sliver with `b`'s cubic below it, which the pin keeps (its
/// `test_and_split_two_edges` splits the cubic where the line's ends lie on it, and the two edges
/// part by more than its `xsect_tol_3d`, so `common_edges` leaves them two). `a - b` is `a`'s
/// slivers, one piece per line; the pin (`planar_regions_boolean` at 1.887e-5) answers 64, 48
/// and 32 pieces of 5.435665e-5, 4.076748e-5 and 2.717832e-5. The truth is the area between each
/// of `a`'s lines and the ellipse less where one of `b`'s lines lies deeper still, by the
/// midpoint rule over 4000 steps of the ellipse's angle per line: 5.435802e-5, 4.076851e-5 and
/// 2.717901e-5. scx answered undecided: drawn by its even chords, whose sag is about 5e-5 there,
/// `b`'s cubic ran within the zone of the line's middle.
#[test]
fn chord_lines_deeper_than_the_section_tolerance_leave_their_slivers() {
    let sag = 2.2e-5;
    for (na, nb, phase, truth) in [
        (64, 72, 0.037, 5.435_802e-5),
        (48, 80, 0.2, 4.076_851e-5),
        (32, 40, 0.05, 2.717_901e-5),
    ] {
        let (a, b) = (
            sheet_with_hole(na, 0.0, sag),
            sheet_with_hole(nb, phase, sag),
        );
        let left = op(&a, &b, RegionOp::Subtract);
        assert_eq!(left.len(), na, "{na} x {nb}: a - b");
        let cut: f64 = left.iter().map(|p| p.region.area()).sum();
        assert!(
            (cut - truth).abs() <= 1e-3 * truth,
            "{na} x {nb}: a - b {cut:e} vs {truth:e}"
        );
        let both = op(&a, &b, RegionOp::Intersect);
        assert_eq!(both.len(), 1, "{na} x {nb}: a and b");
        let either = op(&a, &b, RegionOp::Union);
        assert_eq!(either.len(), 1, "{na} x {nb}: a or b");
        // a and b is a less its slivers, a or b is b with them, to within the area the
        // vertices glued within the section tolerance move (a few 1e-6 here; the pin's own
        // a or b is 6% of the slivers off on the swept 64 x 72). The piece count of a - b checks
        // each sliver.
        for (got, want) in [
            (both[0].region.area(), a.area() - cut),
            (either[0].region.area(), b.area() + cut),
        ] {
            assert!(
                (got - want).abs() <= 0.1 * truth,
                "{na} x {nb}: {got} vs {want}"
            );
        }
    }
}

/// As [`chord_lines_deeper_than_the_section_tolerance_leave_their_slivers`] at 128 x 120, phase
/// 0.003 (PF4970): at eight places a chord line of one drawing straddles the other's joint of a
/// cubic and a chord line, the joint `1.1e-5` to `1.8e-5` from the line (past the zone, within the
/// section tolerance), and the other's line runs on along this one. The pin splits each line
/// where the other's vertex lies within its tolerance, each split edge keeping its line, so the
/// stretch of the line before the joint still parts from the other's cubic by the line's
/// `2.2e-5` and bounds a sliver; drawn through the joint, the line was a chord within the
/// section tolerance of the cubic and the sliver was glued (scx answered undecided). The truth
/// (as above, 4000 steps a line): 120 slivers of 1.013686e-4. The pin answers `a and b` and
/// `a or b` 1.018318e-4 and 1.002940e-4 off `a` and `b`, and refuses `a - b` (docs/12
/// chord-line-slivers-subtract-status-1001).
#[test]
fn chord_lines_straddling_the_other_joint_keep_their_slivers() {
    let (sag, truth) = (2.2e-5, 1.013_686e-4);
    let (a, b) = (
        sheet_with_hole(128, 0.0, sag),
        sheet_with_hole(120, 0.003, sag),
    );
    let left = op(&a, &b, RegionOp::Subtract);
    assert_eq!(left.len(), 120, "a - b");
    let cut: f64 = left.iter().map(|p| p.region.area()).sum();
    assert!(
        (cut - truth).abs() <= 0.02 * truth,
        "a - b {cut:e} vs {truth:e}"
    );
    let both = op(&a, &b, RegionOp::Intersect);
    assert_eq!(both.len(), 1, "a and b");
    let either = op(&a, &b, RegionOp::Union);
    assert_eq!(either.len(), 1, "a or b");
    for (got, want) in [
        (a.area() - both[0].region.area(), truth),
        (either[0].region.area() - b.area(), truth),
    ] {
        assert!((got - want).abs() <= 0.02 * truth, "{got:e} vs {want:e}");
    }
}

/// A 10 x 5 flange on `y = 0` and, below it, a bend zone 3 deep whose ends are cubics leaving
/// the flange's corners at an angle, drawn with its corners `d` along `y = 0` outside the
/// flange's: its line runs along the flange's edge and on `d` past each end.
fn flange_and_torn_zone(d: f64) -> (Region, Region) {
    let res = Resolution::DEFAULT;
    let flange = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
            Segment::line(p(10.0, 5.0), p(0.0, 5.0)),
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        ],
        vec![],
        res,
    )
    .unwrap();
    let (left, right) = (p(-d, 0.0), p(10.0 + d, 0.0));
    let zone = Region::new(
        vec![
            Segment::cubic(left, p(0.2, -1.0), p(0.5, -2.0), p(1.0, -3.0)),
            Segment::line(p(1.0, -3.0), p(9.0, -3.0)),
            Segment::cubic(p(9.0, -3.0), p(9.5, -2.0), p(9.8, -1.0), right),
            Segment::line(right, left),
        ],
        vec![],
        res,
    )
    .unwrap();
    (flange, zone)
}

/// PF5277 (SolidCraft `a_tear_of_the_rule_reaches_the_part_the_flat_pattern_and_the_dxf` and
/// `corner_reliefs_at_non_orthogonal_corners_reach_the_flat_pattern_and_the_dxf`, tear corner
/// reliefs): a sheet's flanges united with its bend zones, whose torn ends are cubics from the
/// flanges' corners, each corner drawn by the two a rounding apart (`4e-10` in the case, its
/// zones' points read to 1e-9). Within the zone the two are one vertex: the union is the
/// flange's three sides, the zone's far line and its two cubics, each cubic ending at the
/// corner, with no hairline. Since PF4970 the cubic, put back exact, was carried to the
/// flange's corner over a piece about a zone long (`1.16e-5` in the case), the hairline the
/// flat pattern showed; gate 988 and the pin draw the corner as one vertex. The area is the two
/// operands' (they share only the flange's edge), as the regions measure them. At `d = 4e-7`
/// the cubic starts outside the flange and crosses its side `2e-6` below the corner, where the
/// answer's vertex is: within the zone of the corner.
#[test]
fn a_cubic_ending_a_rounding_off_the_others_corner_meets_it_there() {
    let zone = Resolution::DEFAULT.zone().mm();
    for d in [0.0, 2e-15, 4e-10, -4e-10, 4e-7] {
        let (flange, bend) = flange_and_torn_zone(d);
        let out = op(&flange, &bend, RegionOp::Union);
        assert_eq!(out.len(), 1, "{d:e}");
        let region = &out[0].region;
        assert!(region.holes().is_empty(), "{d:e}");
        let segs = region.outer().segments();
        let shortest = segs
            .iter()
            .map(|s| s.start().distance(s.end()))
            .fold(f64::INFINITY, f64::min);
        assert!(
            segs.len() == 6 && shortest > 1.0,
            "{d:e}: {} segments, the shortest {shortest:e}: {segs:?}",
            segs.len()
        );
        let cubics: Vec<&Segment> = segs
            .iter()
            .filter(|s| matches!(s, Segment::Cubic { .. }))
            .collect();
        assert_eq!(cubics.len(), 2, "{d:e}");
        for corner in [p(0.0, 0.0), p(10.0, 0.0)] {
            assert!(
                cubics
                    .iter()
                    .any(|c| c.start().distance(corner) <= zone || c.end().distance(corner) <= zone),
                "{d:e}: no cubic ends at {corner:?}: {segs:?}"
            );
        }
        let want = flange.area() + bend.area();
        assert!(
            (region.area() - want).abs() <= 1e-9 * want,
            "{d:e}: {} vs {want}",
            region.area()
        );
    }
}
