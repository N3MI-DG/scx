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
