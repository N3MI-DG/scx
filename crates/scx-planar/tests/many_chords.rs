// Written for solidcorex. Apache-2.0.
//! The chorded Boolean of a region of many curves against one crossing it (PF4791, after
//! SolidCraft G26 [45]'s elliptical cut-out of 124 cubics). Two chords of one region are never
//! intersected with each other (the region is proved free of such contacts at the zone), each
//! chord end is evaluated once, and a point far from a chord on one axis skips its certified
//! test: none of these may change the answer, so the pieces must still split the ellipse
//! exactly.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, RegionPiece, Segment, boolean_chorded};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The ellipse about (80 + `dx`, `dy`) with half-axes 20 and 10 as `n` Hermite cubics.
fn ellipse(n: u32, dx: f64, dy: f64) -> Region {
    let h = core::f64::consts::TAU / f64::from(n);
    let k = 4.0 / 3.0 * fmath::tan(h / 4.0);
    let at = |t: f64| p(80.0 + dx + 20.0 * fmath::cos(t), dy + 10.0 * fmath::sin(t));
    let tan = |t: f64| p(-20.0 * fmath::sin(t), 10.0 * fmath::cos(t));
    let segs = (0..n)
        .map(|i| {
            let (t0, t1) = (h * f64::from(i), h * f64::from((i + 1) % n));
            let (p0, p3, d0, d1) = (at(t0), at(t1), tan(t0), tan(t1));
            Segment::cubic(
                p0,
                p(p0.x + k * d0.x, p0.y + k * d0.y),
                p(p3.x - k * d1.x, p3.y - k * d1.y),
                p3,
            )
        })
        .collect();
    Region::new(segs, vec![], Resolution::DEFAULT).unwrap()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], Resolution::DEFAULT).unwrap()
}

fn op(a: &Region, b: &Region, op: RegionOp) -> Vec<RegionPiece> {
    let res = Resolution::DEFAULT;
    boolean_chorded(&[a], &[b], op, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn area(pieces: &[RegionPiece]) -> f64 {
    pieces.iter().map(|q| q.region.area()).sum()
}

/// A band across the ellipse's narrow end splits it into the part in the band and the rest:
/// one piece each, their areas adding up to the ellipse's to within the chords' sag.
#[test]
fn a_band_across_an_ellipse_of_124_cubics_splits_it_whole() {
    let (e, band) = (ellipse(124, 0.0, 0.0), rect(95.0, -12.0, 110.0, 12.0));
    let inside = op(&e, &band, RegionOp::Intersect);
    let rest = op(&e, &band, RegionOp::Subtract);
    assert_eq!((inside.len(), rest.len()), (1, 1));
    let whole = e.area();
    let sum = area(&inside) + area(&rest);
    assert!((sum - whole).abs() <= 1e-9 * whole, "{sum} vs {whole}");
    // The cap past x = 95 of the true ellipse, to the cubics' fit (far below 1e-6 here).
    let u = fmath::acos(15.0 / 20.0);
    let cap = 20.0 * 10.0 * (u - fmath::sin(u) * fmath::cos(u));
    assert!(
        (area(&inside) - cap).abs() < 1e-4,
        "{} vs {cap}",
        area(&inside)
    );
}

/// Two ellipses of 124 cubics, one moved across the other: their common part and the two
/// differences add up to each.
#[test]
fn two_ellipses_of_124_cubics_overlap_whole() {
    let (a, b) = (ellipse(124, 0.0, 0.0), ellipse(124, 7.0, 3.0));
    let both = op(&a, &b, RegionOp::Intersect);
    let a_only = op(&a, &b, RegionOp::Subtract);
    let b_only = op(&b, &a, RegionOp::Subtract);
    assert_eq!((both.len(), a_only.len(), b_only.len()), (1, 1, 1));
    for (whole, part) in [(a.area(), area(&a_only)), (b.area(), area(&b_only))] {
        let sum = area(&both) + part;
        assert!((sum - whole).abs() <= 1e-9 * whole, "{sum} vs {whole}");
    }
}
