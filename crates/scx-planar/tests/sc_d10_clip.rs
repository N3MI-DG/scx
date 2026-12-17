// Written for solidcorex. Apache-2.0.
//! SolidCraft's `feature-frames` `clip_half_plane_cuts_arcs_exactly` (batch D10, row PF5057),
//! restated over scx's region boolean: a disc of radius 260 drawn three ways (four quarter
//! arcs, whose joint at the top is where the tangent line below touches; one whole circle; two
//! half arcs joined at `(+-r, 0)`, the touch inside one of them) kept below the line `y = 100`
//! is the disc less the cap above the chord, `r^2/2 (theta - sin theta)` with
//! `theta = 2 acos(100 / r)`. The half-plane is a box far past the disc. Below the tangent
//! `y = r` the whole disc is kept; above it, only a touch at one point: nothing.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, Segment, boolean};

const R: f64 = 260.0;

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, Vec::new(), Resolution::DEFAULT).unwrap()
}

/// The disc of radius [`R`] about the origin, drawn the three ways.
fn discs() -> [(&'static str, Region); 3] {
    let o = q(0.0, 0.0);
    let on = [q(R, 0.0), q(0.0, R), q(-R, 0.0), q(0.0, -R)];
    let quarters = (0..4)
        .map(|k| Segment::arc(o, on[k], on[(k + 1) % 4], Sense::Forward))
        .collect();
    let halves = vec![
        Segment::arc(o, q(R, 0.0), q(-R, 0.0), Sense::Forward),
        Segment::arc(o, q(-R, 0.0), q(R, 0.0), Sense::Forward),
    ];
    [
        ("quarters", region(quarters)),
        ("whole", region(vec![Segment::circle(o, R, Sense::Forward)])),
        ("halves", region(halves)),
    ]
}

/// The box x within 1000 of 0 and y from `lo` to `hi`.
fn band(lo: f64, hi: f64) -> Region {
    let c = [q(-1000.0, lo), q(1000.0, lo), q(1000.0, hi), q(-1000.0, hi)];
    region(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
    )
}

/// The area of `disc` within `half`, and how many regions that is.
fn kept(disc: &Region, half: &Region) -> (f64, usize) {
    let pieces = boolean(
        &[disc],
        &[half],
        RegionOp::Intersect,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (pieces.iter().map(|p| p.region.area()).sum(), pieces.len())
}

#[test]
fn a_disc_drawn_any_way_kept_below_a_line_loses_the_cap_exactly() {
    let disc = PI * R * R;
    let theta = 2.0 * fmath::acos(100.0 / R);
    let cap = R * R / 2.0 * (theta - fmath::sin(theta));
    for (name, circle) in discs() {
        let (s, n) = kept(&circle, &band(-1000.0, 100.0));
        assert_eq!(n, 1, "{name}");
        assert!(
            (s - (disc - cap)).abs() < 1e-3,
            "{name}: {s} vs {}",
            disc - cap
        );
        // below the tangent at the top: all of it
        let (s, n) = kept(&circle, &band(-1000.0, R));
        assert_eq!(n, 1, "{name}");
        assert!((s - disc).abs() < 1e-3, "{name}: {s} vs {disc}");
        // above the same tangent: the circle only touches it, so nothing
        let (s, n) = kept(&circle, &band(R, 1000.0));
        assert_eq!((n, s), (0, 0.0), "{name}");
    }
}
