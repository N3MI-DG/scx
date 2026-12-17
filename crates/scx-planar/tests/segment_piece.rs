// Written for solidcorex. Apache-2.0.
//! [`Segment::contains_piece`] (PF1640): the pin's `Seg2::cubic_contains` tests (#21076,
//! `config_certificates.rs`: `a_cubic_cut_by_a_sketch_crossing_keeps_its_source`,
//! `a_trim_starting_near_a_coordinate_turn_keeps_its_source_in_both_directions`) read on the
//! containment itself, plus the edges of its contract; and its conic arm (PF5122, beyond the
//! pin): trimmed ellipse and hyperbola pieces found, off-curve and wrong-weight ones not.

#![allow(clippy::panic)]

use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Segment;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn span() -> Segment {
    Segment::cubic(p(0.0, 0.0), p(2.0, 4.0), p(6.0, -1.0), p(8.0, 2.0))
}

fn part(s: &Segment, a: f64, b: f64) -> Segment {
    let Some(piece) = s.part(a, b) else {
        panic!("a proper part of a cubic");
    };
    piece
}

/// Pin `a_cubic_cut_by_a_sketch_crossing_keeps_its_source`: a trimmed span is a piece of
/// its span either way round; moving one inner control makes it not one.
#[test]
fn a_trimmed_cubic_is_a_piece_of_its_span_either_way_round() {
    let span = span();
    let trimmed = part(&span, 0.125, 0.875);
    assert!(span.contains_piece(&trimmed));
    assert!(span.contains_piece(&trimmed.reversed()));
    let Segment::Cubic { start, c1, c2, end } = trimmed else {
        panic!("a trimmed cubic stays cubic");
    };
    let different = Segment::cubic(start, c1 + Vec2::new(0.0, 1.0), c2, end);
    assert!(!span.contains_piece(&different));
}

/// Pin `a_trim_starting_near_a_coordinate_turn_keeps_its_source_in_both_directions`:
/// `x(t) = 3t(1-t)` turns at the trim, so the piece's start is found on `y`.
#[test]
fn a_trim_starting_near_a_coordinate_turn_is_found_in_both_directions() {
    let span = Segment::cubic(p(0.0, 0.0), p(1.0, 0.125), p(1.0, 0.25), p(0.0, 0.375));
    let piece = part(&span, 0.5 + 1.0 / 1_073_741_824.0 /* 2^-30 */, 0.875);
    assert!(span.contains_piece(&piece));
    assert!(span.contains_piece(&piece.reversed()));
}

/// The whole span is a piece of itself, either way round; a piece running off the span, a
/// different cubic, or any segment that is not a cubic is not.
#[test]
fn the_contract_edges() {
    let span = span();
    assert!(span.contains_piece(&span));
    assert!(span.contains_piece(&span.reversed()));
    let start_part = part(&span, 0.0, 0.25);
    assert!(span.contains_piece(&start_part));
    // A piece of the curve extended past t = 1 (its controls from the blossom at [0.5, 1.25]).
    let Segment::Cubic { start, c1, c2, end } = span else {
        unreachable!()
    };
    let blossom = |s: f64, t: f64, u: f64| {
        let ab = start.lerp(c1, s);
        let bc = c1.lerp(c2, s);
        let cd = c2.lerp(end, s);
        ab.lerp(bc, t).lerp(bc.lerp(cd, t), u)
    };
    let (u, v) = (0.5, 1.25);
    let beyond = Segment::cubic(
        blossom(u, u, u),
        blossom(u, u, v),
        blossom(u, v, v),
        blossom(v, v, v),
    );
    assert!(!span.contains_piece(&beyond));
    let other = Segment::cubic(p(0.0, 0.0), p(2.0, 4.1), p(6.0, -1.0), p(8.0, 2.0));
    assert!(!span.contains_piece(&part(&other, 0.25, 0.75)));
    let chord = Segment::line(p(0.0, 0.0), p(8.0, 2.0));
    assert!(!span.contains_piece(&chord));
    assert!(!chord.contains_piece(&chord));
}

/// A quarter of the ellipse of semi-axes 4 and 2 about (1, -3), turned by 30 degrees: the
/// rational quadratic of weight `sqrt(1/2)` from the end of the major axis to the end of the
/// minor one, held as its rational form (as SolidCraft's sketch ellipse pieces are).
fn quarter_ellipse() -> Segment {
    let (sin, cos) = (0.5_f64, 0.75_f64.sqrt());
    let at = |x: f64, y: f64| p(1.0 + cos * x - sin * y, -3.0 + sin * x + cos * y);
    let Some(arc) = Segment::rational(at(4.0, 0.0), at(4.0, 2.0), at(0.0, 2.0), 0.5_f64.sqrt())
    else {
        panic!("a finite conic of weight in (0, 1)");
    };
    arc
}

fn conic_parts(s: &Segment) -> (Point2, Point2, Point2, f64) {
    let Segment::Conic {
        start,
        apex,
        end,
        weight,
    } = *s
    else {
        panic!("a part of a held conic stays a conic");
    };
    (start, apex, end, weight)
}

/// PF5122: an ellipse arc trimmed at two crossings is a piece of its span either way round,
/// as is a hyperbola's; the whole span is a piece of itself.
#[test]
fn a_trimmed_conic_is_a_piece_of_its_span_either_way_round() {
    let span = quarter_ellipse();
    let trimmed = part(&span, 0.2, 0.7);
    assert!(span.contains_piece(&trimmed));
    assert!(span.contains_piece(&trimmed.reversed()));
    assert!(span.contains_piece(&part(&span, 0.0, 0.375)));
    assert!(span.contains_piece(&part(&span, 0.625, 1.0).reversed()));
    assert!(span.contains_piece(&span));
    assert!(span.contains_piece(&span.reversed()));
    let Some(hyperbola) = Segment::rational(p(0.0, 0.0), p(3.0, 5.0), p(7.0, 1.0), 2.5) else {
        panic!("a finite conic of weight past 1");
    };
    let piece = part(&hyperbola, 0.3, 0.9);
    assert!(hyperbola.contains_piece(&piece));
    assert!(hyperbola.contains_piece(&piece.reversed()));
}

/// PF5122: a piece off the span is not one: its apex moved, its weight changed (the same
/// controls on another conic), a piece of a conic of another weight, a piece running past
/// the span's end, or a segment of another kind.
#[test]
fn off_curve_and_wrong_weight_conic_pieces_are_not_pieces() {
    let span = quarter_ellipse();
    let (start, apex, end, weight) = conic_parts(&part(&span, 0.2, 0.7));
    let moved = Segment::Conic {
        start,
        apex: apex + Vec2::new(1e-6, 0.0),
        end,
        weight,
    };
    assert!(!span.contains_piece(&moved));
    let reweighted = Segment::Conic {
        start,
        apex,
        end,
        weight: weight * (1.0 + 1e-6),
    };
    assert!(!span.contains_piece(&reweighted));
    let (s0, a0, e0, w0) = conic_parts(&span);
    let Some(other) = Segment::rational(s0, a0, e0, w0 * 1.01) else {
        unreachable!()
    };
    assert!(!span.contains_piece(&part(&other, 0.2, 0.7)));
    // The span's own conic past its end: the homogeneous blossom at [0.5, 1.25].
    let blossom = |s: f64, t: f64| {
        let (b0, b1, b2) = ((1.0 - s) * (1.0 - t), (1.0 - s) * t + s * (1.0 - t), s * t);
        let w = b0 + b1 * w0 + b2;
        let x = (b0 * s0.x + b1 * w0 * a0.x + b2 * e0.x) / w;
        let y = (b0 * s0.y + b1 * w0 * a0.y + b2 * e0.y) / w;
        (p(x, y), w)
    };
    let (u, v) = (0.5, 1.25);
    let ((bs, wu), (ba, wm), (be, wv)) = (blossom(u, u), blossom(u, v), blossom(v, v));
    let beyond = Segment::Conic {
        start: bs,
        apex: ba,
        end: be,
        weight: wm / (wu * wv).sqrt(),
    };
    assert!(!span.contains_piece(&beyond));
    assert!(!span.contains_piece(&Segment::line(start, end)));
    assert!(!span.contains_piece(&Segment::cubic(s0, a0, a0, e0)));
}
