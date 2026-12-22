// Written for solidcorex. Apache-2.0.
//! A dash pattern carried along the pieces of one path (`scx_drawing::dash_phase`): the pin's
//! unit tests of `cad_geom::path::DashPhase`, on scx types.

use scx_drawing::dash_phase::{DashPhase, DashPiece};
use scx_num::vector2d::Point2;

/// Dashes of 3 with gaps of 0.75.
const PATTERN: [f64; 2] = [3.0, 0.75];

fn p(x: f64) -> Point2 {
    Point2::new(x, 0.0)
}

fn piece(from: f64, to: f64) -> DashPiece {
    DashPiece {
        ends: [p(from), p(to)],
        closed: false,
        same_cell: false,
    }
}

#[test]
fn the_phase_follows_the_lengths_and_a_gap_starts_again() {
    let mut phase = DashPhase::default();
    assert_eq!(
        phase.advance(piece(0.0, 4.0), [1.0, 3.0], &PATTERN, 1e-9),
        Some(0.0)
    );
    // 4 along a pattern 3.75 long
    assert_eq!(
        phase.advance(piece(4.0, 5.0), [1.0], &PATTERN, 1e-9),
        Some(0.25)
    );
    assert_eq!(phase.end(), Some(p(5.0)));
    assert_eq!(
        phase.advance(piece(4.0, 5.0), [1.0], &PATTERN, 1e-9),
        Some(0.0),
        "a piece that starts elsewhere starts again"
    );
    let ring = DashPiece {
        closed: true,
        ..piece(5.0, 5.0)
    };
    assert_eq!(
        phase.advance(ring, [2.0], &PATTERN, 1e-9),
        Some(0.0),
        "a closed piece starts its own run"
    );
    assert_eq!(phase.end(), None, "and ends it");
}

#[test]
fn pieces_join_within_the_tolerance_or_in_one_cell_and_keep_their_points() {
    for (next, same_cell, expected) in [
        (1.0 + 5e-10, false, 1.0),
        (1.0 + 5e-7, true, 1.0),
        (1.0 + 5e-7, false, 0.0),
    ] {
        let mut phase = DashPhase::default();
        phase.advance(piece(0.0, 1.0), [1.0], &PATTERN, 1e-9);
        let on = DashPiece {
            same_cell,
            ..piece(next, 2.0)
        };
        assert_eq!(phase.advance(on, [1.0], &PATTERN, 1e-9), Some(expected));
        assert_eq!(phase.end(), Some(p(2.0)));
    }
}

#[test]
fn what_cannot_be_measured_has_no_phase_and_ends_the_run() {
    let nan = f64::NAN;
    for (at, lengths, pattern, tol) in [
        (piece(1.0, 2.0), [nan, 1.0], &PATTERN[..], 1e-9),
        (piece(1.0, 2.0), [f64::INFINITY, 1.0], &PATTERN, 1e-9),
        // a length below zero, though the two sum to 2
        (piece(1.0, 2.0), [-1.0, 3.0], &PATTERN, 1e-9),
        (piece(nan, 2.0), [1.0, 0.0], &PATTERN, 1e-9),
        (piece(1.0, nan), [1.0, 0.0], &PATTERN, 1e-9),
        (piece(1.0, 2.0), [1.0, 0.0], &[0.0], 1e-9),
        (piece(1.0, 2.0), [1.0, 0.0], &[], 1e-9),
        (piece(1.0, 2.0), [1.0, 0.0], &[3.0, -0.5], 1e-9),
        (piece(1.0, 2.0), [1.0, 0.0], &PATTERN, nan),
        (piece(1.0, 2.0), [1.0, 0.0], &PATTERN, -1.0),
    ] {
        let mut phase = DashPhase::default();
        phase.advance(piece(0.0, 1.0), [1.0], &PATTERN, 1e-9);
        assert_eq!(phase.advance(at, lengths, pattern, tol), None);
        assert_eq!(phase, DashPhase::default());
    }
}
