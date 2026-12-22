// Written for solidcorex. Apache-2.0.
//! A dash pattern carried on along consecutive pieces of one path ([`DashPhase`]): where in its
//! pattern each piece's dashes start, so a line drawn in several pieces dashes as one line (the
//! pin's `cad_geom::path::DashPhase`).

use scx_num::vector2d::Point2;

/// One piece of a dashed path, for [`DashPhase::advance`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DashPiece {
    /// Where the piece starts and ends.
    pub ends: [Point2; 2],
    /// Whether it is a closed loop, which begins and ends its own run.
    pub closed: bool,
    /// Whether the caller holds the piece's start and [`DashPhase::end`] to be one point though
    /// they are further apart than the join tolerance: they print in one cell of its grid.
    pub same_cell: bool,
}

/// The dash phase carried along consecutive pieces of one path. The caller decides when a change
/// of source or visibility starts a new run ([`DashPhase::default`]).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct DashPhase {
    phase: f64,
    end: Option<Point2>,
}

impl DashPhase {
    /// Where the last piece ended, for a caller's own test of [`DashPiece::same_cell`]; `None` at
    /// the start of a run.
    #[must_use]
    pub fn end(&self) -> Option<Point2> {
        self.end
    }

    /// The phase at the start of `piece`, whose segments have the `lengths` in path order; the
    /// piece's own length is then carried on to the next.
    ///
    /// A piece that starts further than `join_tolerance` from the last one's end (and not in the
    /// [same cell](DashPiece::same_cell)) starts a new run, at phase 0. `None`, and a new run
    /// after it, for an end that is not finite, a tolerance, length or dash that is not finite or
    /// is below zero, or a `pattern` of no length.
    pub fn advance(
        &mut self,
        piece: DashPiece,
        lengths: impl IntoIterator<Item = f64>,
        pattern: &[f64],
        join_tolerance: f64,
    ) -> Option<f64> {
        let last = core::mem::take(self);
        let (phase, next) = last.over(piece, lengths, pattern, join_tolerance)?;
        *self = next;
        Some(phase)
    }

    /// The phase `piece` starts at, and what is carried on from its end.
    fn over(
        self,
        piece: DashPiece,
        lengths: impl IntoIterator<Item = f64>,
        pattern: &[f64],
        join_tolerance: f64,
    ) -> Option<(f64, Self)> {
        let measure = |x: f64| (x.is_finite() && x >= 0.0).then_some(x);
        let total = |xs: &mut dyn Iterator<Item = f64>| {
            let mut sum = 0.0;
            for x in xs {
                sum += measure(x)?;
            }
            measure(sum)
        };
        let [start, end] = piece.ends;
        if !(start.is_finite() && end.is_finite()) {
            return None;
        }
        let reach = measure(join_tolerance)?;
        let length = total(&mut lengths.into_iter())?;
        let period = total(&mut pattern.iter().copied()).filter(|p| *p > 0.0)?;
        let joined = !piece.closed
            && self
                .end
                .is_some_and(|last| last.distance(start) <= reach || piece.same_cell);
        let phase = if joined { self.phase } else { 0.0 };
        let next = measure((phase + length).rem_euclid(period))?;
        Some((
            phase,
            Self {
                phase: next,
                end: (!piece.closed).then_some(end),
            },
        ))
    }
}
