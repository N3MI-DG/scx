// Written for solidcorex. Apache-2.0.
//! The one rule for when two faces leaving an edge part by no more than a lens thinner
//! than the reach (PF3410). Every reader of an edge's radial order calls it:
//! [`crate::Draft::radial_order`] (the build), the finish's radial check, and scx-check's
//! radial pass and contract (`Contacts::Radial`). So the build and the checks never
//! disagree.
//!
//! **The rule.** At a sample of the edge, two faces `x` and `y` leave it in directions
//! `gap` radians apart (the normal plane's angle, `0 <= gap`). Each face's section by the
//! plane square to the edge bends by its normal curvature along its direction (`bend`,
//! larger further counter-clockwise, as the readers define it). Where the bends order the
//! two against their directions, the faces cross: once at the edge, and again where the
//! section that leaves ahead bends back across the other. The faces are *tied by a lens*
//! when the most they part between the two crossings is no more than `rho`, the reach the
//! edge is read within. Then the lens between them is no place at the resolution (Brett's
//! 12-10 sub-resolution ruling (a)), and the bends order them: that is their order past the
//! lens, wherever they stand apart by more than `rho`.
//!
//! **Why the bound holds.** Both sections lie in the plane square to the edge at the
//! sample, which holds each face's normal and leaving direction: they are the faces' normal
//! sections, curving by their normal curvatures. Take `x`'s direction as the abscissa `s`
//! and the counter-clockwise side as the ordinate. Near the edge each section is a graph:
//! `x`'s `h_x(s)` with `h_x(0) = 0`, `h_x'(0) = 0`, `y`'s `h_y(s)` with `h_y(0) = 0`,
//! `h_y'(0) = tan gap`, and a graph's second derivative is its curvature times
//! `(1 + h'^2)^(3/2)`. Where the bends disagree with the directions (`y` ahead of `x` but
//! bending clockwise of it) let `b` be a lower bound, over the lens, on
//! `h_x'' - h_y''`. Then the ordinate gap `g = h_y - h_x` has `g(0) = 0`, `g'(0) = tan gap`,
//! `g'' <= -b`, so `g(s) <= s tan gap - b s^2 / 2`. Its most is `tan^2 gap / (2 b)`, and `g`
//! is back to zero (the second crossing) by `s = 2 tan gap / b`. A point of `y`'s section
//! stands from `x`'s section by no more than its ordinate gap, so the faces part by at most
//! `tan^2 gap / (2 b)` between the crossings. The rule asks that this be within `rho`.
//!
//! **The bound on `b`.** The bends are read at the sample. Within distance `r` of it a
//! face's normal curvature along a direction moves by at most `4 kmax^2 r` plus the
//! curvatures' rounding: the bound every radial reader already puts on a bend
//! (`bend_spread` in the finish check, the tie slack in [`crate::Draft::radial_order`]),
//! moving by `r` turning the direction by `kmax r` and the bend by about twice `kmax^2 r`,
//! doubled for the change of curvature along the surface. Over the lens `r` is at most the
//! reach plus the lens's length `2 tan gap / b`, and each graph's slope at most
//! `sigma = tan gap + kmax 2 tan gap / b`, so the factor `(1 + h'^2)^(3/2)` adds at most
//! `3 sigma^2` of each curvature (`(1 + t)^(3/2) - 1 <= 3 t` for `t <= 1`). So `b` is the
//! bends' difference less both moves; the rule asks that this leave at least half the
//! difference, which bounds the lens's length and slopes used (at `b = diff / 2`), and that
//! `sigma <= 1`. A pair whose bends tie within those moves is never lens-tied: the readers'
//! own tie rules decide it.
//!
//! No constant beyond the readers' own: `rho` is the edge's reach, the bends and largest
//! curvatures are the faces' own.

/// The relative rounding of a curvature read from a surface's second partials, as the
/// radial readers count it (generous for the analytic kinds, not certified for NURBS).
pub const CURVATURE_SLACK: f64 = 1e-9;

/// One face leaving an edge at a sample, as the lens rule reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leave {
    /// Its section's bend along its direction (larger further counter-clockwise).
    pub bend: f64,
    /// Its surface's largest principal curvature there.
    pub kmax: f64,
}

/// Whether faces `x` and `y`, leaving an edge `gap` radians apart with their bends ordering
/// them the other way, part by no more than `rho` between their two crossings, so their
/// bends order them (module docs). `gap` is the most their directions may be apart, the
/// readers' spreads already added; the caller checks the bends disagree with the
/// directions. `false` where the bends do not part by more than their moves over the lens,
/// the gap is past an eighth of a turn, or any input is not finite.
#[must_use]
pub fn lens_tied(gap: f64, [x, y]: [Leave; 2], rho: f64) -> bool {
    let diff = (x.bend - y.bend).abs();
    if !(gap.is_finite() && diff.is_finite() && rho.is_finite()) || diff <= 0.0 {
        return false;
    }
    if gap.abs() >= 0.25 * core::f64::consts::PI {
        return false;
    }
    let tan = scx_num::fmath::tan(gap.abs());
    let k = x.kmax.max(y.kmax).max(x.bend.abs()).max(y.bend.abs());
    // The lens is at most `2 tan / b` long and its slopes at most `sigma`, with
    // `b >= diff / 2` asked below.
    let length = 4.0 * tan / diff;
    let sigma = tan + k * length;
    if sigma > 1.0 {
        return false;
    }
    let r = rho + length;
    let moved = 4.0 * (x.kmax * x.kmax + y.kmax * y.kmax) * r
        + CURVATURE_SLACK * k
        + 6.0 * k * sigma * sigma;
    let b = diff - moved;
    b >= 0.5 * diff && tan * tan <= 2.0 * b * rho
}

#[cfg(test)]
mod tests {
    use super::{Leave, lens_tied};

    /// A cone (bend about 0.3) and a cylinder of radius 1 crossing along a ruling at
    /// `gap`: tied by a lens only while `gap^2 / (2 b)` is within the reach.
    #[test]
    fn a_shallow_crossing_is_a_lens_within_the_reach() {
        let x = Leave {
            bend: 1.0,
            kmax: 1.0,
        };
        let y = Leave {
            bend: -0.3,
            kmax: 0.3,
        };
        let rho = 1e-5;
        // b is about 1.3 less its move: gap 4e-3 parts by about 6.2e-6.
        assert!(lens_tied(4e-3, [x, y], rho));
        assert!(lens_tied(4e-3, [y, x], rho));
        // gap 6e-3 parts by about 1.4e-5: a lens past the reach.
        assert!(!lens_tied(6e-3, [x, y], rho));
        // Equal bends: no second crossing.
        assert!(!lens_tied(1e-6, [x, x], rho));
    }

    /// Bends that part by less than their move over the lens tie no lens.
    #[test]
    fn bends_within_their_move_tie_no_lens() {
        let x = Leave {
            bend: 1.0,
            kmax: 1.0,
        };
        let y = Leave {
            bend: 1.0 - 1e-6,
            kmax: 1.0,
        };
        assert!(!lens_tied(1e-9, [x, y], 1e-5));
    }
}
