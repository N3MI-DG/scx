// Written for solidcorex. Apache-2.0.
//! A loose segment as chords ([`Segment::polyline`]).

use core::f64::consts::TAU;

use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_profile::Seg2;

/// How near a whole turn (radians) an arc's sweep is one: its two ends are then one point.
const WHOLE_TURN: f64 = 1e-9;

/// Points along `seg`, both ends included, whose chords keep within `tol` of it: a line's two
/// ends, or [`Segment::polyline`]'s. `None` for a curve that is not one (a number not finite, a
/// conic's weight not above 0) or a `tol` not above 0.
pub(crate) fn chords(seg: &Seg2, tol: f64) -> Option<Vec<Point2>> {
    let held = match *seg {
        Seg2::Line { a, b } => return Some(vec![a, b]),
        Seg2::Arc {
            centre,
            radius,
            sweep,
            ..
        } => {
            let (from, to) = (seg.start()?, seg.end()?);
            let sense = if sweep >= 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            if sweep.abs() >= TAU - WHOLE_TURN {
                Segment::circle_seamed_at(centre, radius, from, sense)?
            } else {
                Segment::arc(centre, from, to, sense)
            }
        }
        Seg2::Cubic { p0, p1, p2, p3 } => Segment::bezier(&[p0, p1, p2, p3])?,
        Seg2::Conic { a, apex, b, w } => Segment::conic(a, apex, b, w)?,
        Seg2::Bezier(ref b) => Segment::bezier(b.controls())?,
    };
    held.polyline(tol)
}
