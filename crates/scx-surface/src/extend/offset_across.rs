// Written for solidcorex. Apache-2.0.
//! An offset surface continued past a side by a distance across the offset itself
//! ([`extend_offset_across`]).
//!
//! The pin's `offset_extended` asks the distance of the offset's base: past the straight side of
//! a cylinder of radius 10 offset by 2, an ask of 3 runs 3.6 along the offset. That is the reach
//! a shell's walls are continued by ([`extend_offset_by_distance`]); a face the user grows by a
//! distance is measured on its own surface, and the base's ask that gives it is found here.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, ParamAxis};

use super::{
    ACROSS_STOP, ByDistance, ContinueAs, extend_by_distance, extend_offset_by_distance, flipped,
    offset_side,
};
use crate::blend::{GAUSS_NODES, GAUSS_WEIGHTS};
use crate::procedural::{Definition, Offset};
use crate::{Result, Surface, SurfaceError};

/// How near the length is met, relative to the distance: a few of the base's own stops, below
/// which its answers are its rounding.
const MET: f64 = 4.0 * ACROSS_STOP;

/// Secant steps to the base's ask: the length across is as smooth in it as the offset is.
const STEPS: usize = 24;

/// The most panels a piece's length is read on.
const PANELS: u32 = 1 << 12;

/// An offset surface continued past side `side` of its face box `dom` so that the length across
/// the offset, at the side's middle, is `distance`: [`extend_offset_by_distance`] with the ask of
/// its base that gives that length. [`ByDistance::bound`] is measured (by quadrature of the
/// offset's speed), not proved.
///
/// # Errors
///
/// Those of [`extend_offset_by_distance`]; [`SurfaceError::NotReached`] where no ask of the base
/// gives the length (the offset folds short of it).
pub fn extend_offset_across(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    let offset = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => Some(o),
            _ => None,
        },
        _ => None,
    };
    let Some(o) = offset else {
        // refused there as no offset
        return extend_offset_by_distance(surface, dom, side, distance, how, budget, stop);
    };
    let not_reached = || SurfaceError::NotReached { distance };
    let (base_dom, base_side) = (flipped(dom, o.flip()), offset_side(side, o.flip()));
    let mut last: Option<(f64, f64)> = None;
    let mut ask = distance;
    for _ in 0..STEPS {
        if !(ask.is_finite() && ask > 0.0) {
            return Err(not_reached());
        }
        let base = extend_by_distance(o.base(), base_dom, base_side, ask, how)?;
        let ran = length_across(o, &base, base_dom, base_side).ok_or_else(not_reached)?;
        let off = ran - distance;
        if off.abs() <= MET * distance {
            let made = extend_offset_by_distance(surface, dom, side, ask, how, budget, stop)?;
            return Ok(ByDistance {
                bound: off.abs() + base.bound * (ran / ask),
                ..made
            });
        }
        let next = match last {
            Some((a, f)) if f != off => ask - off * (ask - a) / (off - f),
            _ => ask * distance / ran,
        };
        last = Some((ask, off));
        ask = next;
    }
    Err(not_reached())
}

/// The length of the offset `o` of `base`'s surface across `side`, from `from`'s side to the
/// grown one, at the side's middle. `None` where the offset has no speed there, or its length does
/// not settle.
fn length_across(o: &Offset, base: &ByDistance, from: Extent2d, side: Boundary) -> Option<f64> {
    let s = &base.extended.surface;
    let (axis, mid, a, b) = match side {
        Boundary::UMin => (
            ParamAxis::U,
            from.y_interval().mid(),
            base.to.x_min(),
            from.x_min(),
        ),
        Boundary::UMax => (
            ParamAxis::U,
            from.y_interval().mid(),
            from.x_max(),
            base.to.x_max(),
        ),
        Boundary::VMin => (
            ParamAxis::V,
            from.x_interval().mid(),
            base.to.y_min(),
            from.y_min(),
        ),
        Boundary::VMax => (
            ParamAxis::V,
            from.x_interval().mid(),
            from.y_max(),
            base.to.y_max(),
        ),
    };
    let speed = |t: f64| {
        let uv = match axis {
            ParamAxis::U => Point2::new(t, mid),
            ParamAxis::V => Point2::new(mid, t),
        };
        let v = velocity(s, uv, axis, o.distance().mm())?;
        let l = o.place().apply_vec(v).length();
        l.is_finite().then_some(l)
    };
    let mut ends = vec![a];
    ends.extend(s.piece_breaks(axis, a, b)?);
    ends.push(b);
    let mut total = 0.0;
    for w in ends.windows(2) {
        let &[lo, hi] = w else { continue };
        let mut panels = 1;
        let mut seen = panelled(&speed, lo, hi, panels)?;
        loop {
            panels *= 2;
            if panels > PANELS {
                return None;
            }
            let finer = panelled(&speed, lo, hi, panels)?;
            let settled = (finer - seen).abs() <= 0.1 * ACROSS_STOP * finer;
            seen = finer;
            if settled {
                break;
            }
        }
        total += seen;
    }
    Some(total)
}

/// Gauss-Legendre's 8-point rule for the integral of `f` over `lo..hi` in `panels` equal parts.
fn panelled(f: &impl Fn(f64) -> Option<f64>, lo: f64, hi: f64, panels: u32) -> Option<f64> {
    let half = 0.5 * (hi - lo) / f64::from(panels);
    let mut sum = 0.0;
    for i in 0..panels {
        let mid = lo + half * f64::from(2 * i + 1);
        for (&(x, _), &(w, _)) in GAUSS_NODES.iter().zip(&GAUSS_WEIGHTS) {
            sum += w * (f(mid - half * x)? + f(mid + half * x)?);
        }
    }
    Some(sum * half)
}

/// The velocity along `axis` of the offset of `s` by `d` along its normal, at `uv`:
/// `S_t + d n_t`. `None` where `s` is singular.
fn velocity(s: &Surface, uv: Point2, axis: ParamAxis, d: f64) -> Option<Vec3> {
    let jet = s.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (st, sut, svt) = match axis {
        ParamAxis::U => (su, jet.get(2, 0)?, jet.get(1, 1)?),
        ParamAxis::V => (sv, jet.get(1, 1)?, jet.get(0, 2)?),
    };
    let normal = su.cross(sv);
    let n = normal.normalized()?.as_vec();
    let turn = sut.cross(sv) + su.cross(svt);
    Some(st + (turn - n * n.dot(turn)) * (d / normal.length()))
}
