// Written for solidcorex. Apache-2.0.
//! The findings on a face's control net, for a client's hints ([`face_net_check`]): the
//! net's nearly coincident points and uneven crease runs
//! ([`NurbsSurface::net_findings`](scx_nurbs_surface::NurbsSurface::net_findings)), and the
//! knots that can be removed within a tolerance ([`KnotCheck`]). Read-only: nothing is
//! built.
//!
//! A port of the pin's ops `surface_cvs::face_net_check` with its `knot_check` and
//! `removed_knots` (#26531), its method kept. The pin removes every knot it can with its
//! estimated running bound (`remove_all_knots`) and then certifies the reduced surface's
//! distance (`srf_deviation::certified_distance`), claiming the removal only when that is
//! within the tolerance. Here the removal itself is certified
//! ([`NurbsSurface::remove_knots`](scx_nurbs_surface::NurbsSurface::remove_knots): a copy is
//! removed only while every cell it touches stays within the tolerance, every rounding
//! counted), so its bound is the certificate and no second distance is taken: the pin's
//! `KnotSkip::PastTolerance` (a removal its own estimate kept but the certificate put past
//! the tolerance) cannot arise.
//!
//! | solidcore at the pin (`solidcore-ops::surface_cvs`) | here |
//! |---|---|
//! | `face_net_check(&Brep, face, max_points, tol)` | [`face_net_check`], the face by id |
//! | `knot_check`, `removed_knots` | the same, private |
//! | `NetCheck`, `KnotCheck`, `KnotSkip`, `RemovedKnot` | [`NetCheck`], [`KnotCheck`], [`KnotSkip`] (no `PastTolerance`, above), [`RemovedKnot`] |
//! | `body.tolerance`, the coincidence tolerance of the net's points | the body's zone, as [`surface_net`]'s ties |

use scx_brep::{Brep, FaceId};
use scx_nurbs_surface::net_check::NetFindings;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::cvs::{SurfaceNet, surface_net, zone};
use crate::error::LocalError;

/// Why a net's knots were not checked for removal ([`KnotCheck::Skipped`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum KnotSkip {
    /// The surface is rational: the pin's check takes polynomial surfaces only.
    Rational,
    /// A knot vector is not clamped (or is periodic).
    Unclamped,
    /// The tolerance is not a positive number.
    Tolerance,
    /// The kernel refused the removal or its bound.
    Failed,
}

/// A knot value removed from a knot vector, and how many times.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RemovedKnot {
    /// The knot's value.
    pub value: f64,
    /// How many times it is removed (at most its multiplicity).
    pub times: usize,
}

/// Which knots of a net can be removed within a tolerance ([`face_net_check`]).
#[derive(Clone, Debug, PartialEq)]
pub enum KnotCheck {
    /// These knots (u, then v) are removed together and the surface stays within `bound` of
    /// itself everywhere.
    Removable {
        /// The knots removed from the u and the v knot vector.
        removed: [Vec<RemovedKnot>; 2],
        /// The control points along u and v after the removal.
        count: [usize; 2],
        /// The removal's certified bound of how far the reduced surface is from the surface
        /// at any parameter, within the tolerance.
        bound: f64,
    },
    /// No knot can be removed within the tolerance.
    NoneRemovable,
    /// The knots were not checked, and why.
    Skipped(KnotSkip),
}

/// The findings on a face's control net ([`face_net_check`]).
#[derive(Clone, Debug, PartialEq)]
pub struct NetCheck {
    /// The net, as [`surface_net`] reads it.
    pub net: SurfaceNet,
    /// The nearly coincident points and uneven crease runs.
    pub findings: NetFindings,
    /// The knots that can be removed within the tolerance.
    pub knots: KnotCheck,
}

/// The knots of `before` that `after` (the same vector with knots removed) no longer holds
/// as often, each value once, ascending.
fn removed_knots(before: &[f64], after: &[f64]) -> Vec<RemovedKnot> {
    let count = |knots: &[f64], k: f64| knots.iter().filter(|&&x| x == k).count();
    let mut out: Vec<RemovedKnot> = Vec::new();
    for &k in before {
        if out.last().is_some_and(|r| r.value == k) {
            continue;
        }
        let times = count(before, k).saturating_sub(count(after, k));
        if times > 0 {
            out.push(RemovedKnot { value: k, times });
        }
    }
    out
}

/// Which knots of `s` can be removed within `tol`: every interior knot along u and v the
/// certified removal takes, the smallest bound first (module docs).
fn knot_check(s: &NurbsSurface<3>, rational: bool, clamped: [bool; 2], tol: f64) -> KnotCheck {
    if !(tol.is_finite() && tol > 0.0) {
        return KnotCheck::Skipped(KnotSkip::Tolerance);
    }
    if rational {
        return KnotCheck::Skipped(KnotSkip::Rational);
    }
    if clamped.contains(&false) {
        return KnotCheck::Skipped(KnotSkip::Unclamped);
    }
    let Ok(reduced) = s.remove_knots(&[ParamAxis::U, ParamAxis::V], [&[], &[]], tol) else {
        return KnotCheck::Skipped(KnotSkip::Failed);
    };
    let dims = |x: &NurbsSurface<3>| [x.points().nrows(), x.points().ncols()];
    let count = dims(&reduced.surface);
    if count == dims(s) {
        return KnotCheck::NoneRemovable;
    }
    KnotCheck::Removable {
        removed: [ParamAxis::U, ParamAxis::V]
            .map(|a| removed_knots(s.knots(a), reduced.surface.knots(a))),
        count,
        bound: reduced.bound,
    }
}

/// The findings on the control net of the NURBS surface face `face` of `body` lies on, for a
/// client's hints: the nearly coincident points and uneven crease runs (the net's ties and
/// the body's zone telling which points are one), and the knots that can be removed within
/// `tol` with their certified bound ([`KnotCheck`]). The net is read as [`surface_net`]
/// reads it (a trimmed face's whole surface), at most `max_points` points. Read-only. The
/// pin's ops `surface_cvs::face_net_check`.
///
/// A `tol` that is not a positive number checks no knots and says so
/// ([`KnotSkip::Tolerance`]); the rest is still found.
///
/// # Errors
///
/// As [`surface_net`].
pub fn face_net_check(
    body: &Brep,
    face: FaceId,
    max_points: usize,
    tol: f64,
) -> Result<NetCheck, LocalError> {
    let net = surface_net(body, face, max_points)?;
    let findings = net.surface.net_findings(&net.ties, zone(body));
    let knots = knot_check(&net.surface, net.is_rational(), net.clamped, tol);
    Ok(NetCheck {
        net,
        findings,
        knots,
    })
}
