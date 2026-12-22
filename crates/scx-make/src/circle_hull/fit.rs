// Written for solidcorex. Apache-2.0.
//! The four arcs' contacts fitted together over one parameter, and the bound of the fit
//! (module docs of [`super`]).

use scx_brep::op::Cx;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::Jet2;
use scx_num::taylor_model::TmN;
use scx_num::vector3d::Point3;

use super::error::CircleHullRefusal;
use super::support::{Arc, Tip};
use crate::error::{MakeError, Refusal};

/// The coefficients of a span's Taylor models: past the cubic's four, enough that the
/// remainder is below the cubic's own deviation.
const TERMS: usize = 8;
/// The most times the sweep is halved. A cubic's deviation falls 16-fold at each halving, so
/// a fit still short of its tolerance here is held by the arithmetic, not by the spans.
const MOST_HALVINGS: u32 = 12;
/// One arc over one span: the cubic's Bernstein coefficients in `q`.
pub(super) type Cubic = [f64; 4];

/// The fit of the four arcs.
#[derive(Debug)]
pub(super) struct Fit {
    /// The ends of the spans, `0` to `1`.
    pub(super) knots: Vec<f64>,
    /// Each arc's cubics, a span each.
    pub(super) rows: [Vec<Cubic>; 4],
    /// The bound of every wall point's distance from the hull's own ruling point (mm).
    pub(super) within: f64,
}

/// What an arc's points may be off by where `q` is exact: its frame's own error and the
/// rounding of the control points written from it. Each is `centre + r (..)` over a weight
/// of at least `1 / (1 + reach^2)`, in under 32 roundings.
fn written(arc: &Arc) -> f64 {
    let c = arc.centre;
    let size = c.x.abs().max(c.y.abs()).max(c.z.abs()) + arc.radius;
    arc.skew + 32.0 * f64::EPSILON * size * (1.0 + arc.reach * arc.reach)
}

/// The cubic of `arc` over `[z0, z1]`, and the bound of how far its points are from the
/// contacts at the same parameter; `None` where it does not run one way.
fn span(arc: &Arc, z0: f64, z1: f64) -> (Option<Cubic>, f64) {
    let h = z1 - z0;
    // At the arc's far end the ruling is tangent to its circle and the contact stands still:
    // the slope there is zero, not its rounded value.
    let end = |z: f64| -> (f64, f64) {
        let jet = arc.contact(Jet2::variable(Ivl::from(z)));
        let (q, slope) = (jet.f.mid(), jet.d1.mid());
        match arc.tip {
            Tip::Start if z == 0.0 => (-arc.reach, slope),
            Tip::Start if z == 1.0 => (arc.reach, 0.0),
            Tip::End if z == 0.0 => (-arc.reach, 0.0),
            Tip::End if z == 1.0 => (arc.reach, slope),
            _ => (q, slope),
        }
    };
    let ((q0, d0), (q1, d1)) = (end(z0), end(z1));
    let cubic = [q0, q0 + d0 * h / 3.0, q1 - d1 * h / 3.0, q1];
    let [a, b, c, d] = cubic;
    let way = arc.reach.signum();
    let onward = (d - a) * way > 0.0 && [b - a, c - b, d - c].iter().all(|&s| s * way >= 0.0);
    // The span's variable `t` in `[-1, 1]`; the ends are dyadic, so this is exact.
    let z = TmN::<TERMS>::from_points(&[f64::midpoint(z0, z1), 0.5 * h]);
    let t = TmN::<TERMS>::from_points(&[0.5, 0.5]);
    let s = TmN::<TERMS>::from_points(&[0.5, -0.5]);
    let three = Ivl::from(3.0);
    let own = (s * s * s).scale(Ivl::from(a))
        + (s * s * t).scale(three * Ivl::from(b))
        + (s * t * t).scale(three * Ivl::from(c))
        + (t * t * t).scale(Ivl::from(d));
    let off = (arc.contact(z) - own).range().mag();
    // A change of `q` moves the point by at most twice the radius times it.
    let within = round_up(2.0 * arc.radius * off) + written(arc);
    let within = if within.is_nan() {
        f64::INFINITY
    } else {
        within
    };
    (onward.then_some(cubic), within)
}

/// The four arcs' cubics over spans they share, halved until every arc is proved within `tol`.
/// The halving refines one fit by its own proved bound; nothing is tried another way.
pub(super) fn fit(arcs: &[Arc; 4], tol: f64, cx: &Cx<'_>) -> Result<Fit, MakeError> {
    let refuse = |proved: f64, at: Point3| {
        MakeError::Refused(Refusal::CircleHull(CircleHullRefusal::Tolerance {
            asked: tol,
            proved,
            at,
        }))
    };
    for arc in arcs {
        let least = written(arc);
        let room = tol.is_finite() && arc.reach.is_finite() && least < tol;
        if !room {
            return Err(refuse(least, arc.point(0.0)));
        }
    }
    let mut out = Fit {
        knots: vec![0.0],
        rows: [const { Vec::new() }; 4],
        within: 0.0,
    };
    // The spans still to fit, the next on top: where it starts, its length, and how many
    // times it is halved.
    let mut todo = vec![(0.0_f64, 1.0_f64, 0_u32)];
    while let Some((z0, h, halvings)) = todo.pop() {
        cx.stop.check()?;
        let fits = arcs.map(|arc| span(&arc, z0, z0 + h));
        let mut worst = 0.0_f64;
        let mut at = None;
        for ((cubic, within), arc) in fits.iter().zip(arcs) {
            if cubic.is_none() || *within > tol {
                at = Some(arc.point(arc.contact(Jet2::variable(Ivl::from(z0))).f.mid()));
            }
            worst = worst.max(*within);
        }
        if let Some(at) = at {
            if halvings >= MOST_HALVINGS {
                return Err(refuse(worst, at));
            }
            let half = 0.5 * h;
            todo.push((z0 + half, half, halvings + 1));
            todo.push((z0, half, halvings + 1));
            continue;
        }
        for (row, (cubic, _)) in out.rows.iter_mut().zip(fits) {
            row.extend(cubic);
        }
        out.knots.push(z0 + h);
        out.within = out.within.max(worst);
    }
    Ok(out)
}
