// Written for solidcorex. Apache-2.0.

//! How far a run may be carried on past a net's open end (row PF1992, t2's 1221zzQZ item 1):
//! while both feet stay inside their supports' domains grown as the pin grows them before it
//! traces a fillet past an `extend_before`/`extend_after` end, and no farther than the run's
//! own constraints there (an arc's closing extension, the turn two runs share, a joined end,
//! a law's held span).
//!
//! The pin traces over each base surface's natural domain (`c3_trace_setup`,
//! `fillet_solver/p4.rs`) grown by `domain_extension` (`fillet_solver/trace_reach.rs`):
//! half the domain's size each way (`surface_extension_factor`), and in the directions that
//! run across the edge at least the trace's reach (`sm_ExtendTraceToItsRails`,
//! `fillet_executive/session/trace_reach.rs`, WR-609), the reach in 3D converted to the
//! direction's parameter by the domain's length in 3D through its middle. A direction is
//! across the edge unless the edge's trim tangent at its middle, scaled to 3D proportions,
//! runs along it by 0.9 or more. The trace's step is clipped to those domains and the trace
//! ends where a foot meets their boundary (`StepSolve`'s clip). So the room past an end is
//! decided by both feet, not by one spine interval: a broad support lets the run go on, a
//! foot moving fast across a narrow one stops it.
//!
//! scx's analytic supports have no natural domain in an unbounded direction (the pin's
//! planes and cylinders carry their NURB's, made over the body's face): there the face's
//! own box in that parameter stands for it. A periodic direction is not grown: the run keeps
//! to one period about the face's box (the pin's trace stops where it comes back onto
//! itself, `extension_stops_on_closure`). The along-edge reach at an oblique end is ported
//! ([`along_reach`], the pin's `oblique_end_reach` / `trace_reach_along`). With no closing
//! extension the run's spine limit is a bound the grown domains always meet first
//! ([`Room::caps`]), never a reach.

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_num::domain::ParamDomain;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
use scx_surface::Surface;
use scx_surface::blend::{Blend, RailSpan};

/// The pin's `surface_extension_factor` (`fillet_solver/p1.rs`): half a domain's size.
pub(crate) const SURFACE_EXTENSION: f64 = 0.5;

/// Each support's grown domain, `[u, v]` each `[lo, hi]` (infinite where unclipped).
pub(crate) type Domains = [[[f64; 2]; 2]; 2];

/// The room a run has past each open end ([`super::past_end`], [`Room::spans_until`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Room {
    /// Per end, how far along the spine the run may go on, by its own constraints only (no
    /// reach): an arc's closing extension, a shared turn, a joined or still end, a law held
    /// above half its least value. Infinite where none applies.
    pub(crate) caps: [f64; 2],
    /// Each support's domain grown by the trace's reach ([`grown`]).
    pub(crate) grown: Domains,
}

impl Room {
    /// Whether both feet `uv` lie inside their grown domains.
    pub(crate) fn holds(&self, uv: [Point2; 2]) -> bool {
        self.grown.iter().zip(uv).all(|(axes, p)| {
            let [u, v] = axes;
            u[0] <= p.x && p.x <= u[1] && v[0] <= p.y && p.y <= v[1]
        })
    }

    /// The farthest spine parameter past the span `ends` (`[lo, hi]` of the spans `spans`) at
    /// `end` (0 or 1) to which `spans` carry both feet inside the grown domains and within
    /// [`Room::caps`], read on the spans' own Bézier rails (the existing spans are reused by
    /// the same rule as a march, t2 1221zzQZ: the room must not depend on whether the trace
    /// already reached it). `None` where no span past `from` is admitted.
    pub(crate) fn spans_until(&self, spans: &[RailSpan], from: f64, end: usize) -> Option<f64> {
        let cap = self.caps.get(end).copied()?;
        let mut reached: Option<f64> = None;
        let ordered: Vec<&RailSpan> = if end == 0 {
            spans.iter().rev().collect()
        } else {
            spans.iter().collect()
        };
        for span in ordered {
            let [a, b] = span.t();
            let (near, far) = if end == 0 { (b, a) } else { (a, b) };
            // only the part past `from`
            if (far - from) * dir(end) <= 0.0 {
                continue;
            }
            let start = if (near - from) * dir(end) < 0.0 {
                from
            } else {
                near
            };
            let c = span.controls();
            let at = |t: f64| {
                let s = if b > a { (t - a) / (b - a) } else { 0.0 };
                c.map(|k| bezier(k, s))
            };
            let inside = |t: f64| (t - cap) * dir(end) <= 0.0 && self.holds(at(t));
            if !inside(start) {
                break;
            }
            if inside(far) {
                reached = Some(far);
                continue;
            }
            // the crossing inside this span, by bisection on its rails
            let (mut good, mut bad) = (start, far);
            for _ in 0..52 {
                let mid = 0.5 * (good + bad);
                if inside(mid) {
                    good = mid;
                } else {
                    bad = mid;
                }
            }
            reached = Some(good);
            break;
        }
        reached
    }
}

fn dir(end: usize) -> f64 {
    if end == 0 { -1.0 } else { 1.0 }
}

fn bezier(k: [Point2; 4], s: f64) -> Point2 {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let x = k.iter().zip(w).map(|(p, w)| w * p.x).sum();
    let y = k.iter().zip(w).map(|(p, w)| w * p.y).sum();
    Point2::new(x, y)
}

/// Each of `blend`'s supports' domains grown as the pin grows its base surfaces' before a
/// trace past an end (module docs): `faces` the edge `e`'s faces the supports are read on,
/// `reach` WR-609's (`2 d + r`, [`super`]'s).
pub(crate) fn grown(
    body: &Brep,
    e: EdgeId,
    faces: [FaceId; 2],
    blend: &Blend,
    [reach, along]: [f64; 2],
) -> Domains {
    let supports = blend.supports();
    core::array::from_fn(|j| {
        let (Some(s), Some(&f)) = (supports.get(j), faces.get(j)) else {
            return [[f64::NEG_INFINITY, f64::INFINITY]; 2];
        };
        grown_one(body, e, f, s.surface(), [reach, along])
    })
}

fn grown_one(
    body: &Brep,
    e: EdgeId,
    f: FaceId,
    s: &Surface,
    [reach, along_reach]: [f64; 2],
) -> [[f64; 2]; 2] {
    let d = s.domain();
    let face_box = body.face(f).and_then(scx_brep::Face::uv_box);
    // the natural domain per axis: the surface's own where bounded, the face's box where the
    // surface is unbounded (an analytic support's), none where periodic
    let natural = |p: ParamDomain, boxed: Option<[f64; 2]>| -> Option<[f64; 2]> {
        match p {
            ParamDomain::Bounded(x) => Some([x.min(), x.max()]),
            ParamDomain::Periodic { .. } => None,
            ParamDomain::AtLeast { from, .. } => boxed.map(|[lo, hi]| [lo.max(from), hi]),
            ParamDomain::AtMost { to, .. } => boxed.map(|[lo, hi]| [lo, hi.min(to)]),
            ParamDomain::Unbounded => boxed,
        }
    };
    let u = natural(d.u, face_box.map(|b| [b.min().x, b.max().x]));
    let v = natural(d.v, face_box.map(|b| [b.min().y, b.max().y]));
    let mid = |a: Option<[f64; 2]>| a.map(|[lo, hi]| 0.5 * (lo + hi));
    // the domain's length in 3D through its middle, per axis
    let length = |p: Point2, q: Point2| (s.point(p) - s.point(q)).length();
    let du = match (u, mid(v)) {
        (Some([lo, hi]), Some(m)) => length(Point2::new(lo, m), Point2::new(hi, m)),
        _ => 0.0,
    };
    let dv = match (v, mid(u)) {
        (Some([lo, hi]), Some(m)) => length(Point2::new(m, lo), Point2::new(m, hi)),
        _ => 0.0,
    };
    // the directions across the edge, by its trim tangent at its middle in 3D proportions
    let scale = |a: Option<[f64; 2]>, d3d: f64| match a {
        Some([lo, hi]) if hi > lo => d3d / (hi - lo),
        _ => 0.0,
    };
    let (mut across, mut along_dirs) = ((true, true), (true, true));
    if let Some(t) = trim_tangent(body, e, f) {
        let along = (t.x * scale(u, du), t.y * scale(v, dv));
        let len = scx_num::fmath::hypot(along.0, along.1);
        if len > 0.0 {
            let ratio = (along.0.abs() / len, along.1.abs() / len);
            across = (ratio.0 < 0.9, ratio.1 < 0.9);
            along_dirs = (ratio.0 > 0.1, ratio.1 > 0.1);
        }
    }
    // a collapsed side is not grown through (the pin's `setup_offset_extension`)
    let grow = |a: Option<[f64; 2]>, (across, along): (bool, bool), d3d: f64, sides: [bool; 2]| {
        let Some([lo, hi]) = a else {
            return [f64::NEG_INFINITY, f64::INFINITY];
        };
        let size = hi - lo;
        let mut by = SURFACE_EXTENSION * size;
        if across && d3d > EFF_ZERO_SQRT {
            by = by.max(reach * size / d3d);
        }
        if along && along_reach > 0.0 && d3d > EFF_ZERO_SQRT {
            by = by.max(along_reach * size / d3d);
        }
        let [c_lo, c_hi] = sides;
        [
            if c_lo { lo } else { lo - by },
            if c_hi { hi } else { hi + by },
        ]
    };
    // a periodic direction is not grown: the trace keeps to one period about the face, as the
    // pin's stops where it comes back onto itself (`extension_stops_on_closure`)
    let turn = |p: ParamDomain, boxed: Option<[f64; 2]>, grown: [f64; 2]| match (p, boxed) {
        (ParamDomain::Periodic { period, .. }, Some([lo, hi])) => {
            let mid = 0.5 * (lo + hi);
            [mid - 0.5 * period, mid + 0.5 * period]
        }
        _ => grown,
    };
    let [gu, gv] = [
        grow(
            u,
            (across.0, along_dirs.0),
            du,
            [s.collapsed_side(UMin), s.collapsed_side(UMax)],
        ),
        grow(
            v,
            (across.1, along_dirs.1),
            dv,
            [s.collapsed_side(VMin), s.collapsed_side(VMax)],
        ),
    ];
    [
        turn(d.u, face_box.map(|b| [b.min().x, b.max().x]), gu),
        turn(d.v, face_box.map(|b| [b.min().y, b.max().y]), gv),
    ]
}

/// The edge `e`'s pcurve tangent on face `f` at its middle, where it has one.
fn trim_tangent(body: &Brep, e: EdgeId, f: FaceId) -> Option<scx_num::vector2d::Vec2> {
    let edge = body.edge(e)?;
    edge.uses_on(|x| x.id() == f).find_map(|u| match u.geom() {
        UseGeom::Pcurve { curve, interval } => {
            let t = 0.5 * (interval.min() + interval.max());
            Some(curve.jet::<1>(t, Approach::Above).d[0])
        }
        UseGeom::Point(_) => None,
    })
}

/// The pin's `oblique_end_reach` (`fillet_executive/session/trace_reach.rs`, its
/// `trace_reach_along`): how far past an end vertex a rail can run along the edge `e` where a
/// straight side edge of one of its `faces` leaves that vertex obliquely backward (an obtuse
/// corner): twice the largest `d_rail cos / sin` of those sides' angles with the edge (the sine
/// held at 1e-3 at least), plus `radius`; `0` where there is none or `e` is closed. `tol` reads a
/// side as straight ([`crate::flat::line_of`]).
pub(crate) fn along_reach(
    body: &Brep,
    e: EdgeId,
    faces: [FaceId; 2],
    [d_rail, radius]: [f64; 2],
    tol: f64,
) -> f64 {
    // the pin's `MIN_SLOPE_SIN` and `EFF_ZERO_RAD` (1e-4 degrees)
    const MIN_SLOPE_SIN: f64 = 1.0e-3;
    let eff_zero_rad = 1.0e-4 * core::f64::consts::PI / 180.0;
    let Some(edge) = body.edge(e) else {
        return 0.0;
    };
    let [v0, v1] = edge.ends();
    if v0 == v1 {
        return 0.0;
    }
    let leaving = |x: EdgeId, v| -> Option<scx_num::vector3d::Vec3> {
        let (curve, [t0, t1]) = crate::chain::curve_of(body, x).ok()?;
        let ends = body.edge(x)?.ends();
        let (t, sign, side) = if ends[0] == v {
            (t0, 1.0, Approach::Above)
        } else if ends[1] == v {
            (t1, -1.0, Approach::Below)
        } else {
            return None;
        };
        let d = curve.jet::<1>(t, side).d[0] * sign;
        let len = d.length();
        (len > 0.0).then(|| d * (1.0 / len))
    };
    let mut most = 0.0_f64;
    for v in [v0, v1] {
        let Some(t_fil) = leaving(e, v) else {
            continue;
        };
        let Some(vertex) = body.vertex(v) else {
            continue;
        };
        for side in vertex.edges() {
            let id = side.id();
            let [a, b] = side.ends();
            if id == e || a == b || !side.fins().any(|fin| faces.contains(&fin.face)) {
                continue;
            }
            let Some(t_side) = leaving(id, v) else {
                continue;
            };
            let cos_back = -t_side.dot(t_fil);
            let sin = t_side.cross(t_fil).length();
            if !(cos_back > 0.0 && sin > eff_zero_rad) {
                continue;
            }
            let straight = crate::chain::curve_of(body, id).is_ok_and(|(c, [t0, t1])| {
                scx_num::extent1d::Extent1d::new(t0, t1)
                    .is_some_and(|i| crate::flat::line_of(c, i, tol).is_some())
            });
            if !straight {
                continue;
            }
            let proj = d_rail * (cos_back / sin.max(MIN_SLOPE_SIN));
            if proj.is_finite() {
                most = most.max(proj);
            }
        }
    }
    if most > 0.0 { 2.0 * most + radius } else { 0.0 }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    /// The pin's along-edge reach (`oblique_end_reach`): a prism's top edge from (0, 0) to
    /// (10, 0) whose top face's side leaves its end (10, 0) back toward (14, 10), an obtuse
    /// corner with cot 0.4; the side up the other end, and the vertical edges, leave square.
    /// So the reach is 2 (0.4 d) + r.
    #[test]
    fn an_oblique_straight_side_at_an_end_sets_the_along_reach() {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let at =
            [[0.0, 0.0], [10.0, 0.0], [14.0, 10.0], [0.0, 10.0]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let e = body
            .edges()
            .find_map(|e| {
                let (c, [a, b]) = crate::chain::curve_of(&body, e.id()).ok()?;
                let p = c.point(0.5 * (a + b));
                ((p - Point3::new(5.0, 0.0, 5.0)).length() < 1e-9).then_some(e.id())
            })
            .unwrap();
        let mut fins = body.edge(e).unwrap().fins().map(|f| f.face);
        let faces = [fins.next().unwrap(), fins.next().unwrap()];
        let (d, r) = (1.0, 0.5);
        let got = along_reach(&body, e, faces, [d, r], 1e-9);
        assert!((got - (2.0 * 0.4 * d + r)).abs() < 1e-12, "{got}");
        // the grown domains hold the feet at the edge's middle on both faces
        let blendless = Room {
            caps: [0.0, 0.0],
            grown: [[[-1.0, 1.0], [-1.0, 1.0]], [[0.0, 2.0], [0.0, 2.0]]],
        };
        assert!(blendless.holds([Point2::new(0.5, -1.0), Point2::new(2.0, 0.0)]));
        assert!(!blendless.holds([Point2::new(0.5, -1.0), Point2::new(2.0 + 1e-12, 0.0)]));
    }
}
