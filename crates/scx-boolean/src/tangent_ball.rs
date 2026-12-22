// Written for solidcorex. Apache-2.0.
//! The check of a stated [`Fact::TangentAlong`](crate::Fact::TangentAlong) in stage 4 where the
//! support is a cone (row PF6586): the round a ball leaves rolling inside a cone meets that cone
//! only along its rail. [`crate::tangent_along`] is the same check against a plane, read from
//! the round's net alone; no control row of the net lies on a cone, so this one reads the
//! round's definition.
//!
//! # The proof
//!
//! The round is a [`Blend`] of a circular section and a constant radius `r`, one of its supports
//! the very cone the other face lies on, its ball on the cone's inner side. Each point of its
//! surface lies on the ball of radius `r` about a centre `c` standing `r` off the cone at the
//! rail's point `f` there ([`Blend`]'s definition of a station). Write `h` for the distance
//! inside the cone's surface, of the nappe `f` is on, `a` for the cone's half-angle and `R` for
//! the distance of `f` from the axis.
//!
//! - The inward normal at `f` runs through `c` and meets the axis at `q`, `R / cos a` from `f`.
//!   The ball about `q` of that radius `P` lies in the cone, tangent to it along `f`'s circle.
//!   It holds the round's ball where `r < P`, the two tangent at `f`.
//! - A point `p` of the round's ball at the angle `x` from `f` about `c` has
//!   `|p - q|² = P² - 2 r (P - r) (1 - cos x)`, so `h(p) >= P - |p - q| >= k r (1 - cos x)`,
//!   `k = 1 - r / P`. Nor does the cone's other nappe meet `p`: it is outside this one.
//! - So `h = 0` only at `x = 0`, the rail: the surfaces meet nowhere else, at whatever
//!   section, and the round stands past the cone nowhere.
//! - The net read for the round is within `e` of the definition, `e` the net's bound and the
//!   distance between the face's cone and the support's ([`apart`]: one cone, its frame turned
//!   about the axis or placed elsewhere along it). So the net stands past the cone by no more
//!   than `e`, and a point it shares with the cone has `k r (1 - cos x) <= e`: it is along the
//!   rail, in a strip where the two are within `e / k + e` of each other (the tangent plane at
//!   `f` is outside the cone).
//! - `e` at most half the pair's coincidence and `e / k` at most all of it: where the net does
//!   cross the cone in that strip it is on it by the pair's own reading, and the rail, which
//!   stage 2's edge-face test answers, is the one place they meet. No crossing outside the
//!   strip is left to search for.
//!
//! `R` is bounded below over the whole rail, from the control points of the net's two end rows
//! (one of them is the rail within `e`) span by span: a rational curve of positive weights lies
//! in their hull, so its distance from the axis is at least theirs along any one direction
//! square to the axis. That it is positive also keeps the rail on one nappe, off the apex, so
//! the side read at one of its points is the side everywhere.
//!
//! **The net's bound.** Certified, the check proves. Where the net is a sampled fit, or its
//! certificate stopped at its rounding floor (a round of this size on a cone does), the check
//! holds as far as the net's estimate does and is no proof ([`Contact::Estimated`]): the pair,
//! and with it the result, owes [`scx_num::cert::Owed::TangentContact`], the contact line's
//! distance from both surfaces, in every proof mode. The debt is the contact's own, not read off
//! the round's rail: a Boolean the round has been through keeps its net and writes the rail's
//! records anew, so that the rail of a region cut out of a body names no debt of the net, or
//! another one.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Section, Size, Support};
use scx_surface::{Cone, Definition, NetProof, Surface};

/// What the check of a round against its cone found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Contact {
    /// The two meet only along the rail.
    Proved,
    /// They do as far as the net's sampled distance holds, not a bound: the pair owes
    /// [`Owed::TangentContact`](scx_num::cert::Owed::TangentContact).
    Estimated,
    /// Not this case, or not proved. It refutes nothing.
    NoProof,
}

/// Whether `round` and `cone` meet only along the round's rail on the cone, `reach` the pair's
/// coincidence (module docs).
pub(crate) fn meets_along(cone: &Cone, round: &Surface, reach: f64) -> Contact {
    let Surface::Procedural(p) = round else {
        return Contact::NoProof;
    };
    let Definition::Blend(b) = p.definition() else {
        return Contact::NoProof;
    };
    let base = b.base();
    let blend = base.blend();
    // The definition as built: a placed one's supports are not where the face is, and one cut
    // or run on across the section ends on no rail.
    if *b.place() != Affine::IDENTITY || b.across().is_some() {
        return Contact::NoProof;
    }
    let (Section::Circle, Size::Constant(r)) = (blend.section(), blend.size()) else {
        return Contact::NoProof;
    };
    let r = r.mm();
    let t = base.along().min();
    let Some(between) = blend
        .supports()
        .iter()
        .filter(|s| s.leads().is_empty())
        .find_map(|s| stands_inside(cone, s, t, base.net()))
    else {
        return Contact::NoProof;
    };
    let (bound, found) = if let NetProof::Certified { bound } = p.proof() {
        (bound, Contact::Proved)
    } else {
        // no bound: the estimate of a net built deferred or by the sampled fit, or that of one
        // whose certificate stopped at its rounding floor, every span there sampled
        let estimate = base
            .deferred()
            .map(|(most, _)| most)
            .or_else(|| base.sampled())
            .or_else(|| base.floor_sampled_over(base.along(), false, 0.5 * reach));
        let Some(most) = estimate else {
            return Contact::NoProof;
        };
        (most, Contact::Estimated)
    };
    let e = (Ivl::from(bound) + Ivl::from(between)).hi;
    let Some(least) = least_radius(cone, base.net()) else {
        return Contact::NoProof;
    };
    let slope = Ivl::from(cone.slope());
    // 1 / cos a
    let sec = (Ivl::from(1.0) + slope * slope).sqrt();
    let to_axis = (Ivl::from(least) - Ivl::from(e)) * sec;
    if !(e.is_finite() && to_axis.lo > r) {
        return Contact::NoProof;
    }
    let k = Ivl::from(1.0) - Ivl::from(r) / to_axis;
    if e <= 0.5 * reach && k.lo > 0.0 && (Ivl::from(e) / k).hi <= reach {
        found
    } else {
        Contact::NoProof
    }
}

/// Whether the rail of `round` on `cone` is the row of `round` where its second parameter is the
/// greatest of `uv`, a face's box on it (`true`), or the least: the row holds the ball's foot on
/// the cone, a point of the definition, within `reach`. `None` where neither does, or both.
pub(crate) fn rail_is_high(
    cone: &Cone,
    round: &Surface,
    uv: &Extent2d,
    reach: f64,
) -> Option<bool> {
    let Surface::Procedural(p) = round else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let base = b.base();
    let t = base.along().min();
    let s = base
        .blend()
        .supports()
        .iter()
        .filter(|s| s.leads().is_empty())
        .find(|s| stands_inside(cone, s, t, base.net()).is_some())?;
    let ((Surface::Cone(of), _) | (_, Some(Surface::Cone(of)))) = (s.surface(), s.analytic())
    else {
        return None;
    };
    let foot = of.point(s.rail().point(t));
    let at = |v: f64| round.point(Point2::new(t, v)).distance(foot) <= reach;
    match (at(uv.y_min()), at(uv.y_max())) {
        (true, false) => Some(false),
        (false, true) => Some(true),
        _ => None,
    }
}

/// Where `s` is `cone` with the ball on its inner side, read at the rail's `t`: how far the two
/// cones may stand apart over `net`.
fn stands_inside(cone: &Cone, s: &Support, t: f64, net: &NurbsSurface<3>) -> Option<f64> {
    let ((Surface::Cone(of), _) | (_, Some(Surface::Cone(of)))) = (s.surface(), s.analytic())
    else {
        return None;
    };
    let between = apart(cone, of, net)?;
    let uv = s.rail().point(t);
    let n = of.normal(uv)?;
    let v = of.point(uv) - of.frame().origin();
    let z = *of.frame().z();
    let out = v - z * v.dot(z);
    (Vec3::from(n).dot(out) * s.side().sign() < 0.0).then_some(between)
}

/// An upper bound of the distance from a point of `of` to `cone`, over the ball about `of`'s
/// origin that holds `net`: at a height `h` up `of`'s axis the point's height and its distance
/// from the axis differ between the two frames by no more than the axes' offset and `L` times
/// the angle between them, and the two radii there by the difference at the origin and `L`
/// times that of the slopes. `None` where a bound is not finite.
fn apart(cone: &Cone, of: &Cone, net: &NurbsSurface<3>) -> Option<f64> {
    let v3 = |x: f64, y: f64, z: f64| [Ivl::from(x), Ivl::from(y), Ivl::from(z)];
    let less = |a: [Ivl; 3], b: [Ivl; 3]| {
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        [ax - bx, ay - by, az - bz]
    };
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| {
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        ax * bx + ay * by + az * bz
    };
    let len = |a: [Ivl; 3]| dot(a, a).sqrt();
    let (o, p) = (cone.frame().origin(), of.frame().origin());
    let (z, w) = (*cone.frame().z(), *of.frame().z());
    let (z, w) = (v3(z.x, z.y, z.z), v3(w.x, w.y, w.z));
    let p = v3(p.x, p.y, p.z);
    let mut reach = Ivl::from(0.0);
    for q in net.points().points() {
        let l = len(less(v3(q[0], q[1], q[2]), p));
        if l.hi.is_nan() {
            return None;
        }
        if l.hi > reach.hi {
            reach = Ivl::from(l.hi);
        }
    }
    let from = less(p, v3(o.x, o.y, o.z));
    let up = dot(from, z);
    let [zx, zy, zz] = z;
    let side = len(less(from, [zx * up, zy * up, zz * up]));
    let (sc, so) = (Ivl::from(cone.slope()), Ivl::from(of.slope()));
    let wide = Ivl::from(cone.radius().mm()) + sc * up - Ivl::from(of.radius().mm());
    let most = |x: Ivl| Ivl::from(x.lo.abs().max(x.hi.abs()));
    let lean = len(less(z, w));
    let gap =
        side + most(wide) + reach * most(sc - so) + reach * lean * (Ivl::from(1.0) + most(sc));
    gap.hi.is_finite().then_some(gap.hi)
}

/// A lower bound of the distance from `cone`'s axis to the net's two end rows, `v` at its least
/// and greatest: `None` where a span of them is not proved off the axis.
fn least_radius(cone: &Cone, net: &NurbsSurface<3>) -> Option<f64> {
    let (o, z) = (cone.frame().origin(), *cone.frame().z());
    let along = net.knot_vector(ParamAxis::U);
    let (nu, nv) = (
        along.point_count(),
        net.knot_vector(ParamAxis::V).point_count(),
    );
    let points = net.points().points();
    if let Some(w) = net.weights()
        && !w.points().iter().all(|w| *w > 0.0)
    {
        return None;
    }
    let p = along.degree();
    let mut least = f64::INFINITY;
    for j in [0, nv.checked_sub(1)?] {
        // every run of `p + 1` control points: each span's are one of them
        for first in 0..nu.checked_sub(p)? {
            let mut from = Vec::with_capacity(p + 1);
            for i in first..=first + p {
                let q = points.get(i * nv + j)?;
                from.push([
                    Ivl::from(q[0]) - Ivl::from(o.x),
                    Ivl::from(q[1]) - Ivl::from(o.y),
                    Ivl::from(q[2]) - Ivl::from(o.z),
                ]);
            }
            // their mean direction square to the axis; any would do
            let mean = from.iter().fold(Vec3::ZERO, |m, q| {
                let [x, y, z] = q.map(Ivl::mid);
                m + Vec3::new(x, y, z)
            });
            let d = mean - z * mean.dot(z);
            // square to the axis and of unit length but for rounding, which the bound pays
            let dot = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| a * x + b * y + c * z;
            let axis = [z.x, z.y, z.z].map(Ivl::from);
            let [dx, dy, dz] = [d.x, d.y, d.z].map(Ivl::from);
            let up = dot([dx, dy, dz], axis) / dot(axis, axis);
            let [ax, ay, az] = axis;
            let d = [dx - ax * up, dy - ay * up, dz - az * up];
            let len = dot(d, d).sqrt();
            for q in &from {
                let x = dot(*q, d) / len;
                // NaN is no bound either
                if x.lo.is_nan() || x.lo <= 0.0 {
                    return None;
                }
                least = least.min(x.lo);
            }
        }
    }
    least.is_finite().then_some(least)
}
