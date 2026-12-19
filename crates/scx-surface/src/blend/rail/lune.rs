// Written for solidcorex. Apache-2.0.
//! The ball's lune at a valley's change-over (row PF5338).
//!
//! Where a round's support turns across a knot line toward the ball (a valley), the sampled
//! trace joins the two pieces at the change-over station ([`super::Blend::rail_joint_sampled`]):
//! one ball touches the other support at its foot `w` and the two pieces at `pa` (the near
//! piece) and `pb` (the far piece) at once. The centre curve turns there, about the axis
//! from the centre to `w`, from the near piece's round to the far piece's, and the true
//! round between them is that ball's own sphere: the spherical triangle of three great
//! arcs, `w` to `pa` (the near round's last section), `w` to `pb` (the far round's first)
//! and `pa` to `pb` in the plane through the centre and the two feet ([`ValleyLune`]).
//!
//! The ball touches neither piece between `pa` and `pb`, and never the line: a ball tangent
//! to both sides of a fold that turns by `theta` toward it stands `r (sec(theta / 2) - 1)`
//! off the fold's line (two planes; curved pieces differ by their curvature), its two
//! contacts `2 r tan(theta / 2)` apart. That is the geometry, not a station's error: no ball
//! of the round can reach the line, and the material between the arc `pa`-`pb` and the
//! pieces is a sliver as thick as that ([`ValleyLune::off`]). On hell.sc's Fillet5 (D59's
//! chamfer, a 0.363 deg fold at the contact, radius 6.1) the feet stand 0.034153 apart and
//! the fold's line 2.69e-5 off the ball: 2.7 times the default resolution.

use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{JointContact, KnotLine, RailError, RailJoint, secant};
use crate::blend::Spine;

/// The most doublings [`ValleyLune::stations`] takes to bracket a piece's station from the
/// spine's kink.
const BRACKET_ROUNDS: usize = 60;

/// The ball's sphere between two pieces' rounds at a valley's change-over (the module docs):
/// the spherical triangle `other`, `feet[0]`, `feet[1]` on the sphere about `centre`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ValleyLune {
    /// The ball's centre.
    pub centre: Point3,
    /// The ball's radius.
    pub radius: f64,
    /// The foot on the support that does not fold: the triangle's apex, where the two
    /// pieces' rounds' sections meet.
    pub other: Point3,
    /// The feet on the folded support: the near piece's, then the far piece's.
    pub feet: [Point3; 2],
    /// The folded support's knot line the pieces meet on (row PF5338 s4d: where it crosses
    /// the plane of the arc between the feet, the sliver's corner).
    pub line: KnotLine,
}

impl ValleyLune {
    /// The lune of `joint` where it is a valley's change-over ([`JointContact::Valley`]: each
    /// piece's foot on its own side of the line, t2 1218zzBI): its near and far stations one
    /// ball, their centres within `reach` of each other and each `radius` from its feet
    /// within `reach`, their feet on the other support within `reach`, and their feet on
    /// the folded support (`joint.net`'s line's) apart by more than `reach`. `None` for any
    /// other joint: a ridge's, whose two balls stand apart (however near: a shallow ridge's
    /// balls are within any `reach` of each other, its far foot on the near piece's side),
    /// one whose feet's sides are not settled, or one across a line the round crosses
    /// smoothly.
    #[must_use]
    pub fn of(joint: &RailJoint, reach: f64) -> Option<Self> {
        if joint.contact != JointContact::Valley {
            return None;
        }
        let (a, b) = (joint.near_knot.near(), joint.far_knot.near());
        let s = joint.net.line.support;
        let o = s ^ 1;
        let (pa, pb) = (*a.feet.get(s)?, *b.feet.get(s)?);
        let (wa, wb) = (*a.feet.get(o)?, *b.feet.get(o)?);
        let radius = a.offsets[0];
        let one = |p: Point3| (p.distance(a.centre) - radius).abs() <= reach;
        (a.centre.distance(b.centre) <= reach
            && a.offsets == b.offsets
            && a.offsets[0] == a.offsets[1]
            && radius > 0.0
            && wa.distance(wb) <= reach
            && pa.distance(pb) > reach
            && [pa, pb, wa].into_iter().all(one))
        .then_some(Self {
            centre: a.centre,
            radius,
            other: wa,
            feet: [pa, pb],
            line: joint.net.line,
        })
    }

    /// How far `q` stands outside the ball: its distance from the centre less the radius
    /// (below 0 inside). At a point of the fold's line, how far the ball misses it.
    #[must_use]
    pub fn off(&self, q: Point3) -> f64 {
        q.distance(self.centre) - self.radius
    }

    /// The angle at the apex between the arcs to the two feet: how far the centre curve
    /// turns about the axis from the centre to [`ValleyLune::other`] (the two rounds'
    /// sections' planes hold that axis). `None` where a foot lies on the axis.
    #[must_use]
    pub fn turn(&self) -> Option<f64> {
        let axis = (self.other - self.centre).normalized()?.as_vec();
        let across = |p: Point3| -> Option<Vec3> {
            let d = p - self.centre;
            Some((d - axis * d.dot(axis)).normalized()?.as_vec())
        };
        let (x, y) = (across(self.feet[0])?, across(self.feet[1])?);
        Some(scx_num::fmath::atan2(x.cross(y).length(), x.dot(y)))
    }

    /// The same lune with its two pieces' roles exchanged: the far piece's foot first. A
    /// march down the spine meets the piece above first (its near piece); the lune up the
    /// spine is this (t2 1218zzAB: each piece's foot its own, row PF5338).
    #[must_use]
    pub const fn reversed(self) -> Self {
        Self {
            feet: [self.feet[1], self.feet[0]],
            ..self
        }
    }

    /// Each piece's own station (row PF5338 s4d2): the spine parameter where that piece's
    /// family of sections passes through the ball's centre, the near piece's (the march's
    /// side, `dir` its sign along the spine) then the far piece's; the change-over `t`
    /// for both where the spine turns smoothly there.
    ///
    /// Where the spine itself kinks at the fold (an edge lying on the folded support kinks
    /// where it crosses the knot line), the sections jump there: the near side's plane at
    /// the kink `k` has passed the centre already, the far side's has not reached it. Each
    /// piece's section through the centre is then on its own side of `k`, and between them
    /// the ball is the lune's alone: on hell.sc's folded block, the near (fallen) piece's
    /// at 19.981, square to its own segment, the far piece's at 20.019, at `x = 19.98`.
    /// Read past `k`, either piece's centres leave the ball and come back, and its round
    /// folds over itself. A kink is one of the spine's breaks within `window`; at one that
    /// does not fan over the centre so (a smooth or turning spine), both stations are `t`.
    ///
    /// `None` where more than one kink fans over the centre, or a piece's station is not
    /// bracketed on its own side of the kink, or the secant's rounds run out.
    #[must_use]
    pub fn stations(&self, spine: &Spine, t: f64, dir: f64, window: [f64; 2]) -> Option<[f64; 2]> {
        let [near_side, far_side] = if dir > 0.0 {
            [Approach::Below, Approach::Above]
        } else {
            [Approach::Above, Approach::Below]
        };
        // how far the centre stands ahead (along the march) of the section's plane at `s`
        let ahead = |s: f64, side: Approach| -> Option<f64> {
            let d = spine.tangent_dir(s, side)?.as_vec();
            let p = spine.jet::<0>(s, side).point;
            let a = dir * (self.centre - p).dot(d);
            a.is_finite().then_some(a)
        };
        let mut fans = Vec::new();
        for k in spine.breaks(window[0], window[1]) {
            if ahead(k, near_side)? < 0.0 && ahead(k, far_side)? > 0.0 {
                fans.push(k);
            }
        }
        let k = match fans[..] {
            [] => return Some([t, t]),
            [k] => k,
            _ => return None,
        };
        // the piece's station on its side of `k`, `toward` the way from `k` into it
        let station = |side: Approach, toward: f64| -> Option<f64> {
            let at_k = ahead(k, side)?;
            let speed = spine.jet::<1>(k, side).d.first()?.length();
            let mut step = 2.0 * at_k.abs() / speed;
            if !(step > 0.0 && step.is_finite()) {
                return None;
            }
            let lead = |s: f64| -> Result<((), f64), RailError> {
                // the secant's bracket is negative at `k`: the near piece's plane has passed
                // the centre there and leads it further in, the far piece's has not
                let g = ahead(s, side).ok_or(RailError::KnotLine { t: [k, k] })?;
                Ok(((), if toward * dir < 0.0 { g } else { -g }))
            };
            for _ in 0..BRACKET_ROUNDS {
                let s = k + toward * step;
                if !spine.within(s) || !spine.breaks(k.min(s), k.max(s)).is_empty() {
                    return None;
                }
                let ((), gs) = lead(s).ok()?;
                if gs > 0.0 {
                    let ((), gk) = lead(k).ok()?;
                    let reach = 1.0e-12 * (1.0 + k.abs());
                    return secant(&lead, [k, s], [gk, gs], reach).map(|(x, ())| x);
                }
                step *= 2.0;
            }
            None
        };
        Some([station(near_side, -dir)?, station(far_side, dir)?])
    }

    /// The unit normal of the plane through the centre and the two feet, which holds the
    /// great arc from foot to foot (the triangle's side on the folded support), oriented
    /// from the near foot's side toward the far one's about the centre. `None` where the
    /// feet and the centre are in one line.
    #[must_use]
    pub fn side_normal(&self) -> Option<Vec3> {
        let (x, y) = (self.feet[0] - self.centre, self.feet[1] - self.centre);
        Some(x.cross(y).normalized()?.as_vec())
    }
}

/// One of a [`ValleyLune`]'s three sides, each a great arc of its sphere: the near piece's
/// section from the apex `other` to `feet[0]`, the far piece's from `other` to `feet[1]`,
/// and the base from `feet[0]` to `feet[1]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LuneSide {
    /// The near piece's section, `other` to `feet[0]`.
    Near,
    /// The far piece's section, `other` to `feet[1]`.
    Far,
    /// The arc between the feet, `feet[0]` to `feet[1]`.
    Base,
}

impl LuneSide {
    /// The three sides in the order [`LuneClip::sides`] holds them.
    pub const ALL: [Self; 3] = [Self::Near, Self::Far, Self::Base];
}

/// A great arc of the ball's sphere: the point at angle `u` in `[0, span]` is
/// `centre + radius (x cos u + y sin u)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GreatArc {
    /// The direction from the centre to the arc's start.
    pub x: Vec3,
    /// The unit direction square to `x` in the arc's plane, toward its end.
    pub y: Vec3,
    /// The angle the arc subtends.
    pub span: f64,
}

/// The circle a cap's plane cuts from the ball's sphere: the point at angle `v` is
/// `centre + radius (x cos v + y sin v)`, `x` and `y` square to the plane's normal, `y` =
/// normal x `x`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CapCircle {
    /// The circle's centre, the ball's centre dropped onto the plane.
    pub centre: Point3,
    /// Its radius.
    pub radius: f64,
    /// Its first axis.
    pub x: Vec3,
    /// Its second axis.
    pub y: Vec3,
}

impl CapCircle {
    /// The circle's point at angle `v`.
    #[must_use]
    pub fn at(&self, v: f64) -> Point3 {
        let (s, c) = scx_num::fmath::sin_cos(v);
        self.centre + (self.x * c + self.y * s) * self.radius
    }
}

/// The part of a [`ValleyLune`] a cap's plane keeps ([`ValleyLune::clip`], row PF5338 s4e):
/// the kept pieces of its three sides and the cap's arcs across it, which together bound the
/// kept sector (or sectors). Empty where the cap keeps nothing of positive width.
#[derive(Debug, Clone, PartialEq)]
pub struct LuneClip {
    /// The three sides' arcs, in [`LuneSide::ALL`]'s order.
    pub arcs: [GreatArc; 3],
    /// Each side's kept angle intervals along its arc, ordered and disjoint, in
    /// [`LuneSide::ALL`]'s order.
    pub sides: [Vec<[f64; 2]>; 3],
    /// The circle the plane cuts from the sphere, where it cuts it in more than a point.
    pub circle: Option<CapCircle>,
    /// The circle's angle intervals inside the lune: the cap's boundary across it, each
    /// from one side's cut to the next (the whole turn, `[0, 2 pi]`, for a circle wholly
    /// inside the lune).
    pub cap: Vec<[f64; 2]>,
}

impl LuneClip {
    /// Whether the cap keeps nothing of the lune.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.sides.iter().all(Vec::is_empty) && self.cap.is_empty()
    }

    /// Whether the cap keeps the whole lune.
    #[must_use]
    pub fn is_whole(&self) -> bool {
        self.cap.is_empty()
            && self
                .sides
                .iter()
                .zip(&self.arcs)
                .all(|(s, a)| matches!(s[..], [[lo, hi]] if lo == 0.0 && hi == a.span))
    }

    /// The point of side `side`'s arc at angle `u`, on the sphere about `lune`.
    #[must_use]
    pub fn side_point(&self, lune: &ValleyLune, side: LuneSide, u: f64) -> Point3 {
        let [near, far, base] = &self.arcs;
        let a = match side {
            LuneSide::Near => near,
            LuneSide::Far => far,
            LuneSide::Base => base,
        };
        let (s, c) = scx_num::fmath::sin_cos(u);
        lune.centre + (a.x * c + a.y * s) * lune.radius
    }
}

/// Why [`ValleyLune::clip`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LuneClipError {
    /// The lune has no width: two of its corners and the centre are in one line.
    Flat,
    /// The cap's normal has no direction, or a value is not finite.
    Plane,
}

impl ValleyLune {
    /// The three corners, each side's start then end, in [`LuneSide::ALL`]'s order.
    const fn ends(&self) -> [[Point3; 2]; 3] {
        [
            [self.other, self.feet[0]],
            [self.other, self.feet[1]],
            [self.feet[0], self.feet[1]],
        ]
    }

    /// Side `[a, b]`'s great arc about the centre.
    fn arc(&self, [a, b]: [Point3; 2]) -> Option<GreatArc> {
        let (da, db) = (a - self.centre, b - self.centre);
        let [x, y] = scx_num::math::orthonormal_frame(da, db).ok()?;
        let span = scx_num::fmath::atan2(db.dot(y), db.dot(x));
        (span > 0.0 && da.cross(db).normalized().is_some()).then_some(GreatArc { x, y, span })
    }

    /// The part of the lune the plane through `origin` keeps, the side its unit `normal`
    /// points away from: the points `X` with `normal . (X - origin) <= 0` (row PF5338 s4e,
    /// ruling 12-18 (a): a cap clips the whole envelope, the lune with the round's pieces).
    ///
    /// Each side is a great arc, `centre + r (x cos u + y sin u)`, so the plane's signed
    /// distance along it is `h(C) + r rho cos(u - phi)`: its roots are found in closed form,
    /// every one, and each interval between them is kept or not by its middle. The plane
    /// cuts the sphere in the small circle about `C - h(C) n` of radius
    /// `sqrt((r - |h|) (r + |h|))`; its arcs inside the lune (between the sides' cuts, each read at its middle
    /// against the three sides' planes) are the cap's boundary across it. A circle with no
    /// cut on the sides is inside the lune whole or not at all (its point at angle 0 says
    /// which): a plane can take a disc from the lune's inside with no corner changing side.
    ///
    /// Points within `on` of the plane are on it: a side's root within `on` of a corner is
    /// that corner's, met once; a side lying in the plane bounds what is kept and the cap
    /// adds no arc along it (one whose ends and middle are all within `on` of that side's
    /// plane); a circle no wider than `on` is a point and adds none. Where no
    /// part of a side stands off the plane by more than `on` on the kept side and no circle
    /// is inside, the cap keeps nothing (a remnant thinner than `on`).
    ///
    /// # Errors
    /// [`LuneClipError::Flat`] for a lune with a side of no width, [`LuneClipError::Plane`]
    /// for a normal of no direction or values that are not finite.
    pub fn clip(&self, origin: Point3, normal: Vec3, on: f64) -> Result<LuneClip, LuneClipError> {
        use std::f64::consts::TAU;
        let n = normal.normalized().ok_or(LuneClipError::Plane)?.as_vec();
        let (c, r) = (self.centre, self.radius);
        let h = |p: Point3| n.dot(p - origin);
        let hc = h(c);
        if !(hc.is_finite() && r > 0.0 && on >= 0.0) {
            return Err(LuneClipError::Plane);
        }
        let [Some(near), Some(far), Some(base)] = self.ends().map(|e| self.arc(e)) else {
            return Err(LuneClipError::Flat);
        };
        let arcs = [near, far, base];
        let point = |a: &GreatArc, u: f64| {
            let (s, co) = scx_num::fmath::sin_cos(u);
            c + (a.x * co + a.y * s) * r
        };
        // each side's kept intervals, and whether any part of them stands off the plane
        let mut sides: [Vec<[f64; 2]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut strict = false;
        // every point where a side meets the plane, kept or not: each root (a tangent double
        // root once) and each corner on the plane, so the cap circle's events do not hang on
        // which intervals are kept (an isolated touch at a corner keeps none)
        let mut events: Vec<Point3> = Vec::new();
        for (kept, a) in sides.iter_mut().zip(&arcs) {
            let (p, q) = (n.dot(a.x), n.dot(a.y));
            let rho = scx_num::fmath::hypot(p, q);
            let mut cuts = vec![0.0, a.span];
            if r * rho > 0.0 {
                let cos = -hc / (r * rho);
                if cos.abs() <= 1.0 {
                    let (phi, d) = (scx_num::fmath::atan2(q, p), scx_num::fmath::acos(cos));
                    for u in [phi - d, phi + d] {
                        let u = u.rem_euclid(TAU);
                        // a root within `on` of a corner is the corner's
                        if r * u > on && r * (a.span - u) > on {
                            cuts.push(u);
                        }
                    }
                }
            }
            cuts.sort_by(f64::total_cmp);
            cuts.dedup_by(|x, y| r * (*x - *y).abs() <= on);
            events.extend(
                cuts.iter()
                    .map(|&u| point(a, u))
                    .filter(|&p| h(p).abs() <= on),
            );
            for w in cuts.windows(2) {
                let &[lo, hi] = w else { continue };
                let mid = h(point(a, 0.5 * (lo + hi)));
                if mid <= on {
                    strict |= mid < -on;
                    match kept.last_mut() {
                        Some(last) if last[1] == lo => last[1] = hi,
                        _ => kept.push([lo, hi]),
                    }
                }
            }
        }
        // the circle the plane cuts from the sphere, where wider than `on`
        let rc2 = (r - hc.abs()) * (r + hc.abs());
        let circle = (rc2 > on * on)
            .then(|| -> Option<CapCircle> {
                let [_, x] = scx_num::math::orthonormal_frame(n, near.x).ok()?;
                Some(CapCircle {
                    centre: c - n * hc,
                    radius: rc2.sqrt(),
                    x,
                    y: n.cross(x),
                })
            })
            .flatten();
        // the sides' planes through the centre, each oriented toward the opposite corner
        let opposite = [self.feet[1], self.feet[0], self.other];
        let walls: Vec<Vec3> = arcs
            .iter()
            .zip(opposite)
            .map(|(a, o)| {
                let m = a.x.cross(a.y);
                if m.dot(o - c) < 0.0 { -m } else { m }
            })
            .collect();
        let inside = |p: Point3| walls.iter().all(|m| m.dot(p - c) >= -on);
        // a cap arc lying along a side (the plane is that side's): the side bounds it alone
        let along = |ps: [Point3; 3]| {
            walls
                .iter()
                .any(|m| ps.iter().all(|&p| m.dot(p - c).abs() <= on))
        };
        let mut cap = Vec::new();
        if let Some(k) = circle {
            // the circle's angles at the sides' cuts and the corners on the plane
            let angle = |p: Point3| {
                let d = p - k.centre;
                scx_num::fmath::atan2(d.dot(k.y), d.dot(k.x)).rem_euclid(TAU)
            };
            let mut vs: Vec<f64> = events.iter().map(|&p| angle(p)).collect();
            vs.sort_by(f64::total_cmp);
            vs.dedup_by(|x, y| k.radius * (*x - *y).abs() <= on);
            if let (Some(&first), Some(&last)) = (vs.first(), vs.last())
                && vs.len() > 1
                && k.radius * (first + TAU - last) <= on
            {
                vs.pop();
            }
            if vs.is_empty() {
                // no side meets the plane, so the circle is wholly inside the lune or wholly
                // outside it: inside where its least signed distance from each side's plane,
                // `m.(K - C) - rho hypot(m.x, m.y)`, is within `on` of it (one point's side
                // decides nothing where it may be a corner, t2's 1218c apex touch)
                let least = |m: &Vec3| {
                    m.dot(k.centre - c) - k.radius * scx_num::fmath::hypot(m.dot(k.x), m.dot(k.y))
                };
                if walls.iter().all(|m| least(m) >= -on) {
                    cap.push([0.0, TAU]);
                }
            } else {
                let wrap = vs.first().map(|v| v + TAU);
                for (&lo, hi) in vs.iter().zip(vs.iter().skip(1).copied().chain(wrap)) {
                    let mid = k.at(0.5 * (lo + hi));
                    if inside(mid) && !along([k.at(lo), mid, k.at(hi)]) {
                        cap.push([lo, hi]);
                    }
                }
            }
        }
        if !strict && cap.is_empty() {
            sides = [Vec::new(), Vec::new(), Vec::new()];
        }
        Ok(LuneClip {
            arcs,
            sides,
            circle,
            cap,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    //! Row PF5338 s4e: [`ValleyLune::clip`] against closed forms. The block is
    //! `scx-blend`'s `valley_lune.rs` folded block (top folded down by 0.36 degrees at `x =
    //! 20`, radius 6.1): the ball touching the front wall and both pieces is centred at
    //! `(20 - a, r, 20 - r)`, `a = r tan(theta / 2)`. Its caps are review 12-18's E10 (the plane
    //! `x = 20`, keeping `x <= 20`) and E7 (through `(20, 0, 20)` square to the fallen
    //! piece's direction `(cos theta, 0, -sin theta)`, keeping that side), whose numbers
    //! (cut points, the partial section 3.19398729 long, the cap arc 6.38789092) the review
    //! found independently.

    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

    use scx_num::fmath;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs_surface::ParamAxis;

    use super::{KnotLine, LuneClip, LuneSide, ValleyLune};

    const R: f64 = 6.1;
    const ON: f64 = 5e-6;

    fn line() -> KnotLine {
        KnotLine {
            support: 1,
            axis: ParamAxis::U,
            knot: 20.0,
        }
    }

    fn theta() -> f64 {
        0.36_f64.to_radians()
    }

    /// The folded block's lune: apex `w` on the wall, the left piece's foot, the fallen one's.
    fn block() -> ValleyLune {
        let (s, c) = fmath::sin_cos(theta());
        let a = R * fmath::tan(0.5 * theta());
        let centre = Point3::new(20.0 - a, R, 20.0 - R);
        let pa = Point3::new(20.0 - a, R, 20.0);
        ValleyLune {
            centre,
            radius: R,
            other: Point3::new(20.0 - a, 0.0, 20.0 - R),
            feet: [pa, pa + Vec3::new(s, 0.0, c - 1.0) * R],
            line: line(),
        }
    }

    /// The unit sphere's octant `x, y, z >= 0`: apex `x`, feet `y` and `z`.
    fn octant() -> ValleyLune {
        ValleyLune {
            centre: Point3::ORIGIN,
            radius: 1.0,
            other: Point3::new(1.0, 0.0, 0.0),
            feet: [Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 0.0, 1.0)],
            line: line(),
        }
    }

    fn whole(k: &LuneClip, side: LuneSide) -> bool {
        let span = k.arcs[side as usize].span;
        k.sides[side as usize] == [[0.0, span]]
    }

    fn near(p: Point3, q: [f64; 3], by: f64) {
        let q = Point3::new(q[0], q[1], q[2]);
        assert!(p.distance(q) <= by, "{p:?} {q:?}");
    }

    /// E10's cap keeps `w` and the left foot: the near section whole, the far one from `w`
    /// to its cut (3.19398729 along it), the base from the left foot to its cut just under
    /// the top, and the cap's one arc between the two cuts (6.38789092): a four-sided patch.
    #[test]
    fn e10_s_cap_keeps_a_four_sided_patch() {
        let l = block();
        let k = l
            .clip(Point3::new(20.0, 0.0, 20.0), Vec3::new(1.0, 0.0, 0.0), ON)
            .unwrap();
        assert!(whole(&k, LuneSide::Near), "{k:?}");
        let [[lo, uf]] = k.sides[LuneSide::Far as usize][..] else {
            panic!("{k:?}")
        };
        assert_eq!(lo, 0.0);
        assert!((R * uf - 3.193_987_29).abs() <= 1e-7, "{}", R * uf);
        let [[0.0, ub]] = k.sides[LuneSide::Base as usize][..] else {
            panic!("{k:?}")
        };
        let (pf, pb) = (
            k.side_point(&l, LuneSide::Far, uf),
            k.side_point(&l, LuneSide::Base, ub),
        );
        near(pf, [20.0, 0.817_262_42, 16.949_969_90], 1e-7);
        near(pb, [20.0, 6.1, 19.999_969_90], 1e-7);
        // the cuts on the plane and the sphere, to rounding
        for p in [pf, pb] {
            assert!((p.x - 20.0).abs() <= 1e-12 && (p.distance(l.centre) - R).abs() <= 1e-12);
        }
        let c = k.circle.unwrap();
        let [[a, b]] = k.cap[..] else { panic!("{k:?}") };
        assert!((c.radius * (b - a) - 6.387_890_92).abs() <= 1e-7);
        // the arc runs between the two cuts
        let ends = [c.at(a), c.at(b)];
        assert!(ends.iter().any(|e| e.distance(pf) <= 1e-12));
        assert!(ends.iter().any(|e| e.distance(pb) <= 1e-12));
    }

    /// E7, the mirror control: its cap keeps `w` and the fallen foot, the near section from
    /// `w` to its cut, the far one whole, the base from its cut to the fallen foot.
    #[test]
    fn e7_s_cap_keeps_the_mirror_patch() {
        let l = block();
        let (s, c) = fmath::sin_cos(theta());
        let k = l
            .clip(Point3::new(20.0, 0.0, 20.0), Vec3::new(-c, 0.0, s), ON)
            .unwrap();
        assert!(whole(&k, LuneSide::Far), "{k:?}");
        let [[0.0, un]] = k.sides[LuneSide::Near as usize][..] else {
            panic!("{k:?}")
        };
        assert!((R * un - 3.193_987_29).abs() <= 1e-7, "{}", R * un);
        let span = k.arcs[LuneSide::Base as usize].span;
        let [[ub, hi]] = k.sides[LuneSide::Base as usize][..] else {
            panic!("{k:?}")
        };
        assert!(ub > 0.0 && hi == span, "{k:?}");
        let [[a, b]] = k.cap[..] else { panic!("{k:?}") };
        assert!((k.circle.unwrap().radius * (b - a) - 6.387_890_92).abs() <= 1e-7);
    }

    /// A plane that crosses the sphere but keeps none of the lune, one that keeps all of
    /// it, and a remnant thinner than `on` (kept as nothing).
    #[test]
    fn a_cap_keeps_none_all_or_a_sub_resolution_remnant_as_none() {
        let l = block();
        let a = R * fmath::tan(0.5 * theta());
        let gone = l
            .clip(Point3::new(20.03, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0), ON)
            .unwrap();
        assert!(gone.circle.is_some() && gone.is_empty(), "{gone:?}");
        let all = l
            .clip(Point3::new(25.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), ON)
            .unwrap();
        assert!(all.circle.is_some() && all.is_whole(), "{all:?}");
        let thin = l
            .clip(
                Point3::new(20.0 - a + 0.5 * ON, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                ON,
            )
            .unwrap();
        assert!(thin.is_empty(), "{thin:?}");
    }

    /// t2's 1218c case: a plane through the apex `w` whose kept side holds no other point of
    /// the lune (on the block `y + z <= 13.9`, the sector having `y >= 0` and `z >= 13.9`, both
    /// equal only at `w`; on the octant `x >= 1 + y + z`) keeps nothing, not a whole cap
    /// circle (radius 4.3134 on the block) whose angle zero sat on the corner.
    #[test]
    fn an_outside_cap_touching_only_the_apex_is_empty() {
        let l = block();
        assert!(
            l.clip(l.other, Vec3::new(0., 1., 1.), ON)
                .unwrap()
                .is_empty()
        );
        let l = octant();
        assert!(
            l.clip(l.other, Vec3::new(-1., 1., 1.), ON)
                .unwrap()
                .is_empty()
        );
    }

    /// The same planes keeping the other side keep the whole lune; moved off the apex by
    /// `1e-3` they keep nothing (past it) or a small corner at the apex, cut by one cap arc
    /// between its two sides (short of it).
    #[test]
    fn an_apex_cap_kept_the_other_way_or_moved_either_side() {
        for (l, n) in [
            (block(), Vec3::new(0., 1., 1.)),
            (octant(), Vec3::new(-1., 1., 1.)),
        ] {
            assert!(l.clip(l.other, -n, ON).unwrap().is_whole());
            let u = n.normalized().unwrap().as_vec() * 1e-3;
            assert!(l.clip(l.other - u, n, ON).unwrap().is_empty());
            let k = l.clip(l.other + u, n, ON).unwrap();
            assert!(!k.is_empty() && !k.is_whole());
            assert_eq!(k.cap.len(), 1, "{k:?}");
            assert!(k.sides[LuneSide::Base as usize].is_empty(), "{k:?}");
            for s in [LuneSide::Near, LuneSide::Far] {
                assert!(matches!(k.sides[s as usize][..], [[0.0, _]]), "{s:?} {k:?}");
            }
        }
    }

    /// A plane can take a disc from the lune's inside with no corner changing side: the
    /// octant less the cap about its middle direction keeps every side and the whole circle
    /// as a hole; the other side keeps the disc alone.
    #[test]
    fn a_cap_inside_the_lune_cuts_a_disc_with_no_side_cut() {
        let l = octant();
        let n = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let o = Point3::ORIGIN + n * 0.95;
        let hole = l.clip(o, n, ON).unwrap();
        assert!(LuneSide::ALL.iter().all(|&s| whole(&hole, s)), "{hole:?}");
        assert_eq!(hole.cap, [[0.0, TAU]]);
        let r = hole.circle.unwrap().radius;
        assert!((r - (1.0 - 0.95 * 0.95_f64).sqrt()).abs() <= 1e-15);
        let disc = l.clip(o, -n, ON).unwrap();
        assert!(disc.sides.iter().all(Vec::is_empty), "{disc:?}");
        assert_eq!(disc.cap, [[0.0, TAU]]);
        assert!(!disc.is_empty());
    }

    /// A plane tangent to the sphere on a side keeps it all, the side not split at the
    /// touch and no circle; a plane through a side keeps the lune whole with no cap arc
    /// along that side, or nothing; a plane through a corner meets it once.
    #[test]
    fn a_grazing_a_coincident_and_a_corner_cut() {
        let l = octant();
        let n = Vec3::new(1.0, 1.0, 0.0) * (1.0 / 2.0_f64.sqrt());
        let graze = l.clip(Point3::ORIGIN + n, n, ON).unwrap();
        assert!(graze.circle.is_none() && graze.is_whole(), "{graze:?}");
        let x = Vec3::new(1.0, 0.0, 0.0);
        let along = l.clip(Point3::ORIGIN, -x, ON).unwrap();
        assert!(along.is_whole(), "{along:?}");
        let off = l.clip(Point3::ORIGIN, x, ON).unwrap();
        assert!(off.is_empty(), "{off:?}");
        // through the apex: keeps the triangle apex, `z`, and the base's middle
        let m = Vec3::new(0.0, 1.0, -1.0) * (1.0 / 2.0_f64.sqrt());
        let k = l.clip(Point3::new(1.0, 0.0, 0.0), m, ON).unwrap();
        assert!(k.sides[LuneSide::Near as usize].is_empty(), "{k:?}");
        assert!(whole(&k, LuneSide::Far), "{k:?}");
        let [[ub, hi]] = k.sides[LuneSide::Base as usize][..] else {
            panic!("{k:?}")
        };
        assert!((ub - FRAC_PI_4).abs() <= 1e-15 && (hi - FRAC_PI_2).abs() <= 1e-15);
        let [[a, b]] = k.cap[..] else { panic!("{k:?}") };
        assert!((b - a - FRAC_PI_2).abs() <= 1e-12, "{k:?}");
    }
}
