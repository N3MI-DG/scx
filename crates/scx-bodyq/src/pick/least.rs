// Written for solidcorex. Apache-2.0.
//! The least distance from a ray to a stretch of a curve, enclosed, and the place that has it.
//!
//! Branch and bound over the curve's parameter. The least distance met at a point is the
//! attained upper bound; a piece of the stretch is ruled out only where a proved lower bound of
//! its distances lies above that. Half the squared distance to the ray, `f`, has the slope
//! `r . c'` (`r` from the ray's nearest point to the curve's), and `f''` is at least
//! `|c' x d|^2 + r . c''`, where the ray's nearest point is one of its ends too. Over a piece with
//! no knot inside, the lower bound is the best of:
//!
//! - the distance of the piece's box;
//! - where `r . c'` keeps one sign, the distance at the end the distance falls to;
//! - the distance at a place `s` less the most `f` can fall from there by its slope at `s` and
//!   the least `f''` over the piece. Where `f` is convex, `s` is its own least, found by
//!   Newton's method; what that leaves is in the slope, so no comparison of rounded distances
//!   enters the bound.
//!
//! The piece of the least bound is halved next, until that bound is within the rounding of the
//! least distance met.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs::span_tree::span_box;

use super::{Place, Ray};
use crate::error::BodyqError;
use crate::geom::offset_distance;

/// The nearest place of a stretch of a curve to a ray.
pub(super) struct Least {
    /// Its parameter.
    pub(super) s: f64,
    pub(super) place: Place,
    /// Where the least distance of the whole stretch lies.
    pub(super) within: Ivl,
}

/// The pieces looked into before a bound within the zone of the least distance met will do: as
/// many as a golden-section search takes distances. Only a stretch whose distance is all but
/// constant, or flatter than a parabola at its least, comes to it.
const REFINE: u64 = 64;

/// The pieces looked into before a stretch whose bound is not within the zone is given up.
const MOST: u64 = 4096;

/// The steps of [`Search::foot`] at the most: enough to halve a piece to neighbouring floats
/// where Newton's steps do not serve.
const STEPS: usize = 60;

/// Roundings of a distance between a bound and a place met that no halving will part: one each
/// for the two enclosures, doubled for the ones the bound adds.
const ROUNDINGS: f64 = 4.0;

/// Spans boxed for one unit of work, as [`crate::geom::may_reach`]'s.
const SPANS_PER_UNIT: u64 = 32;

/// A place met: its distance, enclosed.
#[derive(Clone, Copy)]
struct Met {
    s: f64,
    gap: Ivl,
}

/// A piece of the stretch and a lower bound of its distances.
struct Piece {
    low: f64,
    p: f64,
    q: f64,
    /// Whether `low` is the piece's own bound, not only its box's or its parent's.
    bounded: bool,
    /// The rounding of a distance in the piece.
    rounding: f64,
}

/// The least bound is the greatest in the heap, then the first along the curve.
impl Ord for Piece {
    fn cmp(&self, o: &Self) -> Ordering {
        o.low.total_cmp(&self.low).then(o.p.total_cmp(&self.p))
    }
}
impl PartialOrd for Piece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl PartialEq for Piece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}
impl Eq for Piece {}

/// The nearest place of `curve` over `[a, b]` to `ray`: of those not known apart, the first along
/// the ray. `None` where the bound could not be brought within `zone` of a place met.
///
/// One unit of work is charged for each piece bounded, and `stop` checked before it.
pub(super) fn least(
    ray: &Ray,
    curve: &Curve,
    [a, b]: [f64; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Least>, BodyqError> {
    let mut search = Search::new(ray, curve);
    search.meet(a);
    search.meet(b);
    let mut pieces = search.spans(a, b, budget)?;
    let mut bounded = 0_u64;
    let mut low = f64::INFINITY;
    while let Some(piece) = pieces.pop() {
        let short = search.top.gap.hi - piece.low;
        let mid = 0.5 * piece.p + 0.5 * piece.q;
        let whole = !(piece.p < mid && mid < piece.q);
        if short <= ROUNDINGS * width(search.top.gap).max(piece.rounding)
            || (bounded >= REFINE && short <= zone)
            || (piece.bounded && whole)
        {
            // Every piece left has a bound no lower.
            low = piece.low;
            break;
        }
        if bounded >= MOST {
            return Ok(None);
        }
        if piece.bounded {
            for (p, q) in [(piece.p, mid), (mid, piece.q)] {
                pieces.push(Piece {
                    p,
                    q,
                    bounded: false,
                    ..piece
                });
            }
            continue;
        }
        stop.check()?;
        budget.charge(1)?;
        bounded += 1;
        let (own, rounding) = search.bound(piece.p, piece.q);
        pieces.push(Piece {
            low: piece.low.max(own),
            bounded: true,
            rounding,
            ..piece
        });
    }
    Ok(Some(search.first(low)))
}

fn width(x: Ivl) -> f64 {
    x.hi - x.lo
}

struct Search<'a> {
    ray: &'a Ray,
    curve: &'a Curve,
    ellipse: Option<Ellipse>,
    met: Vec<Met>,
    /// The place met whose distance has the least upper end.
    top: Met,
}

impl<'a> Search<'a> {
    fn new(ray: &'a Ray, curve: &'a Curve) -> Self {
        Self {
            ray,
            curve,
            ellipse: Ellipse::of(ray, curve),
            met: Vec::new(),
            top: Met {
                s: f64::NAN,
                gap: Ivl::from(f64::INFINITY),
            },
        }
    }

    /// The distance at `s`, enclosed and kept.
    fn meet(&mut self, s: f64) -> Ivl {
        let gap = self
            .ray
            .gap(self.curve.point_about(Ivl::from(s), self.ray.p));
        let met = Met { s, gap };
        if gap.hi < self.top.gap.hi || self.met.is_empty() {
            self.top = met;
        }
        self.met.push(met);
        gap
    }

    /// The pieces of `[a, b]` between the curve's breaks, a NURBS curve's each with the distance
    /// of its span's control points' box.
    fn spans(&self, a: f64, b: f64, budget: &mut Budget) -> Result<BinaryHeap<Piece>, BodyqError> {
        let cuts = self
            .curve
            .hull_breaks(a, b)
            .unwrap_or_else(|| Vec::from([a, b]));
        budget.charge(cuts.len() as u64 / SPANS_PER_UNIT)?;
        let low = |p: f64| {
            let Curve::Nurbs(n) = self.curve else {
                return 0.0;
            };
            let Ok(span) = n.knot_vector().span(p, Approach::Above) else {
                return 0.0;
            };
            let at = span_box(n, span);
            let [x, y, z] = [0, 1, 2].map(|i| match (at.lo.get(i), at.hi.get(i)) {
                (Some(&lo), Some(&hi)) => Ivl::new(lo, hi),
                _ => Ivl::whole(),
            });
            let w = Vec3::new(x, y, z) - self.ray.p.to_vec().map(Ivl::from);
            self.ray.gap(w).lo.max(0.0)
        };
        Ok(cuts
            .windows(2)
            .filter_map(|w| match *w {
                [p, q] if p < q => Some(Piece {
                    low: low(p),
                    p,
                    q,
                    bounded: false,
                    rounding: 0.0,
                }),
                _ => None,
            })
            .collect())
    }

    /// A lower bound of the distances over `[p, q]`, no knot inside, and the rounding of one.
    fn bound(&mut self, p: f64, q: f64) -> (f64, f64) {
        let over = Ivl::new(p, q);
        let j = self.curve.enclose_jet2_hull_centred(over);
        let [d1, d2] = j.d;
        let w = match self.curve {
            Curve::Nurbs(_) => j.point.to_vec() - self.ray.p.to_vec().map(Ivl::from),
            _ => self.curve.point_about(over, self.ray.p),
        };
        let r = self.ray.off(w);
        let boxed = r.norm().lo.max(0.0);
        let slope = r.dot(d1);
        for (falls_to, one_way) in [(p, slope.lo >= 0.0), (q, slope.hi <= 0.0)] {
            if one_way {
                let gap = self.meet(falls_to);
                return (boxed.max(gap.lo), width(gap));
            }
        }
        let across = Ivl::from(d1.cross(self.ray.enclosed_direction()).norm().lo);
        let mut bend = (across * across + r.dot(d2)).lo;
        if let Some(e) = &self.ellipse {
            bend = bend.max(e.bend(self.ray, over, w));
        }
        let s = if bend >= 0.0 {
            self.foot(p, q)
        } else {
            0.5 * p + 0.5 * q
        };
        let gap = self.meet(s);
        // The piece's own side of a knot at its end.
        let side = if s < q {
            Approach::Above
        } else {
            Approach::Below
        };
        let [at] = self.curve.jet_over::<Ivl, 1>(Ivl::from(s), side).d;
        let off = self
            .ray
            .off(self.curve.point_about(Ivl::from(s), self.ray.p));
        let slope = Ivl::from(off.dot(at).mag());
        let far = Ivl::from(s);
        let far = (far - Ivl::from(p)).hull(Ivl::from(q) - far);
        let far = Ivl::from(far.mag());
        // Twice the most `f` falls from `s`: `2 g x - m x^2` at its greatest.
        let two = Ivl::from(2.0);
        let sag = Ivl::from((-bend).max(0.0));
        let mut fall = (two * slope * far + sag * far * far).hi;
        if bend > 0.0 {
            fall = fall.min((slope * slope / Ivl::from(bend)).hi);
        }
        let least = (Ivl::from(gap.lo) * Ivl::from(gap.lo) - Ivl::from(fall)).sqrt();
        (boxed.max(least.lo), width(gap))
    }

    /// The slope of `f` at `s`, its bend and the squared distance, from `side` at a knot.
    fn rates(&self, s: f64, side: Approach) -> [f64; 3] {
        let (d, len) = (self.ray.d, self.ray.len);
        let w = self.ray.displacement(self.curve, s);
        let t = w.dot(d);
        let r = w - d * t.clamp(0.0, len);
        let [d1, d2] = self.curve.jet::<2>(s, side).d;
        let along = if 0.0 < t && t < len { d1.dot(d) } else { 0.0 };
        [r.dot(d1), d1.dot(d1) - along * along + r.dot(d2), r.dot(r)]
    }

    /// The place in `[p, q]` where the distance is least, taking it as convex there: an end the
    /// distance falls to, else Newton's method on the slope, halving where a step leaves the
    /// bracket. A place to bound from; the bound does not rest on it.
    fn foot(&self, p: f64, q: f64) -> f64 {
        let [at_p, ..] = self.rates(p, Approach::Above);
        if at_p >= 0.0 {
            return p;
        }
        let [at_q, ..] = self.rates(q, Approach::Below);
        if at_q <= 0.0 {
            return q;
        }
        let (mut lo, mut hi) = (p, q);
        let mut s = 0.5 * p + 0.5 * q;
        for _ in 0..STEPS {
            let [slope, bend, square] = self.rates(s, Approach::Above);
            if slope > 0.0 {
                hi = s;
            } else if slope < 0.0 {
                lo = s;
            } else {
                break;
            }
            let step = s - slope / bend;
            if lo < step && step < hi {
                // What the step gains is less than the square's rounding.
                let done = (slope * (step - s)).abs() <= f64::EPSILON * square;
                s = step;
                if done {
                    break;
                }
            } else {
                s = 0.5 * lo + 0.5 * hi;
            }
        }
        s
    }

    /// The answer, `low` a lower bound of the distances not met.
    fn first(&self, low: f64) -> Least {
        let top = self.top.gap;
        let within = Ivl::new(low.min(top.lo), top.hi);
        let place = |m: &Met| {
            let (distance, depth) = offset_distance(
                self.ray.displacement(self.curve, m.s),
                self.ray.d,
                self.ray.len,
            );
            Least {
                s: m.s,
                place: Place {
                    depth,
                    distance,
                    at: self.curve.point(m.s),
                },
                within,
            }
        };
        self.met
            .iter()
            .filter(|m| m.gap.lo <= top.hi)
            .map(place)
            .min_by(|a, b| a.place.along(&b.place))
            .unwrap_or_else(|| place(&self.top))
    }
}

/// A circle or ellipse `c + x cos t + y sin t`, from the ray's start. Its `f''` in these terms
/// has no term that grows with the piece where the ray runs down its axis, or near it: the
/// distance is then all but constant, which boxes of `c'` and `c''` do not show.
struct Ellipse {
    centre: Vec3<Ivl>,
    x: Vec3<Ivl>,
    y: Vec3<Ivl>,
}

impl Ellipse {
    fn of(ray: &Ray, curve: &Curve) -> Option<Self> {
        if !matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        let start = Ivl::from(0.0);
        let [y, inward] = curve.jet_over::<Ivl, 2>(start, Approach::Above).d;
        Some(Self {
            centre: curve.point_about(start, ray.p) + inward,
            x: inward.map(|v| -v),
            y,
        })
    }

    /// The least `f''` over `t`, where the curve's points lie `w` from the ray's start.
    fn bend(&self, ray: &Ray, t: Ivl, w: Vec3<Ivl>) -> f64 {
        let d = ray.enclosed_direction();
        let depth = w.dot(d);
        let (sin, cos) = t.sin_cos();
        let two = Ivl::from(2.0);
        let (sin2, cos2) = (two * t).sin_cos();
        // `|u'|^2 - |u|^2 - centre . u` with `u = x cos t + y sin t`.
        let bend = |centre: Vec3<Ivl>, x: Vec3<Ivl>, y: Vec3<Ivl>| {
            let u = x * cos + y * sin;
            ((y.dot(y) - x.dot(x)) * cos2 - two * x.dot(y) * sin2 - centre.dot(u)).lo
        };
        let square = |v: Vec3<Ivl>| v - d * v.dot(d);
        let mut least = f64::INFINITY;
        if depth.hi >= 0.0 && depth.lo <= ray.len {
            least = least.min(bend(square(self.centre), square(self.x), square(self.y)));
        }
        for (end, past) in [(0.0, depth.lo <= 0.0), (ray.len, depth.hi >= ray.len)] {
            if past {
                least = least.min(bend(self.centre - d * Ivl::from(end), self.x, self.y));
            }
        }
        least
    }
}
