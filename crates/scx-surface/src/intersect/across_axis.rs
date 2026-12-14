// Written for solidcorex. Apache-2.0.
//! A NURBS curve in a plane through a revolution's axis that runs across the axis, against
//! the revolution of a generator lying in one half-plane of the axis and reaching it at a
//! pole (row PF2641: a bent sweep's next stretch, whose section edge runs across the bend's
//! axis through the pole of both sides' walls).
//!
//! **The reduction.** Let `P` be the plane through the axis that holds the curve, `e` a unit
//! in it square to the axis. The generator lies in the half-plane of the axis along a unit
//! `g` square to it (every control point within the rounding of that half-plane, the weights
//! positive: the curve lies in its points' hull), so its point `G(v)` turned by `u` stands at
//! the azimuth of `g` turned by `u`. A point of the surface lies in `P` exactly where that
//! azimuth is `e`'s or `-e`'s, or where it is on the axis (on every turn). So the surface
//! meets `P` in the generator turned to `e` (at `u_0`) and to `-e` (at `u_1`), the two
//! *turned generators*, and nowhere else; on the face, in those of them whose `u` lies in the
//! face's `u`, and in the generator's axis points (its poles) whatever the turn.
//!
//! Within the tolerance: a curve point `Q` within `d` of a face point `X` has `X` turned into
//! `Q`'s half of `P` no farther from it (turning `X` toward `Q`'s azimuth only shortens
//! `|Q - X|`), and that turned point is on the turned generator. Where `Q`'s half lies in the
//! face's turn, the turned point is on the face; so the curve's answer there is its
//! [`Curve::meetings`] with that turned generator, at the tolerance. A half outside the
//! face's turn is answered by its meetings at the generator's axis points only, the face's
//! `u` clipped there as every closed form clips a hit to `se`.
//!
//! **The answer.** Each turned generator is the generator's NURBS with its control points
//! turned (a rigid map commutes with the rational basis), over the face's `v`. Each meeting
//! in a half the face turns through is the curve's: an overlap over its stretch, a point at
//! `(u_k, v)`; a point on the axis (the generator's point within the tolerance of it) where
//! the curve does not end is a touch ([`Contact::Tangent`]: the curve passes the pole from
//! the turned generator to its mirror, which see the surface on one side, as `meridian`
//! reads a ball's seam), any other point a [`Contact::Crossing`] where the two curves' unit
//! tangents part by more than the rounding, else a touch. Every overlap must be proved
//! ([`Curve::proved_along`], no owed proof), else [`SurfaceError::Undecided`], never a
//! partial answer; the meetings outside the overlaps are those [`Curve::meetings`] finds
//! (searched where the curves run together, as its other readers take them: `proved` is
//! `false` whenever there is an overlap).
//!
//! **A circle on the turned generator** (a bent sweep's stretch rim on the end's spindle wall,
//! PF3573): where the curve is a circle and the turned generator over the face's `v` is
//! proved an arc of a circle ([`Curve::as_arc_within`]) whose centre, radius and plane lie
//! within the tolerance of the curve's (each gap counted, the plane's tilt over the radius),
//! the curve runs along the turned generator over that arc: an overlap over each copy of the
//! arc a whole turn apart that `ce` reaches, cut to `ce`, in a half the face turns through,
//! else its ends on the axis as touches. The meetings would leave such an overlap's proof
//! owed; this one is closed form. The gaps bound the two circles apart; at the arc's far end
//! the arc's angle measured on the curve's circle adds up to about one more centre gap, so
//! the bound is not strict there (edge-review-1: within the tolerance in every probe).
//!
//! **A line along the axis** (a lone bend's cut, PF3544: the side past the axis, turned,
//! meets the other side's edge on the axis). Every point of the line is on the axis, and
//! every turned generator stands one distance from an axis point, so the line's meetings with
//! the generator turned to the face's first `u` are its meetings with the face, overlaps
//! included; they are read as above, in that one half. The net collapses to the pole there
//! and cannot place a foot of an axis point (every `u` is one). Taken where the line's points
//! at 0 and 1 lie within the rounding of the axis and the revolution has a pole.
//!
//! **Where it is taken.** Decided up front from the definitions: a revolution with a NURBS
//! (or conic) generator in one half-plane with positive weights and a pole, and a NURBS
//! curve with positive weights whose control points lie in a plane through the axis to the
//! rounding, on both sides of the axis (so it passes the axis, where the surface's net
//! collapses to its pole and its patch search cannot decide the band), or a circle in such a
//! plane centred off the axis, placed by its NURBS form over the whole turn, where the whole
//! generator turned into the circle's half, or else into the other half, is proved an arc of
//! it within the resolution, as above (PF3573: that arc is tangent to the surface all along,
//! which the net cannot decide; a circle centred on the axis is `meridian`'s; the other half
//! is a lemon's, whose generator lies past the axis from its circle's centre, PF3147: a
//! section circle at a tight bend's end, read from a seam square to the path's plane). Any other circle takes the net as before:
//! the meetings would read one lying within the tolerance of the wall along a stretch, but
//! not on its generator's circle, as two crossings where the net reads the stretches
//! (edge-review-1). Any other pair takes the surface's net as before.

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::CurveError;
use scx_curve::Meeting;
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Procedural, Revolution};

/// The rounding of a coordinate of size `size`: the slack within which a point is on a
/// plane or half-plane through the stored axis.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// The pair, decided up front.
pub(super) struct AcrossAxis<'a> {
    curve: &'a Curve,
    revolution: &'a Revolution,
    /// The generator over its range, exactly.
    generator: NurbsCurve<3>,
    /// The generator's half-plane direction.
    g: Vec3,
    /// The curve's plane's direction square to the axis.
    e: Vec3,
    /// The curve is a line along the axis (PF3544): every half-plane holds it.
    along: bool,
}

/// The part of `w` square to the unit `a`.
fn radial(w: Vec3, a: Vec3) -> Vec3 {
    w - a * w.dot(a)
}

fn positive(weights: Option<&[f64]>) -> bool {
    weights.is_none_or(|w| w.iter().all(|&x| x > 0.0))
}

/// `turned` over `ve` proved an arc ([`Curve::as_arc_within`]) of the circle `k` within `tol`:
/// the proof's bound, the circles' centres, radii and planes' tilt over the radius, all
/// counted in `tol` (module docs: not strict at the arc's far end). The arc's circle and its
/// angle; `None` where it is not so proved.
fn arc_on(k: &Circle, turned: &Curve, ve: Extent1d, tol: f64) -> Option<(Circle, Extent1d)> {
    let (arc, range, within) = turned.as_arc_within(ve, tol)?;
    let (f, g) = (k.frame(), arc.frame());
    let (r, rg) = (k.radius().mm(), arc.radius().mm());
    let tilt = f.z().as_vec().cross(g.z().as_vec()).length();
    let apart = within + (f.origin() - g.origin()).length() + (r - rg).abs() + r * tilt;
    (apart <= tol).then_some((arc, range))
}

impl<'a> AcrossAxis<'a> {
    /// The pair when `c` and the procedural surface `q` take this route at `res` (module docs).
    pub(super) fn of(c: &'a Curve, q: &'a Procedural, res: Resolution) -> Option<Self> {
        let Definition::Revolution(revolution) = q.definition() else {
            return None;
        };
        if let Curve::Line(l) = c {
            return Self::along_axis(c, l, revolution);
        }
        // A circle is placed by its NURBS form over the whole turn: the same points.
        let form;
        let n: &NurbsCurve<3> = match c {
            Curve::Nurbs(n) => n,
            Curve::Circle(_) => {
                form = c.nurbs_form(Extent1d::new(0.0, TAU)?).ok()?.curve;
                &form
            }
            _ => return None,
        };
        if !positive(n.weights()) || revolution.poles().is_empty() {
            return None;
        }
        let generator = revolution.generator_nurbs()?;
        let (a, o) = (revolution.axis().as_vec(), revolution.origin());
        let pts = |m: &NurbsCurve<3>| -> Vec<Point3> {
            m.points().iter().map(|&p| Point3::from_array(p)).collect()
        };
        let (gp, cp) = (pts(&generator), pts(n));
        let size = gp
            .iter()
            .chain(&cp)
            .map(|&p| (p - o).length())
            .fold(0.0, f64::max)
            + (o - Point3::ORIGIN).length();
        let slack = rounding(size);
        // The generator in one half-plane, along `g`.
        let g = revolution.half_plane(&generator, slack)?;
        // The curve in the plane through the axis along `e`, on both sides of the axis.
        let mut e = cp
            .iter()
            .map(|&p| radial(p - o, a))
            .max_by(|p, q| p.length().total_cmp(&q.length()))?
            .normalized()?
            .as_vec();
        let e_across = a.cross(e);
        if !cp
            .iter()
            .all(|&p| radial(p - o, a).dot(e_across).abs() <= slack)
        {
            return None;
        }
        let beyond = cp.iter().any(|&p| radial(p - o, a).dot(e) < -slack);
        let taken = match c {
            // A circle centred on the axis is a meridian: the generator against its sphere
            // decides it (`meridian`), a touch at a tip included. One off it is taken only
            // where the generator turned into one half is proved an arc of it: its centre's
            // (an apple's rim), else the other (a lemon's, whose generator lies past the axis
            // from its circle's centre, PF3147), which `e` then names; any other circle keeps
            // the net (module docs).
            Curve::Circle(k) => {
                radial(k.frame().origin() - o, a).length() > slack && {
                    let on = |e: Vec3| -> Option<bool> {
                        let turned =
                            revolution.turned_curve(&generator, revolution.turn_to(g, e))?;
                        Some(
                            arc_on(
                                k,
                                &Curve::Nurbs(Arc::new(turned)),
                                revolution.range(),
                                res.zone().mm(),
                            )
                            .is_some(),
                        )
                    };
                    if on(e)? {
                        true
                    } else if on(-e)? {
                        e = -e;
                        true
                    } else {
                        false
                    }
                }
            }
            _ => beyond,
        };
        if !taken {
            return None;
        }
        Some(Self {
            curve: c,
            revolution,
            generator,
            g,
            e,
            along: false,
        })
    }

    /// PF3544: a line along the axis of a revolution with a pole (a lone bend's side past
    /// its axis turned, its cut along the axis the other side's edge). Every point of the
    /// line is on the axis, so its distance from the surface is its distance from the
    /// generator turned to any `u` (all turned generators stand at one distance from an
    /// axis point): the line's meetings with the generator turned to the face's first `u`
    /// are its meetings with the face, overlaps included (a shallow lens's generator
    /// within the tolerance of the axis about each pole). The net collapses to the pole
    /// there and its search cannot place a foot of an axis point (every `u` is one). Taken
    /// where the line's points at 0 and 1 (an edge's span, as the boolean's edges are
    /// stored) are within the rounding of the axis.
    fn along_axis(c: &'a Curve, l: &scx_curve::Line, revolution: &'a Revolution) -> Option<Self> {
        if revolution.poles().is_empty() {
            return None;
        }
        let generator = revolution.generator_nurbs()?;
        if !positive(generator.weights()) {
            return None;
        }
        let (a, o) = (revolution.axis().as_vec(), revolution.origin());
        let ends = [l.point(0.0), l.point(1.0)];
        let size = generator
            .points()
            .iter()
            .map(|&p| Point3::from_array(p))
            .chain(ends)
            .map(|p| (p - o).length())
            .fold(0.0, f64::max)
            + (o - Point3::ORIGIN).length();
        let slack = rounding(size);
        let g = revolution.half_plane(&generator, slack)?;
        ends.iter()
            .all(|&p| radial(p - o, a).length() <= slack)
            .then_some(Self {
                curve: c,
                revolution,
                generator,
                g,
                e: g,
                along: true,
            })
    }

    /// Every place where the curve over `ce` meets the face over `se`, within `res.zone()`,
    /// sorted by `t` (module docs).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`] where an overlap is not proved; [`SurfaceError::Exhausted`], [`SurfaceError::Stopped`].
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let Some(ve) = se.y_interval().intersect(self.revolution.range()) else {
            return Ok(Vec::new());
        };
        let (a, o) = (self.revolution.axis().as_vec(), self.revolution.origin());
        let undecided = SurfaceError::Undecided { t: ce.mid() };
        let ue = se.x_interval();
        let mut hits: Vec<CurveSurfaceHit> = Vec::new();
        let halves: &[(Vec3, bool)] = if self.along {
            &[(self.e, true)]
        } else {
            &[(self.e, true), (-self.e, false)]
        };
        for &(e, own) in halves {
            // The generator turned into `e`'s half; its `u` in the face's, else (`inside`
            // false) the face's first `u`, where the axis points it shares are placed. A line
            // along the axis takes the face's first `u`, inside.
            let turn = if self.along {
                ue.min()
            } else {
                self.revolution.turn_to(self.g, e)
            };
            let (u, inside) = match Revolution::turn_within(turn, ue) {
                Some(u) => (u, true),
                None => (ue.min(), false),
            };
            let turned = self
                .revolution
                .turned_curve(&self.generator, turn)
                .ok_or(undecided)?;
            let turned = Curve::Nurbs(Arc::new(turned));
            let on_axis = |v: f64| radial(turned.point(v) - o, a).length() <= tol;
            // A circle the turned generator is an arc of (a stretch's end circle at a bent
            // sweep's side, PF3573): the overlap is that arc, proved in closed form; the
            // meetings' overlap proof would be owed.
            match self.arc_of_circle(&turned, ve, ce, tol) {
                Some(stretches) => {
                    for (t, [va, vb]) in stretches {
                        if inside {
                            hits.push(CurveSurfaceHit::Overlap { t });
                            continue;
                        }
                        for (tt, vv) in [(t.min(), va), (t.max(), vb)] {
                            if on_axis(vv) {
                                hits.push(self.touch(tt, u, vv));
                            }
                        }
                    }
                    continue;
                }
                // `of` proved the whole generator in the circle's half an arc of it; the
                // face's part of it is then one too, unless its `v` is too short for the
                // proof's three points. The meetings would read the circle lying along the
                // turned generator there as crossings: refused, no answer is claimed.
                None if own && matches!(self.curve, Curve::Circle(_)) => {
                    return Err(undecided);
                }
                None => {}
            }
            let met = self
                .curve
                .meetings(*ce, &turned, ve, tol, budget, stop)
                .map_err(|x| match x {
                    CurveError::Exhausted(x) => SurfaceError::Exhausted(x),
                    CurveError::Stopped => SurfaceError::Stopped,
                    _ => undecided,
                })?;
            // An overlap whose proof is owed is refused: this answer carries no claim.
            if met.owed.is_some() {
                return Err(undecided);
            }
            for meet in met.meets {
                match meet {
                    Meeting::Overlap {
                        over: [t, v],
                        reversed,
                        ..
                    } => {
                        if inside {
                            hits.push(CurveSurfaceHit::Overlap { t });
                            continue;
                        }
                        for (tt, vv) in [
                            (t.min(), if reversed { v.max() } else { v.min() }),
                            (t.max(), if reversed { v.min() } else { v.max() }),
                        ] {
                            if on_axis(vv) {
                                hits.push(self.touch(tt, u, vv));
                            }
                        }
                    }
                    Meeting::Point { t: [t, v], .. } => {
                        let axis = on_axis(v);
                        if !inside && !axis {
                            continue;
                        }
                        let end = t == ce.min() || t == ce.max();
                        // a line along the axis does not pass from the turned generator to
                        // its mirror there: its tangents decide (PF3544 review)
                        let contact = if axis && !end && !self.along {
                            Contact::Tangent
                        } else {
                            self.contact(&turned, t, v)
                        };
                        hits.push(CurveSurfaceHit::Point {
                            t,
                            uv: Point2::new(u, v),
                            point: self.curve.point(t),
                            contact,
                        });
                    }
                }
            }
        }
        // A point inside an overlap's stretch is the overlap's.
        let stretches: Vec<Extent1d> = hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Overlap { t } => Some(*t),
                CurveSurfaceHit::Point { .. } => None,
            })
            .collect();
        hits.retain(|h| match h {
            CurveSurfaceHit::Point { t, .. } => {
                !stretches.iter().any(|s| s.contains_value(*t, 0.0))
            }
            CurveSurfaceHit::Overlap { .. } => true,
        });
        hits.sort_by(|p, q| p.order_t().total_cmp(&q.order_t()));
        hits.dedup_by(|q, p| match (p, q) {
            (CurveSurfaceHit::Point { point: x, .. }, CurveSurfaceHit::Point { point: y, .. }) => {
                (*x - *y).length() <= tol
            }
            _ => false,
        });
        Ok(hits)
    }

    /// Where the curve is a circle and `turned` over `ve` is proved an arc of it within `tol`
    /// ([`arc_on`]): the stretches of `ce` over that arc, each with the generator's `v` at its
    /// two ends (the arc's start is the generator at `ve.min()`). `None` where it is not so
    /// proved: in the circle's own half a refusal, in the other the meetings decide it.
    fn arc_of_circle(
        &self,
        turned: &Curve,
        ve: Extent1d,
        ce: &Extent1d,
        tol: f64,
    ) -> Option<Vec<(Extent1d, [f64; 2])>> {
        let Curve::Circle(k) = self.curve else {
            return None;
        };
        let (arc, range) = arc_on(k, turned, ve, tol)?;
        let (f, g) = (k.frame(), arc.frame());
        let rg = arc.radius().mm();
        // the curve's parameter at the arc's start, and the way the arc runs in it
        let sign = k.sense().sign();
        let d = g.origin() + g.x().as_vec() * rg - f.origin();
        let t0 = sign * fmath::atan2(d.dot(f.y().as_vec()), d.dot(f.x().as_vec()));
        let way = if f.z().as_vec().dot(g.z().as_vec()) > 0.0 {
            sign
        } else {
            -sign
        };
        let t1 = t0 + way * range.length();
        let (lo, hi, v_lo, v_hi) = if t0 <= t1 {
            (t0, t1, ve.min(), ve.max())
        } else {
            (t1, t0, ve.max(), ve.min())
        };
        // the arc's copies a whole turn apart that `ce` reaches, each cut to `ce`; a cut end
        // inside the arc has the generator's `v` there by the arc's length
        let v_at = |t: f64| v_lo + (v_hi - v_lo) * (t - lo) / (hi - lo);
        let mut out = Vec::new();
        let first = ((ce.min() - hi) / TAU).floor() as i64;
        let last = ((ce.max() - lo) / TAU).ceil() as i64;
        for n in first..=last {
            let shift = TAU * n as f64;
            let (a, b) = ((lo + shift).max(ce.min()), (hi + shift).min(ce.max()));
            if let Some(t) = Extent1d::new(a, b).filter(|t| t.length() > 0.0) {
                out.push((t, [v_at(a - shift), v_at(b - shift)]));
            }
        }
        Some(out)
    }

    /// A touch at the pole: the curve's `t`, the face's `(u, v)`.
    fn touch(&self, t: f64, u: f64, v: f64) -> CurveSurfaceHit {
        CurveSurfaceHit::Point {
            t,
            uv: Point2::new(u, v),
            point: self.curve.point(t),
            contact: Contact::Tangent,
        }
    }

    /// A crossing where the curve's and the turned generator's unit tangents part by more
    /// than the rounding, else a touch.
    fn contact(&self, turned: &Curve, t: f64, v: f64) -> Contact {
        let unit = |c: &Curve, at: f64| c.jet::<1>(at, Approach::Above).d[0].normalized();
        let (Some(x), Some(y)) = (unit(self.curve, t), unit(turned, v)) else {
            return Contact::Tangent;
        };
        if x.as_vec().cross(y.as_vec()).length() > rounding(1.0) {
            Contact::Crossing
        } else {
            Contact::Tangent
        }
    }
}
