// Written for solidcorex. Apache-2.0.
//! A solid loft whose skin comes back onto itself or onto a cap, read from its sections before
//! any body is made (row PF3287). The skin passes through every section, so a point of a
//! section is a point of the wall, and two facts about the sections are facts about the body:
//!
//! - **Back on a cap.** A point of another section in an end section's plane, inside that
//!   section, is a point of the wall on the cap: the wall touches the cap there or goes through
//!   it.
//! - **Back on itself.** Where two of three or more sections share a point that the others do
//!   not pass through, the skin's line across the sections there leaves the point and returns
//!   to it, so the wall meets itself. Where all of them share it the line is the point
//!   (PF3059, PF3286), and where the skin is the point from the one section to the next, one
//!   band of the wall has collapsed, which the walls' grid decides.
//!
//! The pin builds both, and its own check fails the bodies
//! (`bug:loft-folds-back-on-its-cap`).
//!
//! Not decided here: a skin that meets a cap between two sections (`super::slab` looks for it
//! between parallel planes), and a skin that leaves a point two sections share between the
//! places it is read at ([`collapsed`]). A sweep that marks its folds names the sections whose
//! walls fold there ([`Loft::with_folds`](super::Loft::with_folds)); every other pair is read.

use core::ops::Range;

use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::build::Plan;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::slab::inside;
use super::touches::{Meets, meets};

/// Refuses the solid loft `plan` where its sections show its wall back on a cap
/// ([`LoftRefusal::BackOnCap`]) or on itself ([`LoftRefusal::SectionsMeet`]); the
/// [module](self) has the rules. `folds` lists for each section the later ones it is not read
/// against ([`Loft::folds`](super::Loft::folds)). Each pair of sections charges one unit, and
/// one more for each span read.
// perf: each section's curve split in Bezier spans once, and each two sections' boxes compared:
// sections squared. Where the boxes meet, the one's control points' heights over the other's
// plane are read, and roots sought on a span that reaches it; at each place found the height is
// read again, and the winding only at one proved on the plane (PF3287).
pub(super) fn lies_back(
    plan: &Plan,
    folds: &[Range<usize>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let count = plan.placed.len();
    let wires = (0..count)
        .map(|k| plan.curves.curve(k).ok_or_else(lost))
        .collect::<Result<Vec<_>, _>>()?;
    let rows = wires.iter().map(Meets::new).collect::<Vec<_>>();
    // Each section in its control points' hull, so in their box: two whose boxes are more than
    // the zone apart share no point, and none of the one is inside the other.
    let boxes: Vec<Option<Extent3d>> = wires
        .iter()
        .map(|c| Extent3d::hull(c.points().iter().map(|&p| Point3::from_array(p))))
        .collect();
    let planes: Vec<Option<CapPlane>> = wires
        .iter()
        .zip(&plan.placed)
        .map(|(c, on)| CapPlane::new(c, on.n))
        .collect();
    let near = |k: usize, l: usize| match (boxes.get(k), boxes.get(l)) {
        (Some(Some(a)), Some(Some(b))) => {
            a.expanded(zone).is_none_or(|a| a.intersect(*b).is_some())
        }
        _ => true,
    };
    let folded = |k: usize, l: usize| folds.get(k.min(l)).is_some_and(|r| r.contains(&k.max(l)));
    for (k, row) in rows.iter().enumerate() {
        stop.check().map_err(LoftError::Stopped)?;
        budget.charge(count as u64).map_err(LoftError::Exhausted)?;
        for (l, (on, other)) in planes.iter().zip(&wires).enumerate() {
            let end = l == 0 || l + 1 == count;
            if l == k || !(end || l > k) || folded(k, l) || !near(k, l) {
                continue;
            }
            budget
                .charge(row.spans() as u64)
                .map_err(LoftError::Exhausted)?;
            let on = on.as_ref().ok_or_else(lost)?;
            for t in meets(row, (on.at, on.n), zone + on.slack) {
                let (Some(p), Some(q)) = (wires.get(k).and_then(|c| at(c, t)), at(other, t)) else {
                    continue;
                };
                if p.distance(q) <= zone {
                    if count > 2 && l > k && !collapsed(plan, t, [k, l], p, zone) {
                        let v = plan.v.get(k).copied().unwrap_or(0.0);
                        let at = [t, v];
                        return Err(LoftError::Refused(LoftRefusal::SectionsMeet { at }));
                    }
                } else if end && on.holds(p, zone) && inside(other, p, on.n, zone) {
                    return Err(LoftError::Refused(LoftRefusal::BackOnCap {
                        section: k,
                        end: l,
                    }));
                }
            }
        }
    }
    Ok(())
}

/// A section's plane as its own curve holds it: through a point of the curve, not through its
/// frame's origin, which may be so far off along the plane that a height over it rounds by a
/// good part of the zone.
struct CapPlane {
    at: Point3,
    n: Vec3,
    /// How far the curve's control points stand off the plane, stored as they are.
    slack: f64,
    /// How far any of them is from the coordinates' origin along an axis, and the rounding a
    /// point read from a net of its degree has for each unit of that.
    reach: f64,
    rounding: f64,
}

impl CapPlane {
    /// The plane of `c`, of unit normal `n`; `None` for a curve without points.
    fn new(c: &NurbsCurve<3>, n: Vec3) -> Option<Self> {
        let points = || c.points().iter().map(|&p| Point3::from_array(p));
        let at = points().next()?;
        Some(Self {
            at,
            n,
            slack: points().fold(0.0, |s, p| (p - at).dot(n).abs().max(s)),
            reach: points().fold(0.0, |r, p| largest(p).max(r)),
            // de Boor's three operations a degree on the points and on the weights, the
            // quotient, and the height's difference and dot product, on three axes
            rounding: 3.0 * (6.0 * c.degree() as f64 + 8.0) * f64::EPSILON,
        })
    }

    /// Whether `p`, a point read from a section of the same degree, is proved within `zone` of
    /// the plane, whichever of the curve's points it is taken through. `false` is no answer.
    fn holds(&self, p: Point3, zone: f64) -> bool {
        let off = self.rounding * self.reach.max(largest(p));
        (p - self.at).dot(self.n).abs() + self.slack + off <= zone
    }
}

/// The largest coordinate of `p`, unsigned.
fn largest(p: Point3) -> f64 {
    p.to_array().into_iter().fold(0.0, |m, x| x.abs().max(m))
}

/// The point of `c` at `t`.
fn at(c: &NurbsCurve<3>, t: f64) -> Option<Point3> {
    c.point(t, Approach::Above).ok().map(Point3::from_array)
}

/// Whether the skin stays on `p`, a point sections `k` and `l` share at `t`, from the one of
/// them to the other: read at the sections between them and midway from each to the next. A
/// skin that leaves the point and is back at each of those is taken to stay, and is not
/// refused.
fn collapsed(plan: &Plan, t: f64, [k, l]: [usize; 2], p: Point3, zone: f64) -> bool {
    let near = |v: f64| {
        plan.plain
            .surface
            .point([t, v], [Approach::Above; 2])
            .is_ok_and(|q| Point3::from_array(q).distance(p) <= zone)
    };
    let between = plan.v.get(k..=l).unwrap_or_default();
    between
        .windows(2)
        .all(|w| matches!(*w, [a, b] if near(f64::midpoint(a, b)) && near(b)))
}
