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
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};

use super::build::Plan;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::section::Placed;
use super::slab::inside;
use super::touches::{Meets, meets};

/// Refuses the solid loft `plan` where its sections show its wall back on a cap
/// ([`LoftRefusal::BackOnCap`]) or on itself ([`LoftRefusal::SectionsMeet`]); the
/// [module](self) has the rules. `folds` lists for each section the later ones it is not read
/// against ([`Loft::folds`](super::Loft::folds)). Each pair of sections charges one unit, and
/// one more for each span read.
// perf: each section's curve split in Bezier spans once, and each two sections' boxes compared:
// sections squared. Where the boxes meet, the one's control points' heights over the other's
// plane are read, and roots sought on a span that reaches it (PF3287).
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
    let near = |k: usize, l: usize| match (boxes.get(k), boxes.get(l)) {
        (Some(Some(a)), Some(Some(b))) => {
            a.expanded(zone).is_none_or(|a| a.intersect(*b).is_some())
        }
        _ => true,
    };
    let folded = |k: usize, l: usize| folds.get(k.min(l)).is_some_and(|r| r.contains(&k.max(l)));
    let sections: Vec<(&Placed, &NurbsCurve<3>)> = plan.placed.iter().zip(&wires).collect();
    for (k, row) in rows.iter().enumerate() {
        stop.check().map_err(LoftError::Stopped)?;
        budget.charge(count as u64).map_err(LoftError::Exhausted)?;
        for (l, &(on, other)) in sections.iter().enumerate() {
            let end = l == 0 || l + 1 == count;
            if l == k || !(end || l > k) || folded(k, l) || !near(k, l) {
                continue;
            }
            budget
                .charge(row.spans() as u64)
                .map_err(LoftError::Exhausted)?;
            for t in meets(row, (on.origin, on.n), zone) {
                let (Some(p), Some(q)) = (wires.get(k).and_then(|c| at(c, t)), at(other, t)) else {
                    continue;
                };
                if p.distance(q) <= zone {
                    if count > 2 && l > k && !collapsed(plan, t, [k, l], p, zone) {
                        let v = plan.v.get(k).copied().unwrap_or(0.0);
                        let at = [t, v];
                        return Err(LoftError::Refused(LoftRefusal::SectionsMeet { at }));
                    }
                } else if end && inside(other, p, on.n, zone) {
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
