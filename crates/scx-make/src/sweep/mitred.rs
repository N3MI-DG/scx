// Written for solidcorex. Apache-2.0.
//! A bend between two straight legs whose profile reaches past the bend's axis, with the legs
//! mitred past it (row `PF5371`).
//!
//! Write `e` for the reach past the axis, `T` for the turn and `k = tan(T / 2)`. A point the
//! profile sweeps round the bend past its axis, at distance `r` and angle `f` from the end of the
//! first leg, lies in the first leg at depth `r sin f` and in the second at depth `r sin(T - f)`.
//! One of the two angles is at most `T / 2`, so where the profile past the axis is, at every
//! height along it, one stretch `[0, r]` from the axis, and both legs are at least `e k` long,
//! the legs cover all the bend sweeps there. So nothing is turned past the axis: the part of the
//! profile past it is swept along the two legs alone, met on the plane through the axis that
//! halves the turn, and the part short of it as before.
//!
//! The parts are the near side's two legs and its sector, and the far side's two mitred legs as
//! one body. They meet face to face, on the sector's two caps and on the plane of the axis along
//! each leg, and nowhere run beside each other: the legs' walls past the axis, `e (1 - cos T)`
//! apart at the bend's ends, are cut on the halving plane before anything is united. A leg
//! between two such bends is parted between them past both mitres.

use scx_brep::op::Cx;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use super::bent::{Bend, Cut, Placed, cut_at_axis, named_walls, side_joins, station};
use super::cornered::Part;
use super::walls::{self, SweepFaces};
use crate::error::{Defect, MakeError};
use crate::frames::{Path, Piece};
use crate::revolve::{Lens, Turn, revolve_joined_lens};
use crate::{Made, extrude::Arcs};

/// Whether the profile whose stored loop `outer` winds counter-clockwise is, past the line
/// `q . d = at` (`d` a unit direction in its plane), one stretch from that line at every height
/// along it. Every bit of the loop past the line then runs up, along `d` turned a quarter turn:
/// each crossing of a height past the line leaves the material, so there is at most one. A
/// segment the test cannot read (an ellipse or hyperbola arc past the line, a free curve whose
/// controls do not rise) is read as not so. `pad` is the rounding of `at` and the points.
pub(super) fn one_stretch(outer: &[Segment], d: (f64, f64), at: f64, pad: f64) -> bool {
    let place = |x: f64, y: f64| (x * d.0 + y * d.1 - at, y * d.0 - x * d.1);
    outer.iter().all(|s| {
        let (a, b) = (s.start(), s.end());
        let (a, b) = (place(a.x, a.y), place(b.x, b.y));
        // controls whose hull holds the segment: one past the line, they must rise throughout
        let rises = |q: &[(f64, f64)]| {
            q.iter().all(|q| q.0 <= pad)
                || q.iter()
                    .zip(q.iter().skip(1))
                    .all(|(p, q)| q.1 >= p.1 - pad)
        };
        match s {
            Segment::Line { .. } => rises(&[a, b]),
            Segment::Arc { .. } | Segment::Circle { .. } => {
                let Some(g) = walls::arc2(s) else {
                    return false;
                };
                let c = place(g.centre.x, g.centre.y);
                let turn = fmath::atan2(d.1, d.0);
                let on = |phi: f64| walls::within(turn + phi, g.a0, g.sweep);
                let way = g.sense.sign();
                // a stretch of the arc past the line holds its start, its end or its farthest
                // point, and rises throughout where it does there and holds no turning point
                let fine = |q: (f64, f64)| q.0 <= pad || (q.0 - c.0) * way >= -pad;
                let top = core::f64::consts::FRAC_PI_2;
                fine(a)
                    && fine(b)
                    && !(on(0.0) && c.0 + g.radius > pad && g.sense == Sense::Reversed)
                    && !((on(top) || on(-top)) && c.0 > pad)
            }
            Segment::Cubic { c1, c2, .. } => rises(&[a, place(c1.x, c1.y), place(c2.x, c2.y), b]),
            Segment::Conic { apex, .. } => rises(&[a, place(apex.x, apex.y), b]),
            Segment::Bezier(z) => {
                let q: Vec<_> = z.controls().iter().map(|q| place(q.x, q.y)).collect();
                rises(&q)
            }
            _ => {
                walls::extent_along(
                    core::slice::from_ref(s),
                    scx_num::vector2d::Vec2::new(d.0, d.1),
                )
                .1 <= at + pad
            }
        }
    })
}

/// How long the legs' mitre is past each bend's axis, `e tan(turn / 2)`, for the bends this
/// module sweeps (module docs), `None` for any other: a turn under a half one between two lines
/// joined to it smoothly, the profile past the axis by over the zone (the far side's bodies are
/// that thick), [`one_stretch`] there at every height and no hole of it reaching there, and the
/// legs longer than their mitres by over the zone. The mitre's own length may be under the zone:
/// no edge of the body is that long. A free curve that crosses the axis is not taken: its legs'
/// walls are nets, which the join of the two sides leaves parted along the axis.
pub(super) fn mitres(
    profile: &Region,
    path: &Path,
    bends: &[Option<Bend>],
    closed: bool,
    zone: f64,
) -> Vec<Option<f64>> {
    let joints: Vec<(Piece, bool)> = path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
    let n = joints.len();
    let line = |i: Option<usize>| match joints.get(i?)?.0 {
        Piece::Line { from, to } => Some(from.distance(to)),
        _ => None,
    };
    let outer = profile.outer().segments();
    let mut out: Vec<Option<f64>> = bends
        .iter()
        .enumerate()
        .map(|(i, b)| {
            let b = b.as_ref()?;
            let past = b.reach - b.radius;
            let pad = gamma(16) * b.scale;
            let &(Piece::Arc { angle, .. }, corner) = joints.get(i)? else {
                return None;
            };
            let [before, after] = legs(i, n, closed);
            line(before)?;
            line(after)?;
            let corners = corner || joints.get(after?)?.1;
            let t = angle.abs();
            if past <= zone.max(pad) || corners || t >= core::f64::consts::PI || before == after {
                return None;
            }
            let short = profile
                .holes()
                .iter()
                .all(|h| walls::reach(h.segments(), b.toward, zone) <= b.radius + pad);
            let parted = outer
                .iter()
                .any(|s| s.is_general() && crosses(s, b.toward, b.radius));
            (short && !parted && one_stretch(outer, b.toward, b.radius, pad))
                .then(|| past * fmath::tan(0.5 * t))
        })
        .collect();
    // each leg holds the mitres at its ends
    let tight: Vec<usize> = (0..n)
        .filter(|&j| {
            let ends = [(j + n - 1) % n, (j + 1) % n].map(|i| {
                let [before, after] = legs(i, n, closed);
                let beside = before == Some(j) || after == Some(j);
                out.get(i)
                    .copied()
                    .flatten()
                    .filter(|_| beside)
                    .unwrap_or(0.0)
            });
            line(Some(j)).is_some_and(|l| l - ends.iter().sum::<f64>() <= zone)
        })
        .collect();
    for j in tight {
        for i in [(j + n - 1) % n, (j + 1) % n] {
            if legs(i, n, closed).contains(&Some(j))
                && let Some(m) = out.get_mut(i)
            {
                *m = None;
            }
        }
    }
    out
}

/// How far, at the most, the two legs' walls past the axis of bend `i` leave each other's plane:
/// each is as long as its leg less the leg's mitres (`mitres`), and they turn by the bend. Within
/// the resolution the two are one face to it, and the body's own edges between them are lost.
pub(super) fn stand_apart(i: usize, path: &Path, mitres: &[Option<f64>], closed: bool) -> f64 {
    let joints: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
    let n = joints.len();
    let at = |i: Option<usize>| {
        i.and_then(|i| mitres.get(i).copied().flatten())
            .unwrap_or(0.0)
    };
    let turn = match joints.get(i) {
        Some(Piece::Arc { angle, .. }) => angle.abs().min(core::f64::consts::FRAC_PI_2),
        _ => 0.0,
    };
    let [before, after] = legs(i, n, closed);
    [before, after]
        .into_iter()
        .flatten()
        .filter_map(|j| match joints.get(j)? {
            Piece::Line { from, to } => {
                let [a, b] = legs(j, n, closed);
                Some(from.distance(*to) - at(a) - at(b))
            }
            _ => None,
        })
        .fold(0.0, f64::max)
        * fmath::sin(turn)
}

/// Whether the free curve `s` may lie on both sides of the line `q . d = at`: its controls do.
fn crosses(s: &Segment, d: (f64, f64), at: f64) -> bool {
    let d = scx_num::vector2d::Vec2::new(d.0, d.1);
    let (lo, hi) = walls::extent_along(core::slice::from_ref(s), d);
    lo < at && at < hi
}

/// Whether a line of `outer` slanted to the axis `q . d = at` crosses it and runs on past it by
/// more than the zone, as the legs' mitre holds it: `turn` is the bend's. For a reach past the
/// axis within the zone, whose vertex the walls would turn in place: it then ends off that line's
/// walls by as much.
pub(super) fn slants_past(
    outer: &[Segment],
    d: (f64, f64),
    (at, pad): (f64, f64),
    turn: f64,
    zone: f64,
) -> bool {
    let place = |x: f64, y: f64| (x * d.0 + y * d.1 - at, y * d.0 - x * d.1);
    outer
        .iter()
        .filter(|s| matches!(s, Segment::Line { .. }))
        .any(|s| {
            let (a, b) = (s.start(), s.end());
            let (a, b) = (place(a.x, a.y), place(b.x, b.y));
            let (near, far) = if a.0 < b.0 { (a, b) } else { (b, a) };
            if near.0 >= -pad || far.0 <= pad {
                return false;
            }
            let up = (far.1 - near.1).abs() * (far.0 / (far.0 - near.0));
            up > pad && fmath::hypot(up, far.0 / fmath::cos(0.5 * turn)) > zone
        })
}

/// The pieces before and after piece `i` of `n`.
pub(super) fn legs(i: usize, n: usize, closed: bool) -> [Option<usize>; 2] {
    if closed {
        [Some((i + n - 1) % n), Some((i + 1) % n)]
    } else {
        [i.checked_sub(1), Some(i + 1).filter(|&j| j < n)]
    }
}

/// Where the two bends at the ends of a leg `length` long part it, from its start: midway
/// between their mitres `[first, second]`. A leg with one bend is that bend's whole.
fn parted(length: f64, [first, second]: [Option<f64>; 2]) -> Option<f64> {
    let (a, b) = (first?, second?);
    Some(a + 0.5 * (length - a - b))
}

/// The parts of the bend `bend` (module docs) and of its two legs, or of their stretches
/// nearer it than the next such bend, in the order they join.
///
/// # Errors
///
/// The cut's, the walls' and the revolution's.
#[allow(clippy::too_many_arguments)]
pub(super) fn parts(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    (bend, mitres): (&Bend, &[Option<f64>]),
    basis: &mut Option<scx_num::cert::Basis>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Part>, MakeError> {
    let res = cx.doc.resolution();
    let gap = || MakeError::Defect(Defect::Interval);
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let (n, closed) = (joints.len(), path.is_closed(res));
    let i = bend.piece;
    let [Some(before), Some(after)] = legs(i, n, closed) else {
        return Err(gap());
    };
    let Placed {
        frame,
        turn,
        region,
    } = super::bent::placed(profile, plane, path, bend, res)?;
    let (centre, k) = (frame.origin(), frame.y().as_vec());
    // Each leg along its own direction, its part of the path moved onto the axis: its ends there,
    // the end away from the bend first.
    let leg = |j: usize, first: bool| -> Result<(Vec3, Point3, [bool; 2]), MakeError> {
        let Some(&(Piece::Line { from, to }, f)) = joints.get(j) else {
            return Err(gap());
        };
        let length = from.distance(to);
        let at = |i: usize| mitres.get(i).copied().flatten();
        let ends = |i: usize| legs(i, n, closed);
        let [near, far] = [(j + n - 1) % n, (j + 1) % n];
        let shared = parted(
            length,
            [
                at(near).filter(|_| ends(near)[1] == Some(j)),
                at(far).filter(|_| ends(far)[0] == Some(j)),
            ],
        );
        let whole = shared.is_none();
        let caps = [
            whole && first && j == 0 && !closed,
            whole && !first && j + 1 == n && !closed,
        ];
        let t = station(path, f)?.tangent.as_vec();
        // the leg's own end away from the bend, so its cap is where the path has it
        let end = match shared {
            None if first => from,
            None => to,
            Some(s) => from + t * s,
        };
        Ok((t, end + k.cross(t) * bend.radius, caps))
    };
    let (t1, from, [starts, _]) = leg(before, true)?;
    let (t2, to, [_, ends]) = leg(after, false)?;
    let square =
        |at, t: Vec3| Frame::new(at, t, k.cross(t)).ok_or(MakeError::Defect(Defect::PlaneFrame));
    let mut out = Vec::new();
    // `made`, a sweep of the cut's piece `cut` along the pieces `along`, as a part.
    let mut take = |made: Made<SweepFaces>, cut: &Cut, along: &[usize]| {
        let loose = along
            .iter()
            .zip(&made.faces.walls)
            .map(|(&p, w)| Ok((p, named_walls(profile, &cut.sources, w)?)))
            .collect::<Result<Vec<_>, MakeError>>()?;
        out.push(Part {
            body: made.body,
            walls: Vec::new(),
            start: if starts && along.first() == Some(&before) {
                made.faces.start
            } else {
                Vec::new()
            },
            end: if ends && along.last() == Some(&after) {
                made.faces.end
            } else {
                Vec::new()
            },
            loose,
            at_corners: Vec::new(),
            warnings: made.faces.warnings,
        });
        Ok::<_, MakeError>(())
    };
    let near = cut_at_axis(&region, true, bend, profile, cx)?;
    for cut in &near {
        if cut.basis.is_some() {
            *basis = cut.basis;
        }
        let joins = side_joins(profile, joins, &cut.region, &cut.sources);
        let straight = |a, b| path.alike(&[Piece::Line { from: a, to: b }], res);
        let leg = walls::build(
            &cut.region,
            &joins,
            &square(from, t1)?,
            &straight(from, centre)?,
            *cx.doc,
        )?;
        take(leg, cut, &[before])?;
        let sector = revolve_joined_lens(
            &cut.region,
            &joins,
            &frame,
            Turn::Partial {
                from: 0.0,
                to: turn,
            },
            (Arcs::Join, Lens::Horn),
            cx,
        )?;
        let sector = Made {
            body: sector.body,
            faces: SweepFaces {
                start: Vec::new(),
                end: Vec::new(),
                walls: vec![sector.faces.walls],
                corners: Vec::new(),
                basis: None,
                warnings: Vec::new(),
            },
        };
        take(sector, cut, &[i])?;
        let leg = walls::build(
            &cut.region,
            &joins,
            &square(centre, t2)?,
            &straight(centre, to)?,
            *cx.doc,
        )?;
        take(leg, cut, &[after])?;
    }
    let mitred = path.alike(
        &[
            Piece::Line { from, to: centre },
            Piece::Line { from: centre, to },
        ],
        res,
    )?;
    for cut in &cut_at_axis(&region, false, bend, profile, cx)? {
        if cut.basis.is_some() {
            *basis = cut.basis;
        }
        let joins = side_joins(profile, joins, &cut.region, &cut.sources);
        let legs = walls::build(&cut.region, &joins, &square(from, t1)?, &mitred, *cx.doc)?;
        take(legs, cut, &[before, after])?;
    }
    Ok(out)
}
