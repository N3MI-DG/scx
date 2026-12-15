// Written for solidcorex. Apache-2.0.
//! A thread's end round turned on its chart before the offset, where the screw's end crosses
//! the round's seam on its inner land (row `PF4597`; the pin's `screw_reach::rounded_seam`,
//! `RoundedSeam::Turn` through `inner_rail::crossed`, #31237).
//!
//! A thread run out under a circular round (a cylinder's top rim rounded, then threaded) leaves
//! the round closed about the axis above the thread and cut down to the root land below it.
//! The round's seam (its net's `u` cut, a meridian) ends on that land between two arcs of the
//! round's edge with the land. The flank's corner on the land (round, land and flank meet
//! there) sits a little round the axis from the seam's end. Offset, the corner slides along
//! the land with the screw: where it passes the seam's meridian, the short arc between them
//! would run backwards and the replacement refuses it (`GapDoesNotClose`). The pin turns every
//! face of the round half a turn first, so that the seam lies on the far side, the two arcs
//! join where the seam ended, and the corner slides along one arc.
//!
//! **The trigger** ([`crossed`], the pin's `inner_rail::crossed` and `inner_rail_crosses`).
//! The asked faces hold a screw sweep (the axis); an asked round reads as a torus about that
//! axis ([`crate::round_end::tube`]) and is closed in `u` (a full revolution, the pin's
//! `full_revolution`). One of its seam's ends lies on exactly the round and an asked land (a
//! cylinder about the axis at any radius: the land may cut the round), off the round's centre plane
//! and off the axis; the seam lies in the meridian plane through that end (its control points
//! within an eighth of the zone, the pin's `controls_in_meridian`). An edge from that end
//! between the round and the land runs to a corner of three faces, one of them an asked screw
//! flank about the axis. The corner's place after the offset is where the moved flank meets
//! the moved land at the moved round's level on it ([`moved_corner`], the pin's
//! `thread_cap_corner` on `LandSection::on_round`'s plane). The round turns where that place
//! and the corner's old place lie on the seam's half of the axis, the old one off the seam's
//! meridian and the new one on it or past it ([`reaches_meridian`]), less than half a pitch
//! apart along the axis, and the edge between the seam's end and the corner is the short arc
//! (every control point on the corner's side of the meridian).
//!
//! **The turn** ([`turned`]). The faces of the round's torus walked from it across its edges
//! ([`crate::round_end::terminal_round`]) must all be asked and closed, and no vertex of
//! theirs may lie on the meridian opposite the seam's end (the pin's `can_turn_group`). Each is
//! turned half a period ([`scx_brep::seam::turn_seam`]); a face whose seam end lands off its
//! rim's arcs drops onto the edge its new meridian meets, and the arcs join where it ended.
//! The pin turns by `pi` about the axis; the net's seam is its `u` cut, so half a period is
//! the same place. Any turn refused leaves the body as it was, and the offset goes on without.
//!
//! **Against the pin.** The pin finds the moved corner on its moved surfaces (the replacements
//! `prepare_offset` made) with interval bounds. Here the moved flank is the screw of the
//! source's offset generator, exactly `C(v) = S(u0, v) + d n(u0, v)` at one turn `u0`, and the
//! corner is the root of its distance from the axis less the moved land's radius, found by
//! bisection on a sampled bracket, then screwed to the moved round's level: nothing is fitted
//! before the offset.
//!
//! **Cost.** For each asked face that reads as a torus about the screw's axis, its seam's two
//! ends; at a matching end, one root search on the flank's generator (64 samples and a
//! bisection). Nothing for a body with no asked screw flank.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::seam::{Gap, SeamRoom, closed_spline, turn_seam};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Definition, Motion, Surface};

use crate::join::Offset;
use crate::margin::outward_sign;
use crate::round_end::{Tube, terminal_round, tube};

/// A round to turn: its faces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Turn {
    rounds: Vec<FaceId>,
}

/// A screw flank: its surface, the screw's point on the axis, its unit axis and its pitch.
struct Flank<'a> {
    surface: &'a Surface,
    origin: Point3,
    axis: Vec3,
    pitch: f64,
}

/// The screw sweep `s` reads as, with its screw; `None` for anything else.
fn screw_of(s: &Surface) -> Option<(Surface, Point3, Vec3, f64)> {
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let (read, _) = scx_surface::as_screw(s)?;
    let Surface::Procedural(p) = &read else {
        return None;
    };
    let Definition::Sweep(sweep) = p.definition() else {
        return None;
    };
    let Motion::Screw(screw) = sweep.motion() else {
        return None;
    };
    let (o, k, pitch) = (screw.origin(), screw.axis().as_vec(), screw.pitch());
    Some((read.clone(), o, k, pitch))
}

/// The pin's `reaches_meridian`: `before` (the corner's old side of the meridian) is off it by
/// more than `tol`, and `after` is on the other side by more than `tol`, or within `tol` of
/// the meridian with its `uncertainty` added.
fn reaches_meridian(before: f64, after: f64, uncertainty: f64, tol: f64) -> bool {
    let meets = after.abs() + uncertainty <= tol;
    before > tol && (after < -tol || meets) || before < -tol && (after > tol || meets)
}

/// The faces of `body` at vertex `v`.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body
        .vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// An edge's curve's control points, for a NURBS curve; `None` for any other.
fn control_points(body: &Brep, e: EdgeId) -> Option<Vec<Point3>> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => Some(n.points().iter().map(|p| Point3::from_array(*p)).collect()),
        _ => None,
    }
}

/// The sign that takes a face's natural normal from `centre` outward: `+1` where the normal
/// at the middle of the surface's working domain points away from the circle of radius `r`
/// about `axis` through `centre` (`r = 0`: from the axis), `-1` towards it.
fn away(s: &Surface, centre: Point3, axis: Vec3, r: f64) -> Option<f64> {
    let d = s.domain().working(
        scx_num::domain::Clamp::Sample,
        scx_num::domain::Clamp::Sample,
    );
    let uv = Point2::new(0.5 * (d.x_min() + d.x_max()), 0.5 * (d.y_min() + d.y_max()));
    let p = s.point(uv);
    let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
    let from = p - centre;
    let radial = from - axis * from.dot(axis);
    let on = centre + radial.normalized()?.as_vec() * r;
    let sign = n.dot(p - on);
    (sign != 0.0).then_some(sign.signum())
}

/// The samples of a flank's generator [`moved_corner`] brackets its root among.
const SAMPLES: usize = 64;

/// Where the flank `w`, moved by `d` along its outward normal (`sign` from its natural
/// normal), meets the cylinder of radius `radius` about its axis, at height `level` along the
/// axis from the flank's screw origin (module docs, "Against the pin"); `None` where its
/// generator crosses that radius other than once among 64 samples of `v` over `vs`.
fn moved_corner(w: &Flank<'_>, d: f64, vs: (f64, f64), radius: f64, level: f64) -> Option<Point3> {
    let u0 = w.surface.domain().working(
        scx_num::domain::Clamp::Sample,
        scx_num::domain::Clamp::Sample,
    );
    let u0 = u0.x_min();
    let k = w.axis;
    let moved = |v: f64| -> Option<Point3> {
        let uv = Point2::new(u0, v);
        let n = w.surface.normal(uv, [Approach::Above; 2])?.as_vec();
        Some(w.surface.point(uv) + n * d)
    };
    let gap = |v: f64| -> Option<f64> {
        let from = moved(v)? - w.origin;
        Some((from - k * from.dot(k)).length() - radius)
    };
    let at = |i: usize| vs.0 + (vs.1 - vs.0) * (i as f64) / (SAMPLES as f64);
    let mut bracket = None;
    let mut last = gap(at(0))?;
    for i in 1..=SAMPLES {
        let g = gap(at(i))?;
        if (last < 0.0) != (g < 0.0) {
            if bracket.is_some() {
                return None;
            }
            bracket = Some((at(i - 1), at(i), last < 0.0));
        }
        last = g;
    }
    let (mut a, mut b, below) = bracket?;
    for _ in 0..80 {
        let m = 0.5 * (a + b);
        if (gap(m)? < 0.0) == below {
            a = m;
        } else {
            b = m;
        }
    }
    let c = moved(0.5 * (a + b))?;
    // the screw through `c` turned to `level`: lift `pitch / 2 pi` per radian
    let lambda = w.pitch / core::f64::consts::TAU;
    if lambda == 0.0 {
        return None;
    }
    let from = c - w.origin;
    let theta = (level - from.dot(k)) / lambda;
    let along = k * from.dot(k);
    let radial = from - along;
    let (s, co) = scx_num::fmath::sin_cos(theta);
    let turned = radial * co + k.cross(radial) * s;
    Some(w.origin + turned + k * level)
}

/// Whether `s` is a cylinder about the axis of `t` (a land of the round at any radius: the
/// pin's `LandSection` takes the section wherever the land cuts the round).
fn coaxial(t: &Tube, s: &Surface, tol: f64) -> bool {
    let Surface::Cylinder(c) = s else {
        return false;
    };
    let f = c.frame();
    let off = f.origin() - t.centre;
    let off_axis = off - t.axis * off.dot(t.axis);
    f.z().as_vec().cross(t.axis).length() * t.major <= tol && off_axis.length() <= tol
}

/// The `v` range of a face's pcurves, widened by a tenth each way.
fn v_range(body: &Brep, f: FaceId) -> Option<(f64, f64)> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for u in body.face(f)?.uses() {
        if let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() {
            let e = curve.extent_over(interval.min(), interval.max(), 0.0)?;
            lo = lo.min(e.y_min());
            hi = hi.max(e.y_max());
        }
    }
    let w = 0.1 * (hi - lo);
    (lo < hi).then_some((lo - w, hi + w))
}

/// Whether the screw's end crosses the meridian of the seam `seam` of the round `round`
/// (torus `t`) at its end `at` (module docs, "The trigger"; the pin's `inner_rail_crosses`).
fn crosses(
    body: &Brep,
    asked: &BTreeMap<FaceId, f64>,
    (round, t, d): (FaceId, &Tube, f64),
    seam: EdgeId,
    at: VertexId,
) -> Option<bool> {
    let tol = body.resolution().zone().mm();
    let faces = faces_at(body, at);
    let &[a, c] = faces.as_slice() else {
        return Some(false);
    };
    let land = if a == round {
        c
    } else if c == round {
        a
    } else {
        return Some(false);
    };
    let land_face = body.face(land)?;
    if !coaxial(t, land_face.surface(), tol) {
        return Some(false);
    }
    if asked.get(&land) != Some(&d) {
        return Some(false);
    }
    let point = body.vertex(at)?.point();
    let axis = t.axis;
    let from = point - t.centre;
    let side = from.dot(axis);
    let radial = from - axis * side;
    if side.abs() <= tol || radial.length() <= tol {
        return Some(false);
    }
    let radial = radial.normalized()?.as_vec();
    let across = axis.cross(radial);
    // the seam lies in the meridian plane through `at`
    let controls = control_points(body, seam)?;
    if !controls
        .iter()
        .all(|p| (*p - t.centre).dot(across).abs() <= tol / 8.0)
    {
        return Some(false);
    }
    // the moved round's level on the moved land (the pin's `LandSection::on_round`)
    let round_face = body.face(round)?;
    let s_round = outward_sign(round_face) * away(round_face.surface(), t.centre, axis, t.major)?;
    let s_land = outward_sign(land_face) * away(land_face.surface(), t.centre, axis, 0.0)?;
    let Surface::Cylinder(cyl) = land_face.surface() else {
        return Some(false);
    };
    let land_radius = cyl.radius().mm() + s_land * d;
    let minor = t.minor + s_round * d;
    let dr = land_radius - t.major;
    let z2 = minor * minor - dr * dr;
    if z2.is_nan() || z2 <= 0.0 || z2.sqrt() <= tol {
        return Some(false);
    }
    let height = z2.sqrt() * side.signum();
    let level_point = t.centre + axis * height;
    for e in body.vertex(at)?.edges() {
        let mut fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fins.sort_unstable();
        let mut want = vec![round, land];
        want.sort_unstable();
        if fins != want {
            continue;
        }
        let [e0, e1] = e.ends();
        let other = if e0 == at { e1 } else { e0 };
        let corner = faces_at(body, other);
        if corner.len() != 3 {
            continue;
        }
        let Some((wall, (surface, origin, k, pitch))) = corner
            .iter()
            .filter(|f| asked.get(f) == Some(&d))
            .find_map(|&f| Some((f, screw_of(body.face(f)?.surface())?)))
        else {
            continue;
        };
        if k.cross(axis).length() * t.major > tol || pitch == 0.0 {
            continue;
        }
        let wall_face = body.face(wall)?;
        let flank = Flank {
            surface: &surface,
            origin,
            axis: k,
            pitch,
        };
        let level = (level_point - origin).dot(k);
        let Some(vs) = v_range(body, wall) else {
            continue;
        };
        let Some(target) =
            moved_corner(&flank, outward_sign(wall_face) * d, vs, land_radius, level)
        else {
            continue;
        };
        let old_point = body.vertex(other)?.point();
        let old = old_point - t.centre;
        let new = target - level_point;
        if (target - old_point).dot(axis).abs() >= pitch.abs() * 0.5 {
            continue;
        }
        let (before, after) = (old.dot(across), new.dot(across));
        if old.dot(radial) <= tol
            || new.dot(radial) <= tol
            || !reaches_meridian(before, after, tol / 8.0, tol)
        {
            continue;
        }
        // only the old short arc can vanish at this meridian
        let Some(points) = control_points(body, e.id()) else {
            continue;
        };
        if !points.is_empty()
            && points.iter().all(|p| {
                let from = *p - t.centre;
                let s = from.dot(across);
                from.dot(radial) > tol && (before > tol && s >= -tol || before < -tol && s <= tol)
            })
        {
            return Some(true);
        }
    }
    Some(false)
}

/// The round to turn before the offset (module docs, "The trigger"); `None` where there is
/// none.
pub(crate) fn crossed(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Turn> {
    let asked: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let tol = body.resolution().zone().mm();
    let axis = asked.keys().find_map(|&f| {
        let (_, _, k, _) = screw_of(body.face(f)?.surface())?;
        Some(k)
    })?;
    for (&f, &d) in &asked {
        let face = body.face(f)?;
        if d == 0.0 || !matches!(face.surface(), Surface::Nurbs(_)) {
            continue;
        }
        let Some(t) = tube(face.surface(), tol) else {
            continue;
        };
        if axis.cross(t.axis).length() * t.major > tol || closed_spline(face.surface()).is_none() {
            continue;
        }
        let seams: Vec<EdgeId> = face
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| e.fins().all(|n| n.face == f) && e.fins().len() == 2)
            .map(scx_brep::Edge::id)
            .collect();
        for seam in seams {
            let [s, e] = body.edge(seam)?.ends();
            if s == e {
                continue;
            }
            for at in [s, e] {
                if crosses(body, &asked, (f, &t, d), seam, at) != Some(true) {
                    continue;
                }
                let Some((members, _)) = terminal_round(body, f, t, tol) else {
                    continue;
                };
                if can_turn(body, &members, &asked, &t, at) {
                    return Some(Turn { rounds: members });
                }
            }
        }
    }
    None
}

/// The pin's `can_turn_group`: every face of the round asked and closed, and none with a
/// vertex on the meridian opposite `at`.
fn can_turn(
    body: &Brep,
    members: &[FaceId],
    asked: &BTreeMap<FaceId, f64>,
    t: &Tube,
    at: VertexId,
) -> bool {
    let tol = body.resolution().zone().mm();
    let Some(p) = body.vertex(at).map(scx_brep::Vertex::point) else {
        return false;
    };
    let from = p - t.centre;
    let Some(radial) = (from - t.axis * from.dot(t.axis)).normalized() else {
        return false;
    };
    let radial = radial.as_vec();
    let normal = t.axis.cross(radial);
    members.iter().all(|&f| {
        let Some(face) = body.face(f) else {
            return false;
        };
        asked.contains_key(&f)
            && closed_spline(face.surface()).is_some()
            && face.uses().all(|u| {
                u.edge().ends().iter().all(|&v| {
                    body.vertex(v).is_none_or(|x| {
                        let from = x.point() - t.centre;
                        !(from.dot(radial) < 0.0 && from.dot(normal).abs() <= tol)
                    })
                })
            })
    })
}

/// `body` with the faces of `turn` turned half a period (module docs, "The turn"), as a step
/// the offset follows; `None` where a turn is refused.
pub(crate) fn turned(body: &Brep, turn: &Turn, cx: &Cx<'_>) -> Option<Done<Offset>> {
    let mut draft = body.edit();
    let room = SeamRoom::Turn {
        by: 0.5,
        gap: Gap::WHOLE,
    };
    for &f in &turn.rounds {
        turn_seam(&mut draft, f, &room, cx.doc).ok()?;
    }
    let (made, changes) = draft.finish(cx.doc).ok()?;
    Some(Done::new(made, changes, Report::empty(0)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn moving_to_or_across_a_seam_is_symmetric_and_requires_a_resolved_source_side() {
        let t = 1e-5;
        let err = t / 4.0;
        for sign in [-1.0, 1.0] {
            let from = sign * 0.1;
            assert!(reaches_meridian(from, -sign * 0.02, err, t));
            assert!(reaches_meridian(from, 0.0, err, t));
            assert!(!reaches_meridian(from, sign * 0.02, err, t));
            assert!(!reaches_meridian(from, sign * t, err, t));
            assert!(!reaches_meridian(sign * t, 0.0, err, t));
        }
    }

    /// The pin's `only_a_complete_revolution_can_be_recharted_in_either_uv_order`: a round
    /// is turned only where its net is a whole turn about the axis; half a turn reads as the
    /// same tube but proves no period to turn in. Not carried: the pin's turn short by one
    /// rounding step (a net closes here to the rounding scale, `NurbsSurface::with_period`,
    /// so that one closes), and its swapped-uv half (a net closed in `v` is never a seam here).
    #[test]
    fn only_a_complete_revolution_can_be_turned() {
        use scx_num::extent2d::Extent2d;
        use scx_num::frame::{Frame, Sense};
        use scx_surface::Torus;

        // the torus's uv are turns
        let torus = Torus::new(
            Frame::WORLD,
            Length::from_mm(5.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        for (arc, full) in [(0.5, false), (0.75, false), (1.0, true)] {
            let over = Extent2d::from_bounds(0.0, 0.0, arc, 0.25).unwrap();
            let s = Surface::Nurbs(torus.to_nurbs(&over).unwrap().with_periods().into());
            let t = tube(&s, 1e-9).unwrap();
            assert!((t.major - 5.0).abs() <= 1e-12 && (t.minor - 2.0).abs() <= 1e-12);
            assert_eq!(closed_spline(&s).is_some(), full, "arc {arc}");
        }
    }
}
