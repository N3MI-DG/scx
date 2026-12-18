// Written for solidcorex. Apache-2.0.
//! [`tangent_sampled`]: whether the two faces across an edge meet within an angle, read at
//! stations along it: the Sample arm of the smooth test an edge pick makes
//! ([`Owed::TangentSampled`], row PF5574), for an edge [`tangent_all_along`] cannot prove because
//! a face of it has neither a closed-form normal field nor a NURBS net to read through its use (a
//! draft wall, a sweep, an offset).
//!
//! **The pin's rule** (SolidCraft's `smooth_edges::join` in its solidcore kernel, the test behind
//! the seams and smooth joins `blend_smlib::resolve` passes over). Each face's normal is taken on
//! its own surface at its use's pcurve point, at the middles of [`STATIONS`] equal spans of the
//! edge's parameter and at its two ends, face b's turned where both uses run the same way along
//! the edge. The edge is tangent when every station's normals are within the angle. An end where
//! a normal is undefined or does not evaluate says nothing; a middle where a normal is undefined
//! (a pole) says nothing, and one that does not evaluate leaves the edge unknown, as does an edge
//! no station measured.
//!
//! This is sampling, not a proof: a crease that opens only between stations reads tangent. Owed:
//! a whole-edge enclosure of the normals of a procedural face along its use (the proof
//! [`tangent_all_along`] makes for analytic and NURBS faces).
//!
//! [`Owed::TangentSampled`]: scx_num::cert::Owed::TangentSampled
//! [`tangent_all_along`]: crate::tangent_all_along

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Fin, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::along::Field;
use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::net_use::NetUse;

/// Stations along an edge: the middles of this many equal parameter spans, then its two ends
/// (the pin's `smooth_edges::STATIONS`).
pub const STATIONS: usize = 8;

/// Whether [`tangent_all_along`](crate::tangent_all_along) can read both faces of `edge`: each
/// has a closed-form normal field or a NURBS net (read through its use's pcurve). `false` for
/// an edge the body does not have, a collapsed one, or one without two faces: those the proof
/// refuses itself.
#[must_use]
pub fn proof_reads(body: &Brep, edge: EdgeId) -> bool {
    let Some(e) = body.edge(edge) else {
        return true;
    };
    if e.fins().len() != 2 {
        return true;
    }
    e.fins().all(|fin| {
        body.face(fin.face).is_none_or(|f| {
            let s = f.surface();
            Field::of(s).is_some() || NetUse::net_of(s).is_some()
        })
    })
}

/// Whether the oriented normals of the two faces across `edge` make an angle of at most
/// `max_angle` (radians) at every station (the module docs): `Some(true)` tangent,
/// `Some(false)` not, `None` unknown. A sample, owed
/// [`Owed::TangentSampled`](scx_num::cert::Owed::TangentSampled).
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, an edge with fewer than two
/// faces ([`OneSided`](BodyqRefusal::OneSided)), or an angle not finite, negative or not below
/// pi ([`Tolerance`](BodyqRefusal::Tolerance)); Unsupported for more than two faces
/// ([`NonManifold`](BodyqUnsupported::NonManifold)). Two units of `budget` for each station;
/// exhausted or cancelled by `budget` and `stop`.
pub fn tangent_sampled(
    body: &Brep,
    edge: EdgeId,
    max_angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BodyqError> {
    if !(0.0..core::f64::consts::PI).contains(&max_angle) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let fins: Vec<Fin> = e.fins().collect();
    let [fa, fb] = match fins.as_slice() {
        [a, b] => [*a, *b],
        [] | [_] => return Err(BodyqError::Refused(BodyqRefusal::OneSided { edge })),
        _ => {
            return Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                at: Entity::Edge(edge),
            }));
        }
    };
    // Each side: its surface, its use's pcurve, the sign of its use along the edge and the
    // sign its natural normal is turned by (face b's where both uses run the same way).
    let turn = if fa.sense == fb.sense { -1.0 } else { 1.0 };
    let side = |fin: Fin, k: f64| {
        let surface = body.face(fin.face)?.surface();
        let pcurve = e
            .uses()
            .find(|u| u.fin() == fin)
            .and_then(|u| match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some(curve),
                UseGeom::Point(_) => None,
            })?;
        Some((surface, pcurve, fin.sense.sign(), k))
    };
    let (Some(a), Some(b)) = (side(fa, 1.0), side(fb, turn)) else {
        return Ok(None);
    };
    let (t0, t1) = (interval.min(), interval.max());
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return Ok(None);
    }
    let middles =
        (0..STATIONS).map(|k| (t0 + (t1 - t0) * (k as f64 + 0.5) / STATIONS as f64, false));
    let (mut measured, mut tangent) = (false, true);
    for (t, end) in middles.chain([(t0, true), (t1, true)]) {
        stop.check()?;
        budget.charge(2)?;
        let (na, nb) = match (normal_at(a, t), normal_at(b, t)) {
            (Some(Read::Normal(na)), Some(Read::Normal(nb))) => (na, nb),
            // a pole or an apex says nothing; so does an end that does not evaluate
            (Some(_), Some(_)) => continue,
            _ if end => continue,
            _ => return Ok(None),
        };
        let angle = scx_num::fmath::atan2(na.cross(nb).length(), na.dot(nb));
        if !angle.is_finite() {
            return Ok(None);
        }
        measured = true;
        tangent &= angle <= max_angle;
    }
    Ok(measured.then_some(tangent))
}

/// What a side reads at a station.
enum Read {
    /// Its oriented unit normal.
    Normal(scx_num::vector3d::Vec3),
    /// No normal there (a pole, an apex).
    Undefined,
}

/// A side's oriented unit normal at the edge's parameter `t`: [`Read::Undefined`] where the
/// surface has no normal there, `None` where its pcurve point does not evaluate. The surface is read on
/// the side of any knot line its use runs along that lies left of the use's direction, the
/// face's side (as [`NetUse`] reads it).
fn normal_at(
    (surface, pcurve, sense, k): (&Surface, &scx_curve::Curve2, f64, f64),
    t: f64,
) -> Option<Read> {
    let j = pcurve.jet_over::<f64, 1>(t, Approach::Above);
    let uv: Point2 = j.point;
    let [d] = j.d;
    if !(uv.x.is_finite() && uv.y.is_finite() && d.x.is_finite() && d.y.is_finite()) {
        return None;
    }
    let pick = |x: f64| {
        if x < 0.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let side = [pick(-sense * d.y), pick(sense * d.x)];
    Some(
        surface
            .normal(uv, side)
            .map_or(Read::Undefined, |n| Read::Normal(n.as_vec() * k)),
    )
}
