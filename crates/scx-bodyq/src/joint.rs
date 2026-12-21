// Written for solidcorex. Apache-2.0.
//! At a vertex where edges meet (research 74 §34, BW11): the direction an edge leaves it
//! in ([`leaving`]), how far one edge turns from running straight on into another there
//! ([`turn_at`]), whether an edge is convex there ([`convex_at`], or at its middle,
//! [`convex_mid`]), and the angle between two
//! planar directions where two curves of a path meet ([`joint_turn`]).
//!
//! | pin (`query::edge_turn`) | here |
//! |---|---|
//! | `leaving`, `leaving_derivative`: `Option<Vec3>` | [`leaving`]: [`Leaving`], the cases named |
//! | `turn_at`: `Option<f64>` | [`turn_at`]: [`Turn`] |
//! | `past_corner` (#31078): `PastCorner` | [`past_corner`]: [`PastCorner`], the face's side read from its use (no binormal evaluation) |
//! | `convex_at`: `Option<bool>`, `None` for tangent faces, undecided and no material alike | [`convex_at`]: [`Convexity`], each case its own |
//! | `joint_turn`: a refusal by `Vec2::angle_between`'s absolute zero | [`joint_turn`]: a direction of no length is [`NoDirection`](BodyqRefusal::NoDirection) at any scale |
//! | `turn_to_parallel` | BW9's measure map |
//! | `directions_aligned` (#22977) | `Vec3::dot` against the caller's cosine: no function of its own |
//! | `frame_z_deviation` (#22977): `(mm, degrees)` from column-major arrays | [`frame_moved`]: [`FrameMoved`] from two [`Affine`]s, radians |
//! | `rigid_pose_delta` (#22977): `(mm, degrees)` | [`pose_moved`]: [`FrameMoved`], radians |
//!
//! **Direction and turn** are evaluations, not proofs: the curve's first derivative on the
//! side of the vertex, so a NURBS curve kinked at a knot reads its own end, and the angle is
//! `atan2(|a x b|, a . b)`, good to rounding over the whole range (no `acos` near 0 or pi).
//!
//! **Convexity** is a proof. Each face's normal into the material is enclosed by the
//! closed-form normal field of `tangent_all_along` (BW4), the edge's direction by the curve's
//! jet over the end parameter, and the answer comes only when the sign of the enclosure is
//! the same on both faces' reading; faces within the caller's smooth angle of each other have
//! no convexity ([`Convexity::Tangent`]).

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use scx_num::math::Affine;

use crate::along::Field;
use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use scx_brep::Entity;

/// The angle in radians, in `[0, pi]`, between the planar directions `before` (the first
/// curve's end tangent) and `after` (the next curve's start tangent): 0 where a path runs
/// straight on, pi where it doubles back. The directions need not be unit.
///
/// # Errors
///
/// Refused: [`NotFinite`](BodyqRefusal::NotFinite) for a coordinate that is not, and
/// [`NoDirection`](BodyqRefusal::NoDirection) for a direction of no length, however small
/// its coordinates.
pub fn joint_turn(before: [f64; 2], after: [f64; 2]) -> Result<f64, BodyqError> {
    let scaled = |d: [f64; 2]| -> Result<[f64; 2], BodyqError> {
        if !d.iter().all(|c| c.is_finite()) {
            return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
        }
        let big = d[0].abs().max(d[1].abs());
        if big == 0.0 {
            return Err(BodyqError::Refused(BodyqRefusal::NoDirection));
        }
        Ok([d[0] / big, d[1] / big])
    };
    let (a, b) = (scaled(before)?, scaled(after)?);
    let cross = a[0] * b[1] - a[1] * b[0];
    let dot = a[0] * b[0] + a[1] * b[1];
    Ok(fmath::atan2(cross.abs(), dot))
}

/// How far a frame or a placement moved between two maps (the pin's #22977, which reports a
/// joint's frame or an occurrence's pose that a relink moved).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrameMoved {
    /// How far the origin moved: the length of the difference of the translations.
    pub shift: f64,
    /// The angle in radians, in `[0, pi]`, it turned through.
    pub turn: f64,
}

/// How far the frame `before` places moved to `after`'s: its origin's shift and the angle
/// between the two Z axes, `atan2(|a x b|, a . b)`. Neither map need be rigid; the angle reads
/// the Z axes' directions whatever their lengths (0 where either has none).
#[must_use]
pub fn frame_moved(before: &Affine, after: &Affine) -> FrameMoved {
    let (b, a) = (before.z_axis(), after.z_axis());
    FrameMoved {
        shift: (after.translation_part() - before.translation_part()).length(),
        turn: fmath::atan2(b.cross(a).length(), b.dot(a)),
    }
}

/// How far the rigid map `b` is from `a`: the shift of their translations and the angle of
/// the rotation taking `b`'s axes onto `a`'s, from `R = A Bᵀ`: `sin` from its antisymmetric
/// part (`|R - Rᵀ| / 2`) and `cos` from its trace (`(tr R - 1) / 2`), both doubled, so the
/// angle is good to rounding over `[0, pi]`.
#[must_use]
pub fn pose_moved(a: &Affine, b: &Affine) -> FrameMoved {
    let [ax, ay, az] = [a.x_axis(), a.y_axis(), a.z_axis()];
    let [bx, by, bz] = [b.x_axis(), b.y_axis(), b.z_axis()];
    let sin2 = Vec3::new(
        ay.dot(bz) - az.dot(by),
        az.dot(bx) - ax.dot(bz),
        ax.dot(by) - ay.dot(bx),
    )
    .length();
    let cos2 = ax.dot(bx) + ay.dot(by) + az.dot(bz) - 1.0;
    FrameMoved {
        shift: (a.translation_part() - b.translation_part()).length(),
        turn: fmath::atan2(sin2, cos2),
    }
}

/// Why an edge has no direction at its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Missing {
    /// Both ends are the vertex: which end is meant is not said.
    Closed,
    /// The edge is collapsed to a point.
    Collapsed,
    /// The curve's tangent there has no length.
    Stationary,
}

/// The direction an edge leaves a vertex in.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Leaving {
    /// The curve's unit tangent from inside the edge, turned to point away from the vertex.
    Direction(Vec3),
    /// There is none.
    Missing(Missing),
}

/// An edge's end at a vertex: the curve, the end's parameter, and whether it is the start.
struct EndAt<'a> {
    curve: &'a Curve,
    t: f64,
    at_start: bool,
}

/// The end `vertex` is of `edge`; what is not one is `Err(Ok(why))` where the edge has no
/// direction there, `Err(Err(_))` where the request is refused.
fn end_of(
    body: &Brep,
    edge: EdgeId,
    vertex: VertexId,
) -> Result<EndAt<'_>, Result<Missing, BodyqError>> {
    let e = body
        .edge(edge)
        .ok_or(Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        })))?;
    let ends = e.ends();
    if !ends.contains(&vertex) {
        return Err(Err(BodyqError::Refused(BodyqRefusal::NotAnEnd {
            edge,
            vertex,
        })));
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(Ok(Missing::Collapsed));
    };
    if ends[0] == ends[1] {
        return Err(Ok(Missing::Closed));
    }
    let at_start = ends[0] == vertex;
    let t = if at_start {
        interval.min()
    } else {
        interval.max()
    };
    Ok(EndAt { curve, t, at_start })
}

/// The unit direction edge `edge` leaves its end `vertex` in: its curve's tangent there from
/// inside the edge (the span above the start, below the end), turned to point away from
/// `vertex`.
///
/// # Errors
///
/// Refused for an edge the body does not have or a vertex that is not an end of it.
pub fn leaving(body: &Brep, edge: EdgeId, vertex: VertexId) -> Result<Leaving, BodyqError> {
    let EndAt { curve, t, at_start } = match end_of(body, edge, vertex) {
        Ok(x) => x,
        Err(Ok(why)) => return Ok(Leaving::Missing(why)),
        Err(Err(e)) => return Err(e),
    };
    let side = if at_start {
        Approach::Above
    } else {
        Approach::Below
    };
    let [d] = curve.jet::<1>(t, side).d;
    let d = if at_start { d } else { -d };
    Ok(match d.length_and_unit() {
        Some((_, u)) => Leaving::Direction(u.as_vec()),
        None => Leaving::Missing(Missing::Stationary),
    })
}

/// How far two edges turn at a shared vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Turn {
    /// The angle in radians, in `[0, pi]`, between the direction `e` arrives at the vertex in
    /// and the one `f` leaves it in: 0 where `f` continues `e` tangentially.
    Angle(f64),
    /// `edge`, the first of the two without a direction, has none there.
    Undefined {
        /// The edge.
        edge: EdgeId,
        /// Why.
        why: Missing,
    },
}

/// How far edge `f` turns at their shared end `vertex` from running straight on from edge `e`.
///
/// # Errors
///
/// As [`leaving`], for either edge.
pub fn turn_at(body: &Brep, e: EdgeId, f: EdgeId, vertex: VertexId) -> Result<Turn, BodyqError> {
    let mut dirs = [Vec3::ZERO; 2];
    for (slot, edge) in dirs.iter_mut().zip([e, f]) {
        match leaving(body, edge, vertex)? {
            Leaving::Direction(d) => *slot = d,
            Leaving::Missing(why) => return Ok(Turn::Undefined { edge, why }),
        }
    }
    Ok(Turn::Angle(turn_between(dirs[0], dirs[1])))
}

/// The angle in `[0, pi]` between the direction an edge leaving a vertex along `e` arrives
/// there in (`-e`) and `f`.
fn turn_between(e: Vec3, f: Vec3) -> f64 {
    let arrives = -e;
    fmath::atan2(arrives.cross(f).length(), arrives.dot(f))
}

/// The unit directions edge `edge` leaves its end `vertex` in: one for an edge with two ends
/// ([`leaving`]), two for a closed edge (from its start along the curve, and from its end back
/// along it: it leaves its one vertex both ways), none where it has no direction there.
fn senses(body: &Brep, edge: EdgeId, vertex: VertexId) -> Result<Vec<Vec3>, BodyqError> {
    match leaving(body, edge, vertex)? {
        Leaving::Direction(d) => return Ok(vec![d]),
        Leaving::Missing(Missing::Closed) => {}
        Leaving::Missing(_) => return Ok(Vec::new()),
    }
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(edge).map(scx_brep::Edge::shape)
    else {
        return Ok(Vec::new());
    };
    let mut out = Vec::with_capacity(2);
    for (t, side, sign) in [
        (interval.min(), Approach::Above, 1.0),
        (interval.max(), Approach::Below, -1.0),
    ] {
        let [d] = curve.jet::<1>(t, side).d;
        if let Some((_, u)) = (d * sign).length_and_unit() {
            out.push(u.as_vec());
        }
    }
    Ok(out)
}

/// The least turn from running straight on from edge `e` into edge `f` at their shared end
/// `vertex`, over the senses each leaves it in: [`turn_at`] for two edges with two ends each;
/// a closed edge arrives at and leaves its one vertex both ways, so each of its two senses is
/// tried (row PF2209: a closed edge through the vertex continues an edge there as the two
/// edges it would be split into there do). `None` where either has no direction there.
///
/// # Errors
///
/// As [`leaving`], for either edge.
pub(crate) fn least_turn_at(
    body: &Brep,
    e: EdgeId,
    f: EdgeId,
    vertex: VertexId,
) -> Result<Option<f64>, BodyqError> {
    let (es, fs) = (senses(body, e, vertex)?, senses(body, f, vertex)?);
    Ok(es
        .iter()
        .flat_map(|&a| fs.iter().map(move |&b| turn_between(a, b)))
        .min_by(f64::total_cmp))
}

/// Whether an edge is convex at an end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Convexity {
    /// The faces meet at less than 180 degrees inside the material, proved.
    Convex,
    /// The faces meet at more than 180 degrees inside the material, proved.
    Concave,
    /// The faces' normals into the material are proved within the smooth angle of each
    /// other: tangent faces have no convexity.
    Tangent,
    /// The faces part by more than the smooth angle (or may), but the side is not proved:
    /// the enclosures hold both signs.
    Undecided,
    /// A face of the edge does not bound material on exactly one side (both sides solid, or
    /// neither): a sheet or a face inside a solid has no inside corner.
    NoMaterial {
        /// The face.
        face: FaceId,
    },
    /// The edge's end is not told from its other (both are the vertex), or it is collapsed.
    NoEnd(Missing),
}

/// A face at the edge's end: its unit normal into the material and the direction from the
/// edge into the face, enclosed.
type Reading = (Vec3<Ivl>, Vec3<Ivl>);

/// The tangent of `a`, enclosed (the library's `tan` is within a few ulps).
fn tan_ivl(a: f64) -> Ivl {
    let t = fmath::tan(a);
    let mut k = Ivl::outward_ulp(t, t);
    for _ in 0..3 {
        k = Ivl::outward_ulp(k.lo, k.hi);
    }
    k
}

fn neg(v: Vec3<Ivl>) -> Vec3<Ivl> {
    let z = Ivl::from(0.0);
    Vec3::new(z - v.x, z - v.y, z - v.z)
}

/// Whether edge `edge` is convex at its end `vertex`: the faces on its two sides meet at less
/// than 180 degrees inside the material there.
///
/// The side is `w_b . m_a`, with `m_a` face a's unit normal into the material and `w_b` the
/// direction from the edge into face b square to it (face b's natural normal crossed with the
/// edge's direction, turned by its use's sense: a face lies to the left of its loop). Positive
/// is convex. Both readings (`w_b . m_a` and `w_a . m_b`) are enclosed and must not disagree.
///
/// `smooth` (radians, in `(0, pi / 2)`) is the caller's angle below which two faces are
/// tangent: its normals into the material within it have no convexity.
///
/// # Errors
///
/// Refused for an edge the body does not have, a vertex that is not an end of it, a smooth
/// angle out of range ([`Tolerance`](BodyqRefusal::Tolerance)), an edge with fewer than two
/// faces. Unsupported for more than two faces, or a face with neither a closed-form field nor
/// a NURBS form read through its use's pcurve (a NURBS face or a blend is read there, as the
/// pin's `face_use_normal`).
pub fn convex_at(
    body: &Brep,
    edge: EdgeId,
    vertex: VertexId,
    smooth: f64,
) -> Result<Convexity, BodyqError> {
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let EndAt { curve, t, at_start } = match end_of(body, edge, vertex) {
        Ok(x) => x,
        Err(Ok(why)) => return Ok(Convexity::NoEnd(why)),
        Err(Err(e)) => return Err(e),
    };
    let side = if at_start {
        Approach::Above
    } else {
        Approach::Below
    };
    convex_on(body, edge, curve, t, side, smooth)
}

/// Whether edge `edge` is convex at the middle of its interval: [`convex_at`]'s reading
/// there, for an edge with no end to name (a closed circle) or a caller that wants one
/// answer along a line or circle between analytic faces, whose convexity does not change
/// along it.
///
/// # Errors
///
/// As [`convex_at`], less the vertex: a collapsed edge is
/// [`Convexity::NoEnd`]`(`[`Missing::Collapsed`]`)`.
pub fn convex_mid(body: &Brep, edge: EdgeId, smooth: f64) -> Result<Convexity, BodyqError> {
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Convexity::NoEnd(Missing::Collapsed));
    };
    let t = 0.5 * (interval.min() + interval.max());
    convex_on(body, edge, curve, t, Approach::Above, smooth)
}

/// Whether edge `edge` is convex at parameter `t` of its curve: [`convex_at`]'s reading
/// there (the pin's `is_concave_edge_at`, read where a rail crosses the edge). `t` is
/// clamped into the edge's interval.
///
/// # Errors
///
/// As [`convex_mid`].
pub fn convex_at_param(
    body: &Brep,
    edge: EdgeId,
    t: f64,
    smooth: f64,
) -> Result<Convexity, BodyqError> {
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Convexity::NoEnd(Missing::Collapsed));
    };
    let t = t.clamp(interval.min(), interval.max());
    convex_on(body, edge, curve, t, Approach::Above, smooth)
}

/// How [`radial_sector`] reads an edge at a face's use: the pin's `is_convex_radial_sector`,
/// its failures named. Each sample answers one of these; the read is the first
/// [`Concave`](RadialSector::Concave), else the first [`Unresolved`](RadialSector::Unresolved),
/// else the first [`NoValue`](RadialSector::NoValue), else
/// [`Convex`](RadialSector::Convex).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RadialSector {
    /// No sample concave beyond the caller's angle (the pin's `true`).
    Convex,
    /// Concave beyond the caller's angle at the sample at curve parameter `at`: each face's
    /// normal out of the material leans past `sin(angle)` towards the other face (the pin's
    /// `false`).
    Concave {
        /// The sample's curve parameter.
        at: f64,
    },
    /// The face's use has no radial partner: the edge bounds that face alone (the pin's
    /// error, "edge use without radial").
    NoPartner,
    /// A face's normal or binormal has no value at the sample at curve parameter `at` (the
    /// pin's failing `evaluate_binormal_step_off`): the normal is not enclosed there, or the
    /// binormal's enclosure holds zero length.
    NoValue {
        /// The sample's curve parameter.
        at: f64,
    },
    /// `face`, the moved face or its partner, does not bound material on exactly one side,
    /// so its use outside the material is not told (the pin's `outer_faceuse` picks one by
    /// the regions, which scx does not read here).
    NoMaterial {
        /// The face.
        face: FaceId,
    },
    /// At the sample at curve parameter `at` the enclosures of the two dot products hold
    /// `sin(angle)`: neither concave nor convex is proved there.
    Unresolved {
        /// The sample's curve parameter.
        at: f64,
    },
}

/// The pin's radial-sector read (`is_convex_radial_sector` with no step-off, as
/// `offset_faces::convex_on_moved` calls it): whether edge `edge` is concave beyond `angle`
/// (radians, in `(0, pi / 2)`) on `face`'s side, read at `samples` evenly spaced interior
/// points of its interval (`(i + 1) / (samples + 1)`).
///
/// `face`'s use of the edge is its first fin there; its partner is the next fin about the
/// edge across `face`'s side out of the material (the pin's outer face use and its `radial`),
/// so an edge of more than two faces is read too. At each sample, with `n` a face's normal
/// out of the material and `w` its binormal (the natural normal crossed with the edge's
/// direction turned by the use's sense: the direction from the edge into the face), the
/// sample is concave where `n_partner . w_face` and `n_face . w_partner` both pass
/// `sin(angle)` times their lengths. Both are enclosed: a sample whose enclosure holds the
/// limit is [`RadialSector::Unresolved`].
///
/// Every sample is read (each charges one unit to `budget` after polling `stop`) until one is
/// concave; see [`RadialSector`] for how they combine.
///
/// # Errors
///
/// Refused for an edge or face the body does not have, `face` not on the edge, or an angle
/// out of range ([`Tolerance`](BodyqRefusal::Tolerance)); the normal reading's errors (a face
/// with neither a closed-form field nor a NURBS form read through its use's pcurve);
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`].
pub fn radial_sector(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    samples: u32,
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RadialSector, BodyqError> {
    if !(angle > 0.0 && angle < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let fins: Vec<scx_brep::Fin> = e.fins().collect();
    let Some(i) = fins.iter().position(|f| f.face == face) else {
        return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }));
    };
    let n = fins.len();
    if n < 2 {
        return Ok(RadialSector::NoPartner);
    }
    // The side out of the material: +1 the front (the natural normal's), -1 the back.
    let outside = |f: FaceId| -> Result<Option<f64>, BodyqError> {
        let x = body
            .face(f)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(f),
            }))?;
        let (front, back) = (
            x.shell(FaceSide::Front).region().is_solid(),
            x.shell(FaceSide::Back).region().is_solid(),
        );
        Ok((front != back).then_some(if back { 1.0 } else { -1.0 }))
    };
    let Some(&own) = fins.get(i) else {
        return Ok(RadialSector::NoPartner);
    };
    let Some(s_own) = outside(face)? else {
        return Ok(RadialSector::NoMaterial { face });
    };
    // The fins run counter-clockwise about the edge's direction, and counter-clockwise from a
    // fin lies the side of its sense times its natural normal: the partner across the side
    // out of the material is the next fin where that side is the outside, else the one before.
    let j = if own.sense.sign() * s_own > 0.0 {
        (i + 1) % n
    } else {
        (i + n - 1) % n
    };
    let Some(&partner) = fins.get(j) else {
        return Ok(RadialSector::NoPartner);
    };
    let Some(s_partner) = outside(partner.face)? else {
        return Ok(RadialSector::NoMaterial { face: partner.face });
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(RadialSector::NoValue { at: 0.0 });
    };
    // The pin's `cos(pi (90 - tol) / 180)`, enclosed.
    let limit = {
        let s = fmath::cos(core::f64::consts::FRAC_PI_2 - angle);
        let mut k = Ivl::outward_ulp(s, s);
        for _ in 0..3 {
            k = Ivl::outward_ulp(k.lo, k.hi);
        }
        k
    };
    let (lo, len) = (interval.min(), interval.length());
    let mut unresolved = None;
    let mut no_value = None;
    for k in 1..=samples {
        stop.check()?;
        budget.charge(1)?;
        let t = lo + len * f64::from(k) / (f64::from(samples) + 1.0);
        let jet = curve.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
        let p = Vec3::new(jet.point.x, jet.point.y, jet.point.z);
        let tangent = jet.d[0];
        // A face's normal out of the material and its binormal, or `None` where either has
        // no value.
        let read = |fin: scx_brep::Fin, side: f64| -> Result<Option<Reading>, BodyqError> {
            let Some(natural) = natural_normal(body, edge, fin, p, tangent, t)? else {
                return Ok(None);
            };
            let run = if fin.sense == scx_num::frame::Sense::Forward {
                tangent
            } else {
                neg(tangent)
            };
            let w = natural.cross(run);
            let out = if side > 0.0 { natural } else { neg(natural) };
            Ok((out.norm().lo > 0.0 && w.norm().lo > 0.0).then_some((out, w)))
        };
        let (Some((n_a, w_a)), Some((n_b, w_b))) = (read(own, s_own)?, read(partner, s_partner)?)
        else {
            no_value.get_or_insert(t);
            continue;
        };
        // Whether `n . w` passes `sin(angle) |n| |w|`: proved past, proved not, or neither.
        let past = |n: Vec3<Ivl>, w: Vec3<Ivl>| -> Option<bool> {
            let (d, l) = (n.dot(w), limit * n.norm() * w.norm());
            if d.lo > l.hi {
                Some(true)
            } else if d.hi <= l.lo {
                Some(false)
            } else {
                None
            }
        };
        match (past(n_b, w_a), past(n_a, w_b)) {
            (Some(true), Some(true)) => return Ok(RadialSector::Concave { at: t }),
            (Some(false), _) | (_, Some(false)) => {}
            _ => {
                unresolved.get_or_insert(t);
            }
        }
    }
    Ok(match (unresolved, no_value) {
        (Some(at), _) => RadialSector::Unresolved { at },
        (None, Some(at)) => RadialSector::NoValue { at },
        (None, None) => RadialSector::Convex,
    })
}

/// The natural normal (not unit, not turned to the material) of `fin`'s face at the point
/// `p` of `edge` (its curve's direction `tangent` there, at parameter `t`), enclosed: the
/// closed-form field's foot, or for a face with no closed-form field (a NURBS face, a blend)
/// its use's reading, its NURBS form at the pcurve's point (the pin's `face_use_normal`).
/// `None` where it is not enclosed.
///
/// # Errors
///
/// Refused for a face the body does not have; those of the use's reading.
pub(crate) fn natural_normal(
    body: &Brep,
    edge: EdgeId,
    fin: scx_brep::Fin,
    p: Vec3<Ivl>,
    tangent: Vec3<Ivl>,
    t: f64,
) -> Result<Option<Vec3<Ivl>>, BodyqError> {
    let face = body
        .face(fin.face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(fin.face),
        }))?;
    Ok(match Field::of(face.surface()) {
        Some((field, sense)) => field.foot::<Ivl>(p).map(|f| f.n0 * Ivl::from(sense)),
        None => crate::along::Side::net(body, edge, fin, 1.0)?.normal_at(p, tangent, t),
    })
}

/// [`convex_at`]'s reading of `edge` at parameter `t` of its curve, the jet taken from
/// `side`.
fn convex_on(
    body: &Brep,
    edge: EdgeId,
    curve: &Curve,
    t: f64,
    side: Approach,
    smooth: f64,
) -> Result<Convexity, BodyqError> {
    let at = Entity::Edge(edge);
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity { entity: at }))?;
    let fins: Vec<_> = e.fins().collect();
    let [fa, fb] = match fins.as_slice() {
        [a, b] => [*a, *b],
        [] | [_] => return Err(BodyqError::Refused(BodyqRefusal::OneSided { edge })),
        _ => {
            return Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                at,
            }));
        }
    };
    let jet = curve.jet_over::<Ivl, 1>(Ivl::from(t), side);
    let p = Vec3::new(jet.point.x, jet.point.y, jet.point.z);
    let tangent = jet.d[0];

    // Per face: its unit normal into the material, and the direction from the edge into the
    // face. A face with no material side ends the answer.
    let reading = |fin: scx_brep::Fin| -> Result<Result<Reading, Convexity>, BodyqError> {
        let face = body
            .face(fin.face)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(fin.face),
            }))?;
        let (front, back) = (
            face.shell(FaceSide::Front).region().is_solid(),
            face.shell(FaceSide::Back).region().is_solid(),
        );
        if front == back {
            return Ok(Err(Convexity::NoMaterial { face: fin.face }));
        }
        let Some(natural) = natural_normal(body, edge, fin, p, tangent, t)? else {
            return Ok(Err(Convexity::Undecided));
        };
        let into = if front { natural } else { neg(natural) };
        let run = if fin.sense == scx_num::frame::Sense::Forward {
            tangent
        } else {
            neg(tangent)
        };
        Ok(Ok((into, natural.cross(run))))
    };
    let (m_a, w_a) = match reading(fa)? {
        Ok(x) => x,
        Err(c) => return Ok(c),
    };
    let (m_b, w_b) = match reading(fb)? {
        Ok(x) => x,
        Err(c) => return Ok(c),
    };

    // Within the smooth angle of each other: tangent, no convexity.
    let (c, d) = (m_a.cross(m_b).norm(), m_a.dot(m_b));
    let tan = tan_ivl(smooth);
    let parted = d.hi <= 0.0 || c.lo > (tan * Ivl::from(d.hi)).hi;
    let within = d.lo > 0.0 && c.hi < (tan * Ivl::from(d.lo)).lo;
    if within {
        return Ok(Convexity::Tangent);
    }
    if !parted {
        return Ok(Convexity::Undecided);
    }
    let (ab, ba) = (w_b.dot(m_a), w_a.dot(m_b));
    let verdict = |x: Ivl| {
        if x.lo > 0.0 {
            Some(true)
        } else if x.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    Ok(match (verdict(ab), verdict(ba)) {
        (Some(x), Some(y)) if x != y => Convexity::Undecided,
        (Some(true), _) | (_, Some(true)) => Convexity::Convex,
        (Some(false), _) | (_, Some(false)) => Convexity::Concave,
        (None, None) => Convexity::Undecided,
    })
}

/// Where an edge continued straight on past its end goes, against the faces round that end
/// ([`past_corner`]). Ordered from the best answer to the worst: a fan of faces answers with
/// its worst face's.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PastCorner {
    /// Out of every face round the vertex: each either turns a corner of less than a straight
    /// angle away from the edge's line or leaves the line's direction out of its tangent
    /// plane, both by more than the caller's angle.
    Leaves,
    /// Along an edge of a face round the vertex (the continuation within the caller's angle of
    /// it), or a corner the test can't read (a face with other than two edges at the vertex, a
    /// direction undefined there): neither out nor in is proved.
    Along,
    /// Into a face round the vertex: the continuation lies in its tangent plane and inside its
    /// corner there (a re-entrant corner, or a face the vertex lies on the side of), by more
    /// than the caller's angle.
    Enters,
}

/// Where edge `side` of face `face`, continued straight on past its end `vertex`, goes
/// against every other face round `vertex` ([`PastCorner`], the worst of them): the pin's
/// `query::edge_turn::past_corner` (SolidCraft #31078).
///
/// The continuation leaves `vertex` along `q`, the opposite of the direction `side` leaves it
/// in ([`leaving`], one-sided from inside the edge). A face `h` round the vertex whose unit
/// normal there is more than `straight` (radians, in `(0, pi / 2)`) from square to `q`
/// (`|q . n| > sin straight`) is left at once: the continuation crosses out of its tangent
/// plane. Otherwise `h`'s corner at the vertex is read from its two edges there, `a` and `c`:
/// in the frame of `a`'s one-sided leaving direction `t` and the direction into `h` square to
/// it (`N x u`, `u` the direction `h`'s use of `a` runs there, taken from inside the edge:
/// a face lies to the left of its uses about its surface's normal `N`), the corner spans the
/// angles from 0 to `c`'s angle `C` in `(0, 2 pi)`, and `q` at angle `Q` lies inside it when
/// `straight < Q < C - straight`, along an edge of it within `straight` of 0 or of `C`, else
/// outside. The directions are taken at the vertex only: this says where the continuation
/// starts out, not whether a curved face comes back across it further on. An evaluation, not
/// a proof, as [`leaving`] is.
///
/// # Errors
///
/// Refused for a `straight` angle out of range ([`Tolerance`](BodyqRefusal::Tolerance)), an
/// edge or face the body does not have, a `side` that does not bound `face`
/// ([`NotOnFace`](BodyqRefusal::NotOnFace)) and a vertex that is not an end of `side`
/// ([`NotAnEnd`](BodyqRefusal::NotAnEnd)).
pub fn past_corner(
    body: &Brep,
    side: EdgeId,
    face: FaceId,
    vertex: VertexId,
    straight: f64,
) -> Result<PastCorner, BodyqError> {
    if !(straight > 0.0 && straight < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(side)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(side),
        }))?;
    if body.face(face).is_none() {
        return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }));
    }
    if !e.fins().any(|f| f.face == face) {
        return Err(BodyqError::Refused(BodyqRefusal::NotOnFace {
            edge: side,
            face,
        }));
    }
    // A closed side (its one vertex at both ends) has no corner to run past.
    let ends = e.ends();
    if !ends.contains(&vertex) {
        return Err(BodyqError::Refused(BodyqRefusal::NotAnEnd {
            edge: side,
            vertex,
        }));
    }
    if ends[0] == ends[1] {
        return Ok(PastCorner::Along);
    }
    let Leaving::Direction(back) = leaving(body, side, vertex)? else {
        return Ok(PastCorner::Along);
    };
    let q = -back;
    let v = body
        .vertex(vertex)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Vertex(vertex),
        }))?;
    let mut round: Vec<FaceId> = Vec::new();
    for x in v.edges() {
        for f in x.fins() {
            if f.face != face && !round.contains(&f.face) {
                round.push(f.face);
            }
        }
    }
    let margin = fmath::sin(straight);
    let mut worst = PastCorner::Leaves;
    for h in round {
        let here = match corner_of(body, h, vertex)? {
            None => PastCorner::Along,
            Some(c) if q.dot(c.normal).abs() > margin => PastCorner::Leaves,
            Some(c) => c.holds(q, straight),
        };
        worst = worst.max(here);
    }
    Ok(worst)
}

/// A face's corner at a vertex ([`corner_of`]): its unit normal there, and in the frame of its
/// first edge's leaving direction `along` and the direction `into` the face square to it, the
/// angle its second edge leaves at, in `[0, 2 pi)`.
struct Corner {
    normal: Vec3,
    along: Vec3,
    into: Vec3,
    turn: f64,
}

impl Corner {
    /// Where direction `q` (near the face's tangent plane) lies against the corner, decided
    /// past `straight` radians of its edges.
    fn holds(&self, q: Vec3, straight: f64) -> PastCorner {
        let tau = core::f64::consts::TAU;
        let mut at = fmath::atan2(q.dot(self.into), q.dot(self.along));
        if at < 0.0 {
            at += tau;
        }
        let near_edge =
            at <= straight || at >= tau - straight || (at - self.turn).abs() <= straight;
        if near_edge {
            PastCorner::Along
        } else if at < self.turn {
            PastCorner::Enters
        } else {
            PastCorner::Leaves
        }
    }
}

/// Face `h`'s corner at `vertex` ([`Corner`]); `None` where `h` has other than two edges at
/// the vertex (a seam, a pole), an edge there is closed, its use there has no pcurve, or a
/// direction or the normal is undefined.
fn corner_of(body: &Brep, h: FaceId, vertex: VertexId) -> Result<Option<Corner>, BodyqError> {
    let Some(v) = body.vertex(vertex) else {
        return Ok(None);
    };
    let mut edges: Vec<EdgeId> = Vec::new();
    for x in v.edges() {
        if x.fins().any(|f| f.face == h) && !edges.contains(&x.id()) {
            edges.push(x.id());
        }
    }
    let [a, c] = *edges.as_slice() else {
        return Ok(None);
    };
    let EndAt { t, at_start, .. } = match end_of(body, a, vertex) {
        Ok(x) => x,
        Err(Ok(_)) => return Ok(None),
        Err(Err(e)) => return Err(e),
    };
    let (Leaving::Direction(along), Leaving::Direction(other)) =
        (leaving(body, a, vertex)?, leaving(body, c, vertex)?)
    else {
        return Ok(None);
    };
    let Some(ea) = body.edge(a) else {
        return Ok(None);
    };
    let Some(u) = ea.uses().find(|u| u.face().id() == h) else {
        return Ok(None);
    };
    let scx_brep::UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return Ok(None);
    };
    let side = if at_start {
        Approach::Above
    } else {
        Approach::Below
    };
    let Some(n) = u.face().surface().normal(pc.point(t), [side; 2]) else {
        return Ok(None);
    };
    let normal = n.as_vec();
    // The use runs away from the vertex where the edge starts there and the use goes with the
    // edge, or the edge ends there and the use goes against it; the face lies to its left.
    let away = at_start == (u.sense().sign() > 0.0);
    let use_dir = if away { along } else { -along };
    let Some(into) = normal.cross(use_dir).normalized() else {
        return Ok(None);
    };
    let into = into.as_vec();
    let mut turn = fmath::atan2(other.dot(into), other.dot(along));
    if turn < 0.0 {
        turn += core::f64::consts::TAU;
    }
    Ok(Some(Corner {
        normal,
        along,
        into,
        turn,
    }))
}
