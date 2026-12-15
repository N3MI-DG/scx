// Written for solidcorex. Apache-2.0.
// A port of solidcore `solidcore-kernel/src/query/faces_continue.rs` (`planes_flush`) and
// `solidcore-ops/src/measure.rs` (`Body::faces_flush_with`), pin #28970.
//! [`faces_flush_with`]: the faces of a body flush with one of its faces, with or without an
//! edge between them: the pieces of a plate's face that a notch or a slot splits apart
//! (the pin's #24180 W19), which a weld's joint runs on across.
//!
//! Two faces are flush ([`planes_flush`]) when both are planes, one point set within the
//! body's zone wherever the body reaches ([`scx_surface::same_surface`] over the body's box,
//! as the pin's `same_surface` over its loose box), and their outward sides face the same
//! way: each plane's normal turned out of its face's material (the sense
//! [`outward_normal`](crate::outward_normal) reads), the two pointing the same way. A face
//! with material on both sides or on neither has no outward side and is flush with none.

use scx_brep::{Brep, Entity, FaceId, FaceSide};
use scx_surface::{Surface, same_surface};

use crate::error::{BodyqError, BodyqRefusal};

/// Whether faces `f` and `g` of `body` are flush, as the [module](self) says (the pin's
/// `planes_flush`, `Continues::Proved`): `false` for the same face, a face that is not a
/// plane, a face with no outward side, planes apart or turned, and a body with no box.
///
/// # Errors
///
/// [`BodyqError::Refused`] with [`NoEntity`](BodyqRefusal::NoEntity) for a face the body does
/// not hold.
pub fn planes_flush(body: &Brep, f: FaceId, g: FaceId) -> Result<bool, BodyqError> {
    let [a, b] = [f, g].map(|id| {
        body.face(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(id),
            }))
    });
    let (a, b) = (a?, b?);
    if f == g {
        return Ok(false);
    }
    let (Surface::Plane(p), Surface::Plane(q)) = (a.surface(), b.surface()) else {
        return Ok(false);
    };
    let Some(region) = body.bounding_box() else {
        return Ok(false);
    };
    if !same_surface(a.surface(), b.surface(), &region, body.resolution()) {
        return Ok(false);
    }
    // the sign that turns a face's natural normal out of its material: none where material
    // lies on both sides or neither
    let out = |face: scx_brep::Face<'_>| {
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        match (front, back) {
            (false, true) => Some(1.0),
            (true, false) => Some(-1.0),
            _ => None,
        }
    };
    let (Some(sa), Some(sb)) = (out(a), out(b)) else {
        return Ok(false);
    };
    let along = p.frame().z().as_vec().dot(q.frame().z().as_vec());
    Ok(along * sa * sb > 0.0)
}

/// The faces among `among` flush with face `face` of `body` ([`planes_flush`]), in the
/// order given (the pin's `Body::faces_flush_with`): `face` itself and a face that is not
/// flat are never among them.
///
/// # Errors
///
/// [`BodyqError::Refused`] with [`NoEntity`](BodyqRefusal::NoEntity) for `face` or a face
/// of `among` the body does not hold.
pub fn faces_flush_with(
    body: &Brep,
    face: FaceId,
    among: &[FaceId],
) -> Result<Vec<FaceId>, BodyqError> {
    let mut flush = Vec::new();
    for &g in among {
        if planes_flush(body, face, g)? {
            flush.push(g);
        }
    }
    Ok(flush)
}
