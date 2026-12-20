// Written for solidcorex. Apache-2.0.
//! Edit Face (row PF6090): one face of a body displaced in place by an offset field
//! ([`OffsetField`]), the edit a client keeps and adds again on every evaluation, and the
//! field a client's control-point moves make. The pin's ops `surface_cvs::field`
//! (`field_of_moves`, `field_face`).
//!
//! The face is edited on its control net as [`face_net`](super::face_net) reads it: a NURBS
//! face that is its surface's whole box on that surface, an analytic face on its exact NURBS
//! form, a plane face on the Coons spline of its edges (each kept by the edit: Edit Face is
//! asked for; nothing is converted on its own). The field is added to the net's surface on
//! its own box ([`OffsetField::apply`]); a rational net (an analytic face's form) takes it as
//! its points moved, their weights kept. A side the field leaves where it was (its boundary
//! curve read on the displaced surface against the net's, [`moved_sides`]) does not move, so
//! its edge and the faces across it stay as they are. A side the field moves is followed by
//! the faces across it as a control-point move's is ([`move_face_cvs`](super::move_face_cvs)):
//! that needs the field made on the face's net as it is now, since the points that move are
//! named by the net ([`NetUnsupported::NetChanged`]).
//!
//! The edit is exact (the field's sum is exact edits of the surface, and the side reading is
//! exact up to its rounding, [`moved_sides`]): nothing is owed.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_nurbs_surface::net_edit::Index;
use scx_nurbs_surface::offset_field::{FieldError, Locks, OffsetField, moved_sides};

use super::{NetMoved, NetRefusal, NetUnsupported, edit_net, follow_and_splice};
use crate::error::{LocalDefect, LocalError, LocalRefusal};

impl From<FieldError> for LocalError {
    fn from(e: FieldError) -> Self {
        if e.kind() == scx_num::error::ErrorKind::Defect {
            Self::Defect(LocalDefect::Field(e))
        } else {
            Self::Refused(LocalRefusal::Net(NetRefusal::Field(e)))
        }
    }
}

/// The offset field of face `face` of `body`, on the net [`face_net`](super::face_net)
/// reads, with the control points `moves` names (net index `(i, j)` and displacement) moved
/// and every other point still ([`OffsetField::from_moves`] on the net's surface): the field
/// an Edit Face keeps. The pin's ops `surface_cvs::field_of_moves`.
///
/// # Errors
///
/// As [`face_net`](super::face_net) for the face; [`NetRefusal::Field`] for a move past the
/// net ([`FieldError::OutsideNet`]), not finite ([`FieldError::NotFinite`]) or held by a lock
/// ([`FieldError::Held`]).
pub fn field_of_moves(
    body: &Brep,
    face: FaceId,
    moves: &[(Index, [f64; 3])],
    locks: Locks,
    cx: &mut Cx<'_>,
) -> Result<OffsetField, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let (net, _) = edit_net(body, face, cx)?;
    Ok(OffsetField::from_moves(&net.surface, moves, locks)?)
}

/// `body` with face `face` displaced by `field` (on its net as [`face_net`](super::face_net)
/// reads it, which the face keeps), every other face as it was, unless a side the field moves
/// carries an edge into it: that face then follows, as a control-point move's neighbours do
/// ([`move_face_cvs`](super::move_face_cvs)). The pin's ops `surface_cvs::field_face`.
///
/// # Errors
///
/// As [`face_net`](super::face_net) for the face; [`NetRefusal::Field`] for a field the net
/// refuses ([`FieldError::OtherNet`]: a rational net other than the one it was made on;
/// [`FieldError::Merge`]); [`NetUnsupported::NetChanged`] for a field that moves a side of a
/// face whose net is not the one it was made on; as [`move_face_cvs`](super::move_face_cvs)
/// for the faces that follow a moved side.
pub fn field_face(
    body: &Brep,
    face: FaceId,
    field: &OffsetField,
    cx: &mut Cx<'_>,
) -> Result<Done<NetMoved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let (net, form) = edit_net(body, face, cx)?;
    let displaced = field.apply(&net.surface)?;
    // The sides the field moved, read off the displaced surface against the net's, and the
    // boundary points of the displaced net on them.
    let [u_min, u_max, v_min, v_max] = moved_sides(&net.surface, &displaced)?;
    let mut picked = Vec::new();
    if u_min || u_max || v_min || v_max {
        let (rows, cols) = net.dims();
        let after = displaced.points();
        if (after.nrows(), after.ncols()) != (rows, cols) {
            return Err(NetUnsupported::NetChanged(face).into());
        }
        let (last_i, last_j) = (rows.saturating_sub(1), cols.saturating_sub(1));
        for i in 0..rows {
            for j in 0..cols {
                if (u_min && i == 0)
                    || (u_max && i == last_i)
                    || (v_min && j == 0)
                    || (v_max && j == last_j)
                {
                    picked.push((i, j));
                }
            }
        }
    }
    follow_and_splice(body, face, (net, form), displaced, &picked, cx)
}
