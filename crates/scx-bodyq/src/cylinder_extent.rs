// Written for solidcorex. Apache-2.0.
//! [`cylinder_extent`]: a cylindrical face as its cylinder, with how far its boundary reaches
//! along the axis read from the edges' exact curves (PF4754): the pin's
//! `eval::query::Query::cylinder_face` over `cylinder_axial_extent` (solidcore #33023, which
//! reads a tapped hole's wall from it instead of the display mesh, so a wall the mesh lost
//! is still found).
//!
//! | pin | here |
//! |---|---|
//! | the frame's `x × y` as the axis, the frame's origin | the cylinder frame's z and origin ([`cylinder_face`]) |
//! | `internal`: the face normal at the domain's middle against the radial | [`CylinderFace::material_toward_axis`], from the shells either side (a face with material on both sides or neither is refused) |
//! | the extent (`AxialExtent`), `None` unless within the tolerance | [`scx_curve::AxialRange`] over every edge of the face's loops; [`BodyqUnsupported::ExtentUndecided`] past the halving budget, [`BodyqRefusal::NoExtent`] with no length |
//! | a traced intersection edge sampled by chords | none: every scx edge curve has an exact form |

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::AxialRange;
use scx_num::units::Length;

use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::face_pair::{CylinderFace, cylinder_face};

/// A cylindrical face and how far its boundary reaches along its axis ([`cylinder_extent`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CylinderExtent {
    /// The face's cylinder and the side its material lies on; its axis is unit.
    pub cylinder: CylinderFace,
    /// The lowest and highest heights of the face's boundary above `cylinder.axis_point`
    /// along `cylinder.axis`, each the height of a boundary point, within the tolerance of
    /// the true extreme; `range[0] < range[1]`.
    pub range: [Length; 2],
}

/// Face `face` of `body` as its cylinder with its boundary's extent along the axis, read to
/// within `tol` (the pin's `Query::cylinder_face`, see the module).
///
/// # Errors
///
/// As [`cylinder_face`]; [`BodyqRefusal::Tolerance`] for a `tol` not finite and above zero;
/// [`BodyqRefusal::NoExtent`] for a boundary of no length along the axis or one whose curves
/// cannot be read; [`BodyqUnsupported::ExtentUndecided`] where the halving budget leaves the
/// extent wider than `tol`.
pub fn cylinder_extent(
    body: &Brep,
    face: FaceId,
    tol: Length,
) -> Result<CylinderExtent, BodyqError> {
    let cylinder = cylinder_face(body, face)?;
    let no_extent = BodyqError::Refused(BodyqRefusal::NoExtent { face });
    let axis = cylinder.axis.normalized().ok_or(no_extent)?;
    let f = body.face(face).ok_or(no_extent)?;
    let mut range = AxialRange::new(cylinder.axis_point, axis, tol.mm())
        .ok_or(BodyqError::Refused(BodyqRefusal::Tolerance))?;
    // Each edge once: a seam is used twice by the face's loops.
    let mut seen = BTreeSet::new();
    for edge in f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(scx_brep::Use::edge)
    {
        if !seen.insert(edge.id()) {
            continue;
        }
        let read = match edge.shape() {
            EdgeShape::Curve { curve, interval } => range.add(curve, *interval),
            EdgeShape::Collapsed => range.add_point(edge.start().point()),
        };
        read.ok_or(no_extent)?;
    }
    let extent = range.extent().ok_or(no_extent)?;
    if !extent.within_tolerance {
        return Err(BodyqError::Unsupported(BodyqUnsupported::ExtentUndecided {
            face,
        }));
    }
    Ok(CylinderExtent {
        cylinder: CylinderFace {
            axis: axis.as_vec(),
            ..cylinder
        },
        range: extent.range.map(Length::from_mm),
    })
}
