// Written for solidcorex. Apache-2.0.
//! The mid-surface of an analytic wall as a sheet (pin row PF4587, #32295): the whole surface
//! halfway through a wall of concentric spheres, coaxial cones of one half-angle (cylinders
//! among them) or tori of one ring ([`scx_bodyq::wall_mid_revolution`]), made by turning its
//! profile once about its axis ([`scx_make::revolve_open`], no caps). The application cuts it
//! at the wall's rims.
//!
//! | pin (`solidcore_ops::offset_wall::mid_surface`) | here |
//! |---|---|
//! | the kernel's 3D profile converted to `sweep::Curve` and turned by `sweep::revolve(.., TAU, false)` | the profile already planar in the revolve's frame ([`scx_bodyq::Revolution`]), turned by [`revolve_open`] a whole turn |
//! | record face indices through an `Order` | [`FaceId`]s |
//! | `Option<(Body, [f64; 3])>` | `Option<`[`MidSurface`]`>` |
//!
//! Sampled: none.

use scx_bodyq::{BodyqError, wall_mid_revolution};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_make::{MakeError, Turn, revolve_open};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_planar::Polycurve;

/// The sheet halfway through an analytic wall ([`mid_surface`]).
#[derive(Debug, Clone)]
pub struct MidSurface {
    /// The whole surface halfway through the wall, one turn about its axis: a sheet.
    pub sheet: Brep,
    /// The point halfway across the wall from the point given.
    pub mid: Point3,
}

/// Why [`mid_surface`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MidSurfaceError {
    /// Reading the wall's face was refused ([`wall_mid_revolution`]).
    Query(BodyqError),
    /// Turning the profile was refused ([`revolve_open`]).
    Revolve(MakeError),
}

impl MidSurfaceError {
    /// The error's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Query(e) => e.kind(),
            Self::Revolve(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for MidSurfaceError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let lead = "the surface halfway through the wall";
        match self {
            Self::Query(e) => write!(f, "{lead}: the wall's face could not be read: {e}"),
            Self::Revolve(e) => write!(f, "{lead}: its profile could not be turned: {e}"),
        }
    }
}

impl core::error::Error for MidSurfaceError {}

impl scx_brep::Located for MidSurfaceError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Query(e) => e.loci(),
            Self::Revolve(e) => e.loci(),
        }
    }
}

/// The whole surface halfway through the analytic wall `thickness` thick whose face `face` of
/// `body` holds (near) `inside` (the pin's `solidcore_ops::offset_wall::mid_surface`): the
/// concentric sphere, the coaxial cone of the same half-angle (a cylinder's coaxial
/// cylinder), or the torus of the same ring, a cone's over the faces `span` and one thickness
/// past them ([`wall_mid_revolution`]), made by turning its profile once about its axis
/// ([`revolve_open`], no caps): a new sheet, with the point halfway across from `inside`.
/// `None` for a face that is not a sphere, cone, cylinder or torus, or one with no such
/// surface there.
///
/// # Errors
///
/// [`MidSurfaceError::Query`]: [`wall_mid_revolution`]'s refusals of the thickness, the point
/// and the faces, and its cancellation; [`MidSurfaceError::Revolve`]: the revolve's (a
/// profile shorter than the resolution, the stop flag).
pub fn mid_surface(
    body: &Brep,
    face: FaceId,
    span: &[FaceId],
    inside: Point3,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<MidSurface>, MidSurfaceError> {
    let Some((turned, mid)) = wall_mid_revolution(body, face, span, inside, thickness, cx)
        .map_err(MidSurfaceError::Query)?
    else {
        return Ok(None);
    };
    let profile = Polycurve::new(vec![turned.profile], cx.doc.resolution())
        .map_err(|e| MidSurfaceError::Revolve(e.into()))?;
    let made = revolve_open(&profile, &[], &turned.frame, Turn::Full, cx)
        .map_err(MidSurfaceError::Revolve)?;
    Ok(Some(MidSurface {
        sheet: made.body,
        mid,
    }))
}
