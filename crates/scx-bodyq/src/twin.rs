// Written for solidcorex. Apache-2.0.
//! The NURBS twin of a body (row PF4726): the same body with each analytic or procedural
//! face's surface replaced by its exact NURBS image over the face's uv box, in the same uv
//! ([`Surface::to_nurbs`]), so every pcurve, edge and vertex still holds and the ids stay.
//!
//! The twin is the same point set as the body, so any operation should give the same result
//! on both, up to the faces' recorded accuracy: a twin that refuses, or builds another
//! volume, shows an operation reading a surface's kind where it should read its geometry
//! (a merge that compares surfaces by kind, a closed form taken only for an analytic face).
//! Runners rerun cases on twins; tests build twins of their bodies.
//!
//! **The box.** The image is taken over the face's [`uv_box`](scx_brep::Face::uv_box),
//! intersected with the surface's domain: a bounded direction (a procedural surface's
//! generator, a cone's apex side) is cut to its ends, and a periodic direction to one period
//! from the box's start. A face whose loops cross a seam has a box that starts or ends a
//! rounding past the seam, which the kinds' images already take within their turn's slack
//! (PF3011); the cut keeps a box from ever holding more than one turn.
//!
//! **What stays.** A NURBS face stays (it is its own image); a procedural surface with no
//! exact net (a sweep: [`ProceduralError::Inexact`](scx_surface::ProceduralError)) stays and
//! is listed as kept with the reason; so does a face with no bounded uv box, and every face
//! the caller asks to keep.

use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId, FinishCause};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_surface::{ProceduralError, Surface, SurfaceError};

/// Why a face of a twin keeps its own surface.
#[derive(Debug, Clone, PartialEq)]
pub enum Kept {
    /// The caller asked for it.
    Asked,
    /// It is a NURBS surface already.
    Nurbs,
    /// A procedural surface with no exact NURBS net (a sweep).
    Inexact,
    /// The face has no bounded uv box to take the image over.
    NoBox,
}

/// A body's NURBS twin, and what it rewrote.
#[derive(Debug, Clone)]
pub struct Twin {
    /// The twin.
    pub body: Brep,
    /// The faces whose surface is now a NURBS image, in id order.
    pub rewritten: Vec<FaceId>,
    /// The faces left as they were, with why, in id order.
    pub kept: Vec<(FaceId, Kept)>,
}

/// Why no twin was made.
#[derive(Debug, Clone, PartialEq)]
pub enum TwinError {
    /// A face's image refused for another reason than a missing exact net.
    Image {
        /// The face.
        face: FaceId,
        /// The box it was taken over.
        over: Extent2d,
        /// The surface's refusal.
        cause: SurfaceError,
    },
    /// The rewritten body did not finish.
    Finish(FinishCause),
}

impl std::fmt::Display for TwinError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Image { face, over, cause } => {
                write!(
                    f,
                    "no NURBS image of face {face:?} over {over:?}: {cause:?}"
                )
            }
            Self::Finish(c) => write!(f, "the twin does not finish: {c:?}"),
        }
    }
}

impl std::error::Error for TwinError {}

/// `body` with every analytic and procedural face's surface rewritten as its exact NURBS
/// image (module docs), but the faces in `keep`, under `body`'s resolution.
///
/// # Errors
///
/// [`TwinError::Image`] where a kind refuses its image over the face's box (other than a
/// sweep's missing exact net), and [`TwinError::Finish`] where the rewritten draft does not
/// finish (which a true image never causes: it is a finding).
pub fn nurbs_twin(body: &Brep, keep: &[FaceId]) -> Result<Twin, TwinError> {
    let mut swaps: Vec<(FaceId, Surface)> = Vec::new();
    let mut kept: Vec<(FaceId, Kept)> = Vec::new();
    for f in body.faces() {
        let id = f.id();
        let s = f.surface();
        if keep.contains(&id) {
            kept.push((id, Kept::Asked));
            continue;
        }
        if matches!(s, Surface::Nurbs(_)) {
            kept.push((id, Kept::Nurbs));
            continue;
        }
        let Some(over) = f.uv_box().and_then(|b| in_domain(s, b)) else {
            kept.push((id, Kept::NoBox));
            continue;
        };
        match s.to_nurbs(&over) {
            Ok(n) => swaps.push((id, Surface::Nurbs(Arc::new(n)))),
            Err(SurfaceError::Procedural(ProceduralError::Inexact { .. })) => {
                kept.push((id, Kept::Inexact));
            }
            Err(cause) => {
                return Err(TwinError::Image {
                    face: id,
                    over,
                    cause,
                });
            }
        }
    }
    let rewritten: Vec<FaceId> = swaps.iter().map(|(id, _)| *id).collect();
    let mut draft = body.edit();
    for (id, s) in swaps {
        if let Some(rec) = draft.face_mut(id) {
            rec.surface = s;
        }
    }
    let doc = Document::with_resolution(body.resolution());
    let (twin, _) = draft.finish(&doc).map_err(|u| TwinError::Finish(u.cause))?;
    kept.sort_by_key(|(id, _)| *id);
    Ok(Twin {
        body: twin,
        rewritten,
        kept,
    })
}

/// `b` cut to `s`'s domain: a bounded end taken in, a periodic direction to one period from
/// its start (module docs). `None` when nothing bounded is left.
fn in_domain(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let u = cut(d.u, b.x_interval())?;
    let v = cut(d.v, b.y_interval())?;
    Some(Extent2d::from_intervals(u, v))
}

fn cut(d: ParamDomain, x: Extent1d) -> Option<Extent1d> {
    let (lo, hi) = (x.min(), x.max());
    if !(lo.is_finite() && hi.is_finite()) {
        return None;
    }
    match d {
        ParamDomain::Periodic { period, .. } => Extent1d::new(lo, hi.min(lo + period)),
        ParamDomain::Bounded(e) => Extent1d::new(lo.max(e.min()), hi.min(e.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(lo.max(from), hi),
        ParamDomain::AtMost { to, .. } => Extent1d::new(lo, hi.min(to)),
        ParamDomain::Unbounded => Some(x),
    }
}
