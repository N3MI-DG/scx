// Written for solidcorex. Apache-2.0.
//! Bodies made faulty on purpose, for tests of code that must handle a body [`check`] fails
//! (PF4877): an application's "this body fails the check" path needs one, and a STEP file no
//! longer gives it, as import takes up a small gap by raising the part's accuracy.
//!
//! Each maker takes a finished body and returns a copy with one named fault that finishes
//! (`Draft::finish` accepts it) and that [`check`] reports by a [`Finding`] of the named kind,
//! under every [`Scope`]. Not for modelling: nothing in the kernel calls these.
//!
//! For code that reads a file, [`STEP_BLOCK_WITH_A_SLIT`] is a STEP file whose fault import
//! keeps (PF4969): a slit is no gap, so no accuracy raised takes it up.
//!
//! [`check`]: crate::check
//! [`Finding`]: crate::Finding
//! [`Scope`]: crate::Scope

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, FinishCause, UseGeom};
use scx_curve::{Curve, Line};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_nurbs::Approach;

/// How far [`edge_off_face`] lifts the edge, in zones of the body's resolution: past the
/// edge's reach (its accuracy, at least the zone) by a clear margin, and far inside the
/// accuracy-ratio limit (`MAX_ACCURACY_RATIO`), so the raised vertices are not a finding of
/// their own.
pub const EDGE_OFF_FACE_ZONES: f64 = 10.0;

/// A STEP file (AP214, millimetres) of the block `[0, 10]^3` whose top face (the plane z = 10)
/// is cut by a slit: a line edge from the corner `(0, 0, 10)` to `(3, 3, 10)` that the top
/// face's one loop runs out along and straight back (`ORIENTED_EDGE`s `.T.` then `.F.`), so
/// the face lies on both sides of it (PF4969). No other edge or face uses it.
///
/// Expected, read by `scx_step::import` (the `scx-step` test
/// `a_block_with_a_slit_is_read_with_the_slit_and_the_check_fails_it`): one solid, built,
/// 6 faces, 13 edges, 9 vertices, nothing raised, no findings at import; [`check`] reports
/// exactly one [`Finding::Slit`](crate::Finding::Slit), for the top face and the slit edge,
/// under [`Scope::Feature`](crate::Scope::Feature) and [`Scope::Full`](crate::Scope::Full),
/// and nothing under [`Scope::Import`](crate::Scope::Import) or
/// [`Scope::Stitched`](crate::Scope::Stitched) (the slit pass is the full check's). A slit is
/// no gap, so import raises no accuracy over it, where it takes up a small edge-off-face gap.
/// The pin's import reads it with no warning and its check passes it (docs/12
/// `check-passes-a-slit`).
///
/// For tests only (the module doc).
pub const STEP_BLOCK_WITH_A_SLIT: &str = include_str!("faulty/block_with_a_slit.step");

/// The body [`edge_off_face`] made and where its fault is.
#[derive(Debug, Clone)]
pub struct EdgeOffFace {
    /// The faulty body.
    pub body: Brep,
    /// The edge lifted off its face.
    pub edge: EdgeId,
    /// The face the edge is lifted off.
    pub face: FaceId,
    /// How far: [`EDGE_OFF_FACE_ZONES`] zones of the body's resolution.
    pub gap: Length,
}

/// Why [`edge_off_face`] made nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FaultyRefusal {
    /// The body has no straight edge with a pcurve on a face whose normal is defined at the
    /// edge's middle (a block has twelve).
    NoStraightEdge,
    /// The copy did not finish (a body whose other records sit too close to the edge).
    Unfinished(FinishCause),
}

impl core::fmt::Display for FaultyRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoStraightEdge => {
                f.write_str("no straight edge with a pcurve to lift off its face")
            }
            Self::Unfinished(cause) => write!(f, "the faulty copy did not finish: {cause}"),
        }
    }
}

impl core::error::Error for FaultyRefusal {}

fn recorded(len: Length) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(len)?,
        basis: Basis::Measured,
    }))
}

/// A copy of `body` with its first straight edge (in id order) moved along the normal of the
/// first face it bounds by [`EDGE_OFF_FACE_ZONES`] zones: the edge is that far off that face,
/// while its accuracy stays as it was, so [`check`](crate::check) reports
/// [`Finding::EdgeOffFace`](crate::Finding::EdgeOffFace) for that edge and face under every
/// scope. The edge's two vertices and its uses' pcurves are given the gap (and one percent)
/// as their accuracy, so the copy finishes and the edge's face gap is its only fault. On a
/// block the edge stays on its other face, which is square to the first.
///
/// For tests only (the module doc).
///
/// # Errors
///
/// [`FaultyRefusal`]: no straight edge to lift, or the copy did not finish.
pub fn edge_off_face(body: &Brep) -> Result<EdgeOffFace, FaultyRefusal> {
    let gap = body.resolution().zone() * EDGE_OFF_FACE_ZONES;
    let (edge, face, normal) = body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .find_map(|e| {
            let u = e.uses().next()?;
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let uv = curve.point(0.5 * (interval.min() + interval.max()));
            let n = u.face().surface().normal(uv, [Approach::Above; 2])?;
            Some((e.id(), u.face().id(), n.as_vec()))
        })
        .ok_or(FaultyRefusal::NoStraightEdge)?;
    let slack = recorded(gap * 1.01);
    let mut d = body.edit();
    let g = d.edge_mut(edge).ok_or(FaultyRefusal::NoStraightEdge)?;
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        ..
    } = &mut g.shape
    else {
        return Err(FaultyRefusal::NoStraightEdge);
    };
    *l = Line::new(l.origin() + normal * gap.mm(), l.direction())
        .map_err(|_| FaultyRefusal::NoStraightEdge)?;
    let ends = g.ends;
    for v in ends {
        if let Some(rec) = d.vertex_mut(v) {
            rec.accuracy.clone_from(&slack);
        }
    }
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        let Some(rec) = d.face_mut(f) else { continue };
        for u in rec
            .loops
            .iter_mut()
            .flat_map(|lp| lp.uses.iter_mut())
            .filter(|u| u.edge == edge)
        {
            u.bound.clone_from(&slack);
        }
    }
    let doc = Document::with_resolution(body.resolution());
    let (body, _) = d
        .finish(&doc)
        .map_err(|u| FaultyRefusal::Unfinished(u.cause))?;
    Ok(EdgeOffFace {
        body,
        edge,
        face,
        gap,
    })
}

impl scx_brep::Located for FaultyRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unfinished(c0) => c0.loci(),
            Self::NoStraightEdge => Vec::new(),
        }
    }
}
