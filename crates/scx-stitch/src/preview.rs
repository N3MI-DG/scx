// Written for solidcorex. Apache-2.0. New: the pin has no rebase or preview of one.
//! What a coarser resolution would take from a body, listed before any rebase
//! ([`rebase_preview`], the 12-10 sub-resolution ruling's clause (g), row `PF2790`).
//!
//! Under a resolution, anything closer than it is one place (clause (a)): a wall thinner
//! than it between two voids is open, a gap thinner than it between two solids is closed, an
//! edge or a face no larger than it is a point. A body made under a fine resolution may hold
//! such features at a coarser one. [`rebase`](crate::rebase) keeps the body as it is and
//! refuses two of its vertices that come within the new coincidence; the preview lists, from
//! the body's geometry and its recorded accuracies, every feature the new resolution would
//! hold as under it, so the caller (an application asking its user) sees them first:
//!
//! - **walls, gaps and narrows**: pairs of faces that share no edge or vertex and come within
//!   the new resolution ([`thin_places`]), split by what lies between them: material (a
//!   wall), air (a gap), or undecided (the witness on a third face's rim, as across a narrow
//!   face between them). The pair's bracket and [`Under`] say how its gap stands against the
//!   new zone; a pair [`Under::Level`] lies at the zone to within the body's coincidence and
//!   may stay (clause (e): nothing at the resolution is removed);
//! - **faces**: faces whose whole surface (its unrounded box, [`Face::surface_box`]) is
//!   smaller than the coincidence at the new resolution and the face's rim records;
//! - **edges**: edges whose whole curve ([`Edge::curve_box`]) is smaller than the coincidence
//!   at the new resolution and the edge's record. A collapsed edge (a pole) is a point by
//!   design and not listed;
//! - **points**: pairs of vertices within the new coincidence (the largest of the new
//!   resolution and their two records, docs/09 §3.1), the pairs `rebase` refuses today.
//!
//! "Smaller than the coincidence" is the box's diagonal, which bounds every two points of
//! the entity: a listed edge or face is proved within it, never guessed. A curved entity's
//! box may overshoot, so one just under the coincidence may go unlisted; the faces either
//! side of it still show as a thin place. A wall the new zone reaches only in part (a taper)
//! is listed where it comes within; whether a rebuild opens it or refuses
//! (`ThinnerThanResolution`, clause (a) "at every point") is the operation's to decide.
//!
//! A resolution at or finer than the body's own lists nothing: what was above the old zone is
//! above the new one.
//!
//! [`Face::surface_box`]: scx_brep::Face::surface_box
//! [`Edge::curve_box`]: scx_brep::Edge::curve_box

use scx_bodyq::{Across, ThinError, ThinPlace, thin_places};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, VertexId};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Resolution, coincident};
use scx_num::vector3d::Point3;
use scx_surface::Short;

use crate::error::{StitchDefect, StitchError, StitchUnsupported};

/// Work charged per entity read, and per vertex pair compared.
const UNIT: u64 = 1;

/// What a rebase to a coarser resolution would hold as under it ([`rebase_preview`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RebasePreview {
    /// The body's resolution.
    pub from: Resolution,
    /// The resolution previewed.
    pub to: Resolution,
    /// Pairs of faces within the new zone with material between them: walls a rebuild at
    /// `to` would open. In face id order.
    pub walls: Vec<ThinPlace>,
    /// Pairs of faces within the new zone with air between them: gaps a rebuild would close.
    pub gaps: Vec<ThinPlace>,
    /// Pairs of faces within the new zone whose side is undecided (the witness on the rim of
    /// a face between them, such as a narrow face no wider than the zone).
    pub narrows: Vec<ThinPlace>,
    /// Faces whose whole surface is within the new coincidence, in id order.
    pub faces: Vec<FaceId>,
    /// Edges whose whole curve is within the new coincidence, in id order.
    pub edges: Vec<EdgeId>,
    /// Pairs of vertices within the new coincidence, the lower id first, in order.
    pub points: Vec<[VertexId; 2]>,
}

impl RebasePreview {
    /// Whether nothing would fall under the new resolution.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.walls.is_empty()
            && self.gaps.is_empty()
            && self.narrows.is_empty()
            && self.faces.is_empty()
            && self.edges.is_empty()
            && self.points.is_empty()
    }
}

/// What a [`rebase`](crate::rebase) of `body` to `to` would hold as under the resolution
/// (see the [module](self)). Reads the body only; `cx.doc` is not read.
///
/// # Errors
///
/// [`StitchError::Exhausted`] and [`StitchError::Cancelled`] from `cx`;
/// [`StitchUnsupported::Thin`] where a pair of faces' gap cannot be decided against the new
/// zone or what lies between them read; [`StitchError::Defect`] where a finished body's
/// entity cannot be read.
pub fn rebase_preview(
    body: &Brep,
    to: Resolution,
    cx: &mut Cx<'_>,
) -> Result<RebasePreview, StitchError> {
    let from = body.resolution();
    let mut out = RebasePreview {
        from,
        to,
        walls: Vec::new(),
        gaps: Vec::new(),
        narrows: Vec::new(),
        faces: Vec::new(),
        edges: Vec::new(),
        points: Vec::new(),
    };
    if to.zone() <= from.zone() {
        return Ok(out);
    }
    let mut budget = cx.budget();
    let acc = |r: Option<&Recorded>| r.map_or(Accuracy::ZERO, |r| r.acc);
    let within =
        |bx: Extent3d, a: Accuracy, b: Accuracy| bx.size().length() < coincident(to, a, b).mm();

    // Vertex pairs: sorted by x, each compared with those within the widest reach along x.
    let mut vs: Vec<(VertexId, Point3, Accuracy)> = body
        .vertices()
        .map(|v| (v.id(), v.point(), acc(v.accuracy())))
        .collect();
    let widest = vs
        .iter()
        .map(|v| coincident(to, v.2, Accuracy::ZERO).mm())
        .fold(0.0_f64, f64::max);
    vs.sort_by(|a, b| a.1.x.total_cmp(&b.1.x).then(a.0.cmp(&b.0)));
    for (i, (v, p, a)) in vs.iter().enumerate() {
        for (w, q, b) in vs.iter().skip(i + 1) {
            budget.charge(UNIT)?;
            if q.x - p.x > widest {
                break;
            }
            let d = (*q - *p).length();
            if d < coincident(to, *a, *b).mm() {
                out.points.push(if v < w { [*v, *w] } else { [*w, *v] });
            }
        }
    }
    out.points.sort_unstable();
    cx.stop.check()?;

    for e in body.edges() {
        budget.charge(UNIT)?;
        if matches!(e.geometry().shape, EdgeShape::Collapsed) {
            continue;
        }
        let bx = e.curve_box().ok_or_else(|| defect(Entity::Edge(e.id())))?;
        if within(bx, acc(e.accuracy()), Accuracy::ZERO) {
            out.edges.push(e.id());
        }
    }
    out.edges.sort_unstable();

    let mut first: Option<FaceId> = None;
    for f in body.faces() {
        budget.charge(UNIT)?;
        first = Some(first.map_or_else(|| f.id(), |g| g.min(f.id())));
        // a face that reaches infinity has no box and is not small
        if let Some(bx) = f.surface_box()
            && within(
                bx,
                f.rim_accuracy().unwrap_or(Accuracy::ZERO),
                Accuracy::ZERO,
            )
        {
            out.faces.push(f.id());
        }
    }
    out.faces.sort_unstable();
    cx.stop.check()?;

    if let Some(first) = first {
        for place in thin(body, to, first, &mut budget, cx)? {
            match place.across {
                Across::Material => out.walls.push(place),
                Across::Air => out.gaps.push(place),
                Across::Undecided => out.narrows.push(place),
            }
        }
    }
    Ok(out)
}

/// The body's thin places under `to`'s zone, their errors as the stitch's; `first`, the
/// body's least face, names a query that failed before naming a pair.
fn thin(
    body: &Brep,
    to: Resolution,
    first: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<ThinPlace>, StitchError> {
    use scx_bodyq::BodyqError as B;
    thin_places(body, to.zone(), budget, cx.stop).map_err(|e| match e {
        ThinError::Short(cut) => match cut.why {
            Short::Exhausted(x) => StitchError::Exhausted { limit: x.limit },
            Short::Stopped => StitchError::Cancelled,
            Short::Defect(_) => defect(Entity::Face(cut.faces[0])),
            _ => StitchError::Unsupported(StitchUnsupported::Thin {
                faces: Some(cut.faces),
            }),
        },
        ThinError::Query(B::Exhausted { limit }) => StitchError::Exhausted { limit },
        ThinError::Query(B::Cancelled) => StitchError::Cancelled,
        ThinError::Query(B::Unsupported(_)) => {
            StitchError::Unsupported(StitchUnsupported::Thin { faces: None })
        }
        ThinError::Query(_) => defect(Entity::Face(first)),
    })
}

/// A finished body's entity that could not be read.
fn defect(at: Entity) -> StitchError {
    StitchError::Defect(StitchDefect::Query {
        operand: Operand::from_raw(0),
        at,
    })
}
