// Written for solidcorex. Apache-2.0.
//! The outline on an edge of a face with no closed form (a NURBS face no quadric within the
//! recognition accuracy, a procedural face): the Sample arm of the outline's stretches,
//! [`Owed::OutlineSampled`](scx_num::cert::Owed::OutlineSampled), row PF4680. The site is
//! `pending`: no certified search for the zeros of `n · v` along such an edge is built, so
//! every mode takes this arm and the outline owes the proof.
//!
//! It is the pin's `eval::outline::stretches` (`solidcore_kernel`, `eval/outline.rs`), step for
//! step: the edge is looked at in [`SAMPLES`] even steps of its parameter; where the state
//! (one face facing the viewer and the other not, or an open sheet's border facing it)
//! changes between two, the change is bisected on the edge itself, [`BISECTIONS`] times or
//! to neighbouring numbers; a stretch's end within [`HAIR`] of the edge's interval from an
//! end is that end, and a stretch that is a point of the edge is dropped. A stretch that
//! starts and stops between two samples is missed, as in the pin
//! (`bug:hidden-line-sliver-missed`).
//!
//! A face of the edge with closed forms is read as the exact route reads it
//! ([`FaceState::faces`]); a face without is read on its own surface, as the pin's `front`:
//! the foot of the edge's point (within the pin's acceptance of the edge's and faces'
//! records), the surface's normal there out of the material, and where it is edge-on a step
//! of [`STEP`] of the body's size to either side across the edge, the side that leans more
//! deciding.

use scx_brep::{Brep, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{EDGE_ON, FACING, FaceState, OutlineUndecided, Outward, Placed, STEP, outward};
use crate::error::HlrError;
use crate::view::View;

/// Even steps along an edge at which its faces are asked which way they face (the pin's
/// `eval::outline::SAMPLES`).
pub const SAMPLES: u32 = 32;
/// Bisections of a change of state between two samples (the pin's
/// `eval::outline::BISECTIONS`).
pub const BISECTIONS: u32 = 60;
/// Within this fraction of an edge's interval from its end, a stretch's end is the end (the
/// pin's `eval::outline::HAIR`).
pub const HAIR: f64 = 1e-5;
/// The least edge tolerance the pin's acceptance of a foot takes (`eval::outline`'s
/// `accept`, `4 * max(tolerance, 1e-7) + size * 1e-7`).
const LEAST_TOLERANCE: f64 = 1e-7;
/// The pin's share of the body's size added to a foot's acceptance, and the size under which
/// a stretch's two ends are one point (`eval::outline`: `size * 1e-7`, `size * 1e-9`).
const ACCEPT_SHARE: f64 = 1e-7;
/// See [`ACCEPT_SHARE`].
const POINT_SHARE: f64 = 1e-9;
/// A stretch shorter than this share of the edge's interval, with its ends one point, is a
/// point of the edge (the pin's `(b - a) < (t1 - t0) * 1e-6`).
const POINT_SPAN: f64 = 1e-6;

/// How one face of a sampled edge is read.
pub(super) enum Reader<'s, 'a> {
    /// A face with closed forms, as the exact route reads it.
    Closed(&'s FaceState<'a>),
    /// A face without, on its own surface (the pin's `front`).
    Surface { face: Face<'a>, outward: Outward },
}

impl<'a> Reader<'_, 'a> {
    /// A face with no closed forms.
    pub(super) fn surface(face: Face<'a>) -> Self {
        Self::Surface {
            face,
            outward: outward(face),
        }
    }

    fn id(&self) -> FaceId {
        match self {
            Self::Closed(s) => s.face.id(),
            Self::Surface { face, .. } => face.id(),
        }
    }
}

/// One edge's sampling: the edge, its faces and the pin's measures.
pub(super) struct Edge<'r, 's, 'a> {
    pub(super) curve: &'a Curve,
    pub(super) interval: Extent1d,
    pub(super) readers: &'r [Reader<'s, 'a>],
    /// The pin's acceptance of a foot, in mm.
    accept: f64,
    /// The body's size, in mm.
    size: f64,
}

impl<'r, 's, 'a> Edge<'r, 's, 'a> {
    /// The sampling of `curve` over `interval`, read on `readers`, of an edge of `body`
    /// whose own record is `edge_acc` (mm).
    pub(super) fn new(
        body: &Brep,
        curve: &'a Curve,
        interval: Extent1d,
        readers: &'r [Reader<'s, 'a>],
        edge_acc: f64,
    ) -> Option<Self> {
        let bbox = body.bounding_box()?;
        let size = (bbox.max() - bbox.min()).length();
        if !(size.is_finite() && size > 0.0) {
            return None;
        }
        // The pin's edge tolerance holds the gap to its faces; scx records the edge's and
        // each face's own.
        let faces = readers
            .iter()
            .filter_map(|r| match r {
                Reader::Closed(s) => s.face.accuracy(),
                Reader::Surface { face, .. } => face.accuracy(),
            })
            .map(|a| a.length().mm())
            .fold(edge_acc, f64::max);
        Some(Self {
            curve,
            interval,
            readers,
            accept: 4.0 * faces.max(LEAST_TOLERANCE) + size * ACCEPT_SHARE,
            size,
        })
    }

    /// The edge's stretches on the outline (the pin's `stretches` for one edge), or the face
    /// that could not be read at some point of it.
    pub(super) fn stretches(
        &self,
        view: &View,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed<Vec<Extent1d>>, HlrError> {
        let (t0, t1) = (self.interval.min(), self.interval.max());
        let ts: Vec<f64> = (0..=SAMPLES)
            .map(|k| t0 + (t1 - t0) * f64::from(k) / f64::from(SAMPLES))
            .collect();
        let mut states = Vec::with_capacity(ts.len());
        for &t in &ts {
            match self.state(t, view, budget, stop)? {
                Ok(s) => states.push(s),
                Err(face) => return Ok(Err(OutlineUndecided::Unplaced { face })),
            }
        }
        if !states.iter().any(|s| *s) {
            return Ok(Ok(Vec::new()));
        }
        let mut ranges: Vec<[f64; 2]> = Vec::new();
        let mut start = states.first().copied().unwrap_or(false).then_some(t0);
        for (k, w) in states.windows(2).enumerate() {
            let (Some(&a), Some(&b), Some(&ta), Some(&tb)) =
                (w.first(), w.get(1), ts.get(k), ts.get(k + 1))
            else {
                continue;
            };
            if a == b {
                continue;
            }
            let t = match self.cross(ta, tb, a, view, budget, stop)? {
                Ok(t) => t,
                Err(face) => return Ok(Err(OutlineUndecided::Unplaced { face })),
            };
            match start.take() {
                Some(s) => ranges.push([s, t]),
                None => start = Some(t),
            }
        }
        if let Some(s) = start {
            ranges.push([s, t1]);
        }
        let hair = (t1 - t0) * HAIR;
        for r in &mut ranges {
            if r[0] - t0 <= hair {
                r[0] = t0;
            }
            if t1 - r[1] <= hair {
                r[1] = t1;
            }
        }
        let mut out = Vec::with_capacity(ranges.len());
        for [a, b] in ranges {
            let whole = a == t0 && b == t1;
            let (pa, pb) = (self.curve.point(a), self.curve.point(b));
            // A stretch that is a point of the edge, not a piece of it.
            if !whole
                && pa.distance(pb) <= self.size * POINT_SHARE
                && (b - a) < (t1 - t0) * POINT_SPAN
            {
                continue;
            }
            out.push(Extent1d::new(a, b).ok_or(HlrError::Defect {
                reason: "an edge's sampled stretch is not ordered and finite",
            })?);
        }
        Ok(Ok(out))
    }

    /// Where the state changes between `lo` (state `lo_state`) and `hi`: bisected
    /// [`BISECTIONS`] times or to neighbouring numbers (the pin's `cross`).
    fn cross(
        &self,
        lo: f64,
        hi: f64,
        lo_state: bool,
        view: &View,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<f64, FaceId>, HlrError> {
        let (mut lo, mut hi) = (lo, hi);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (lo + hi);
            // Neighbouring numbers: every further step finds `lo` or `hi` again, whose
            // states are known, and changes nothing.
            if mid == lo || mid == hi {
                break;
            }
            match self.state(mid, view, budget, stop)? {
                Ok(s) if s == lo_state => lo = mid,
                Ok(_) => hi = mid,
                Err(face) => return Ok(Err(face)),
            }
        }
        Ok(Ok(0.5 * (lo + hi)))
    }

    /// Whether the point `t` of the edge is on the outline: one face facing the viewer and
    /// the other not, or an open sheet's border facing it; the face that cannot be read
    /// there otherwise. One unit of the budget.
    fn state(
        &self,
        t: f64,
        view: &View,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<bool, FaceId>, HlrError> {
        stop.check()?;
        budget.charge(1)?;
        let mut facing = [false; 2];
        for (slot, r) in facing.iter_mut().zip(self.readers) {
            let found = match r {
                Reader::Closed(s) => s.faces(self.curve, t, view, budget, stop)?,
                Reader::Surface { face, outward } => {
                    self.front(*face, *outward, t, view, budget, stop)?
                }
            };
            match found {
                Some(f) => *slot = f,
                None => return Ok(Err(r.id())),
            }
        }
        Ok(Ok(match self.readers.len() {
            1 => facing[0],
            2 => facing[0] != facing[1],
            _ => false,
        }))
    }

    /// Whether `face` faces the viewer at the point `t` of the edge (the pin's `front`);
    /// `None` where its foot is not within the acceptance or its surface has no normal.
    fn front(
        &self,
        face: Face<'_>,
        outward: Outward,
        t: f64,
        view: &View,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, HlrError> {
        let v = -*view.d();
        let jet = self.curve.jet::<1>(t, Approach::Above);
        let (p, [along]) = (jet.point, jet.d);
        let Some((s, normal)) = lean(face, outward, p, v, self.accept, budget, stop)? else {
            return Ok(None);
        };
        if s == f64::NEG_INFINITY || s.abs() > EDGE_ON {
            return Ok(Some(s > FACING));
        }
        let Some(across) = normal.cross(along).normalized() else {
            return Ok(Some(false));
        };
        // A step to the side off the face finds its edge again (its foot held to the face's
        // domain), where it is edge-on; the step onto it finds how it leans. The side that
        // leans more is the face's.
        let step = self.size * STEP;
        let near = self.accept + 0.1 * step;
        let mut best = s;
        for side in [1.0, -1.0] {
            let q = p + *across * (step * side);
            if let Some((l, _)) = lean(face, outward, q, v, near, budget, stop)?
                && l.abs() > best.abs()
            {
                best = l;
            }
        }
        Ok(Some(best > FACING))
    }
}

/// `n · v` of `face`'s normal out of the material at the foot of `p` on its surface (in the
/// face's uv box), with the normal; `None` where the foot is farther than `accept` or the
/// surface has no normal there.
fn lean(
    face: Face<'_>,
    outward: Outward,
    p: Point3,
    v: Vec3,
    accept: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Vec3)>, HlrError> {
    let Some(uv) = face.uv_box() else {
        return Ok(None);
    };
    let surface = face.surface();
    let foot = surface
        .invert(p, None, Some(&uv), budget, stop)
        .map_err(|e| HlrError::surface(face.id(), e))?
        .into_foot();
    if foot.distance.is_nan() || foot.distance > accept {
        return Ok(None);
    }
    let Some(n) = surface.normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let s = n.dot(v);
    Ok(Some((
        match outward {
            Outward::Sign(k) => k * s,
            Outward::Sheet => s.abs(),
            Outward::Inside => f64::NEG_INFINITY,
        },
        n.as_vec(),
    )))
}
