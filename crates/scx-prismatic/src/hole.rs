// Written for solidcorex. Apache-2.0.
//! [`hole`]: a simple, counterbored or countersunk hole, by one revolved tool and one
//! subtraction (research 86 §3.1, task `FE6a`; the pin has no hole feature).
//!
//! The hole is measured from a datum plane: `at`'s origin, its `z` axis pointing into the
//! material along the hole's axis. Diameters and depths are measured from that plane. The
//! tool is the hole's profile (radius, height along the axis) revolved about the axis. It is
//! carried back behind the datum plane (its run-on) by continuing its first wall, the
//! counterbore's cylinder or the plain hole's, so the hole meets the entry surface wherever
//! that is, a face tilted to the axis or a curved one included, and the diameters are those
//! on the datum plane. A datum plane inside the body therefore gives that wall continued up to
//! the surface. (The countersink's cone starts at the datum plane.)
//!
//! **How far the run-on goes** (PF3220; SolidCraft's `hole_run_on`, #10695). Only the
//! material the datum sits in is the hole's to cut behind the datum plane, not material
//! across air. Where no face of the body reaches into the run-on's column further than the
//! resolution behind the plane (its faces' certified ranges along the axis and across it say
//! so: SolidCraft's `boxes_apart`), the run-on reaches across the body's box, as before, at
//! no extra Boolean. Otherwise the body is met with the run-on's column (the first
//! wall's cylinder over the box's reach behind the plane) in one Boolean, and the column's
//! lumps are read:
//!
//! - an *entry* lump holds the datum's origin (in it, or on its boundary where the axis goes
//!   into the material there: PF3182): the material the datum sits in, or the entry face's
//!   own rise about the axis where that face is tilted or curved. It is drilled, up to where
//!   it first comes back after air along the axis (PF3181, below);
//! - where the origin lies in the body's air (the axis of a hole already drilled), a lump
//!   whose face on the datum plane closes round the origin (the origin is in that face's
//!   opening) and reaches the first wall all round (its outline is the column's cap circle) is
//!   the entry too: the material the datum would sit in but for a narrower hole. A datum on
//!   the floor of a narrower pocket sits on the body, not in its air, so the pocket's ring is
//!   kept, as a slot's walls are; so is a tube standing on the plane that stops short of the
//!   first wall, whatever lies ahead of the datum;
//! - every other lump is not the hole's (a plate across a gap, a body floating over the
//!   entry face, a wall beside the hole standing on that face). It is kept.
//!
//! With no kept lump the run-on reaches across the box. Otherwise it ends halfway between the
//! highest entry point and the lowest kept one (heights along the axis behind the plane, from
//! the faces' certified ranges, so the entry is wholly inside the tool and the kept lumps
//! wholly outside it); with no entry lump and a kept lump nearer than two resolution zones, it
//! ends on the datum plane. Kept material at or below the entry's top cannot be parted from it
//! by a plane across the axis: [`CutCause::RunOnBlocked`]. SolidCraft cuts such material out
//! of its tools instead; that is not built here.
//!
//! **Re-entry** (PF3181). An entry lump may come back after air inside the column: a wall in
//! the column joining the entry to a plate across a gap, or a bore's far wall joined to the
//! entry round the bore. Its faces' parts whose normal out of the material leans along the
//! axis, toward the plane, have air just below them; the lowest such point past the zone is
//! where the lump comes back, read exactly (a plane leans one way; a cylinder square to the
//! axis and a sphere part their leaning points at their axis's or centre's height). The
//! run-on ends there at most, so what comes back, and all of the lump above that height, is
//! kept. A face of another kind that leans both ways is not read (the lump is drilled whole
//! through it, as before).
//!
//! **Entering** (PF3182). A datum on the body enters it only where the axis goes into the
//! material there: the face through the origin has its normal out of the material leaning
//! against the axis. A datum on a face with its axis pointing out of the material enters
//! nothing; the material behind it is not the hole's, so the tool starts at the datum plane
//! and takes only what lies ahead of it (nothing: [`CutCause::Misses`]). An origin on an edge
//! or a vertex is read as entering, as before.
//!
//! So "a datum plane inside the body" continues the wall up to the surface only where the
//! origin is in material, on it, or in an opening the material on the datum plane closes
//! round. An origin in air that nothing closes round takes no run-on through rising
//! material beside it: a hole on a tilted or curved face, centred on a narrower hole already
//! drilled there, leaves the face's rise above the datum plane standing (the entry face's
//! own rise cannot be told from a wall beside the hole there; PF3220 "Not done (e)").

use std::collections::{BTreeMap, BTreeSet};

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{
    PointClass, box_along, classify_point, face_normal_angle, face_normal_at, face_range_along,
    point_within_face_outline,
};
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, FaceSide, RegionId};
use scx_curve::Curve;
use scx_make::{Turn, revolve};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_record::{ReadError, Record, Sink, Source, WriteError, tags};
use scx_surface::Surface;

use crate::cut::{CutCause, CutError, Order, Quantity, fail, size, span_along, subtract};
use crate::error::Stage;
use crate::exit::Featured;
use crate::params::{Feature, Params};

tags! {
    /// A hole shape's kind, for the parameter record.
    enum ShapeKind: "hole_shape" {
        Simple = 0, "simple";
        Counterbore = 1, "counterbore";
        Countersink = 2, "countersink";
    }
}

tags! {
    /// A hole depth's kind, for the parameter record.
    enum DepthKind: "hole_depth" {
        Blind = 0, "blind";
        Through = 1, "through";
    }
}

/// The hole's walls (lengths in mm, the angle in radians).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Shape {
    /// A cylinder of `diameter`.
    Simple {
        /// The hole's diameter.
        diameter: f64,
    },
    /// A cylinder of `diameter` with a wider cylinder from the datum plane down to
    /// `bore_depth`, whose floor is a flat annulus.
    Counterbore {
        /// The hole's diameter.
        diameter: f64,
        /// The counterbore's diameter, wider than the hole's.
        bore_diameter: f64,
        /// How deep the counterbore goes, shallower than a blind hole's depth.
        bore_depth: f64,
    },
    /// A cylinder of `diameter` with a cone widening to `sink_diameter` at the datum plane.
    Countersink {
        /// The hole's diameter.
        diameter: f64,
        /// The cone's diameter at the datum plane, wider than the hole's.
        sink_diameter: f64,
        /// The cone's included angle, in `(0, pi)`.
        angle: f64,
    },
}

/// How far the hole goes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Depth {
    /// To a flat floor this far below the datum plane (the full depth, counterbore or
    /// countersink included).
    Blind(f64),
    /// Out of the body's far side.
    Through,
}

/// A hole: where, what shape, how deep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hole {
    /// The datum plane's frame: origin on the hole's axis, `z` along the axis into the
    /// material. The frame's `x` axis places the tool's seam.
    pub at: Frame,
    /// The walls.
    pub shape: Shape,
    /// How far.
    pub depth: Depth,
}

impl Record for Hole {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.at.put(w)?;
        let (kind, sizes) = match self.shape {
            Shape::Simple { diameter } => (ShapeKind::Simple, [diameter, 0.0, 0.0]),
            Shape::Counterbore {
                diameter,
                bore_diameter,
                bore_depth,
            } => (
                ShapeKind::Counterbore,
                [diameter, bore_diameter, bore_depth],
            ),
            Shape::Countersink {
                diameter,
                sink_diameter,
                angle,
            } => (ShapeKind::Countersink, [diameter, sink_diameter, angle]),
        };
        w.tag(kind);
        for v in sizes {
            w.f64(v)?;
        }
        match self.depth {
            Depth::Blind(d) => {
                w.tag(DepthKind::Blind);
                w.f64(d)
            }
            Depth::Through => {
                w.tag(DepthKind::Through);
                w.f64(0.0)
            }
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = Frame::take(r)?;
        let kind = r.tag::<ShapeKind>()?;
        let (a, b, c) = (r.f64()?, r.f64()?, r.f64()?);
        let shape = match kind {
            ShapeKind::Simple => Shape::Simple { diameter: a },
            ShapeKind::Counterbore => Shape::Counterbore {
                diameter: a,
                bore_diameter: b,
                bore_depth: c,
            },
            ShapeKind::Countersink => Shape::Countersink {
                diameter: a,
                sink_diameter: b,
                angle: c,
            },
        };
        let depth = match r.tag::<DepthKind>()? {
            DepthKind::Blind => Depth::Blind(r.f64()?),
            DepthKind::Through => {
                r.f64()?;
                Depth::Through
            }
        };
        Ok(Self { at, shape, depth })
    }
}

impl Params for Hole {
    const FEATURE: Feature = Feature::Hole;
}

/// The profile (radius, height) of the tool from `-lead` to `end`.
fn profile(
    shape: Shape,
    lead: f64,
    end: f64,
    blind: bool,
    floor: f64,
) -> Result<Vec<(f64, f64)>, CutError> {
    let f = Feature::Hole;
    let bad = |c| fail(f, Stage::Params, c);
    match shape {
        Shape::Simple { diameter } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            Ok(vec![(0.0, -lead), (r, -lead), (r, end), (0.0, end)])
        }
        Shape::Counterbore {
            diameter,
            bore_diameter,
            bore_depth,
        } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            let rb = 0.5 * size(f, Quantity::BoreDiameter, bore_diameter, floor)?;
            let cb = size(f, Quantity::BoreDepth, bore_depth, floor)?;
            if rb <= r + floor {
                return Err(bad(CutCause::Order(Order::NotWider)));
            }
            if blind && cb >= end - floor {
                return Err(bad(CutCause::Order(Order::NotShallower)));
            }
            Ok(vec![
                (0.0, -lead),
                (rb, -lead),
                (rb, cb),
                (r, cb),
                (r, end),
                (0.0, end),
            ])
        }
        Shape::Countersink {
            diameter,
            sink_diameter,
            angle,
        } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            let rc = 0.5 * size(f, Quantity::SinkDiameter, sink_diameter, floor)?;
            if !(angle.is_finite() && angle > 0.0 && angle < core::f64::consts::PI) {
                return Err(bad(CutCause::Size {
                    what: Quantity::SinkAngle,
                    value: angle,
                }));
            }
            if rc <= r + floor {
                return Err(bad(CutCause::Order(Order::NotWider)));
            }
            let t = scx_num::fmath::tan(0.5 * angle);
            let cone = (rc - r) / t;
            if !(cone.is_finite() && cone > floor) || (blind && cone >= end - floor) {
                return Err(bad(CutCause::Order(Order::NotShallower)));
            }
            Ok(vec![(0.0, 0.0), (rc, 0.0), (r, cone), (r, end), (0.0, end)])
        }
    }
}

/// `body` with the hole cut: one revolved tool, one subtraction, then the contract.
/// The input is unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`](crate::FeatureError::Op) with a [`CutCause`]: a size that is not
/// finite and above the resolution, a counterbore or countersink not wider than the hole or
/// not shallower than a blind depth, and an angle outside `(0, pi)` at [`Stage::Params`]; an
/// unbounded body at [`Stage::Params`]; the tool's refusal at [`Stage::Make`]; the
/// subtraction's at [`Stage::Boolean`], where a hole that removes nothing is
/// [`CutCause::Misses`]. [`FeatureError::Contract`](crate::FeatureError::Contract) when the
/// result fails the contract.
pub fn hole(body: &Brep, hole: &Hole, cx: &mut Cx<'_>) -> Result<Featured<NoItems>, CutError> {
    let t = tool(body, hole, cx)?;
    subtract(Feature::Hole, body, &t, cx)
}

/// The hole's tool against `body`: the revolved profile, run on behind the datum plane as
/// the module says and, for a through hole, reaching across `body`'s box ahead of it.
/// [`hole`] subtracts it; a pattern unites many.
pub(crate) fn tool(body: &Brep, hole: &Hole, cx: &mut Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::Hole;
    let floor = cx.doc.resolution().zone().mm();
    let (lead, ahead) = span_along(f, body, hole.at.origin(), hole.at.z(), floor)?;
    let (end, blind) = match hole.depth {
        Depth::Blind(d) => (size(f, Quantity::Depth, d, floor)?, true),
        Depth::Through => (ahead, false),
    };
    let points = profile(hole.shape, lead, end, blind, floor)?;
    // The first wall's radius, where the tool runs on behind the datum plane.
    let points = match points.get(1) {
        Some(&(wall, h)) if h < 0.0 => {
            let lead = run_on(body, &hole.at, wall, lead, floor, cx)?;
            profile(hole.shape, lead, end, blind, floor)?
        }
        _ => points,
    };
    revolved(&points, &hole.at, cx)
}

/// The tool of `points` (radius, height along `at`'s z axis) revolved about that axis.
fn revolved(points: &[(f64, f64)], at: &Frame, cx: &mut Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::Hole;
    let segments = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| fail(f, Stage::Make, CutCause::Make(e.into())))?;
    // The revolve turns about its frame's y axis in its x, y plane: y is the hole's axis and
    // x the seam, so z is x cross y, the hole's y axis reversed.
    let (x, y) = (*at.x(), at.y());
    let place = Frame::new(at.origin(), Vec3::from(-y), x)
        .ok_or_else(|| fail(f, Stage::Params, CutCause::Frame))?;
    revolve(&region, &place, Turn::Full, cx)
        .map(|made| made.body)
        .map_err(|e| fail(f, Stage::Make, CutCause::Make(e)))
}

/// How far the tool runs on behind the datum plane `at` (see the module): `lead`, the reach
/// across `body`'s box, where nothing but the datum's own material lies behind the plane
/// within the first wall's `radius`; else halfway from the entry's top to the kept material's
/// lowest point. `zone` is the resolution's.
fn run_on(
    body: &Brep,
    at: &Frame,
    radius: f64,
    lead: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<f64, CutError> {
    let f = Feature::Hole;
    let query = |e| fail(f, Stage::Make, CutCause::Query(e));
    // Heights behind the plane: along -z, from the plane.
    let back = -at.z().as_vec();
    let base = back.dot(at.origin().to_vec());
    let behind = |face: Face<'_>| face_range_along(face, back).map(|r| r - Ivl::from(base));
    // Across the axis: along the frame's x and y, from the axis.
    let (x, y) = (at.x().as_vec(), at.y().as_vec());
    let o = at.origin().to_vec();
    let across =
        |face: Face<'_>, d: Vec3| face_range_along(face, d).map(|r| r - Ivl::from(d.dot(o)));
    let wide = Ivl::new(-radius, radius);
    let mut rises = false;
    for face in body.faces() {
        // A face reaches the column only if its box does (SolidCraft's `boxes_apart`): it
        // rises past the resolution behind the plane, and its ranges across the axis meet
        // the first wall's. Material in the column above the resolution has its exit along
        // the axis's direction on such a face, so faces that fail cannot hold any. The face's
        // stored box is read first; the certified ranges (tighter on a curved face) only
        // where the box does not decide.
        let misses = |r: Ivl| r.hi < wide.lo || wide.hi < r.lo;
        if let Some(bx) = face.bounding_box() {
            let from = |d: Vec3| box_along(bx, d) - Ivl::from(d.dot(o));
            if from(back).hi <= zone || misses(from(x)) || misses(from(y)) {
                continue;
            }
        }
        if behind(face).map_err(query)?.hi <= zone
            || misses(across(face, x).map_err(query)?)
            || misses(across(face, y).map_err(query)?)
        {
            continue;
        }
        rises = true;
        break;
    }
    if !rises {
        return Ok(lead);
    }
    // perf: one Boolean of the body with the run-on's column, and a range read per face of
    // the result, on every hole whose body reaches into the column behind its datum plane
    // (PF3220; +6.7% on the slanted-hole test).
    let column = revolved(
        &[(0.0, -lead), (radius, -lead), (radius, 0.0), (0.0, 0.0)],
        at,
        cx,
    )?;
    let met = boolean(body, &column, BooleanOp::Intersect, cx)
        .map_err(|e| fail(f, Stage::Make, CutCause::Boolean(e)))?
        .body;
    let mut budget = cx.budget();
    let mut entry: BTreeSet<RegionId> =
        match classify_point(&met, at.origin(), &mut budget, cx.stop).map_err(query)? {
            PointClass::In(r) => BTreeSet::from([r]),
            // On the lumps' boundary: theirs only where the axis goes into the material
            // there (PF3182).
            PointClass::On(e) if enters(body, at, cx)? => lumps_at(&met, e),
            // A class this crate does not read places the origin in no lump.
            _ => BTreeSet::new(),
        };
    entry.retain(|&r| met.lumps().any(|l| l == r));
    let mut spans = Vec::new();
    // Each face's heights, read once: for the spans and for re-entries.
    let mut heights = BTreeMap::new();
    for lump in met.lumps() {
        let Some(region) = met.region(lump) else {
            continue;
        };
        let mut span: Option<Ivl> = None;
        for shell in region.shells() {
            for (face, _) in shell.faces() {
                let r = behind(face).map_err(query)?;
                heights.insert(face.id(), r);
                span = Some(span.map_or(r, |s| Ivl::new(s.lo.min(r.lo), s.hi.max(r.hi))));
            }
        }
        if let Some(span) = span {
            spans.push((lump, span));
        }
    }
    // The entry's top, the kept lumps' lowest point and the lowest re-entry (PF3181): an
    // entry lump that comes back after air is drilled only up to where it first does.
    let parted = |entry: &BTreeSet<RegionId>, cx: &mut Cx<'_>| {
        let (mut top, mut low, mut back_at) = (0.0_f64, f64::INFINITY, f64::INFINITY);
        for (lump, span) in &spans {
            if entry.contains(lump) {
                let again = reentry(&met, *lump, &heights, at, zone, cx)?;
                if let Some(u) = again {
                    back_at = back_at.min(u);
                }
                top = top.max(again.map_or(span.hi, |u| span.hi.min(u)));
            } else {
                low = low.min(span.lo);
            }
        }
        Ok::<_, CutError>((top, low, back_at))
    };
    let (mut top, mut low, mut back_at) = parted(&entry, cx)?;
    if entry.is_empty() && low.is_finite() && low - top <= 2.0 * zone {
        // The origin is in no lump. If it is in the body's air and material on the datum
        // plane closes round it (the axis of a hole already drilled), that material is the
        // datum's: see the module.
        entry = enclosing(body, &met, at, radius, zone, cx)?;
        (top, low, back_at) = parted(&entry, cx)?;
    }
    let reach = if !low.is_finite() {
        lead
    } else if low - top > 2.0 * zone {
        0.5 * (top + low)
    } else if entry.is_empty() {
        return Ok(0.0);
    } else {
        return Err(fail(f, Stage::Make, CutCause::RunOnBlocked));
    };
    // A re-entry below another entry lump's top: no plane parts them.
    if back_at < top {
        return Err(fail(f, Stage::Make, CutCause::RunOnBlocked));
    }
    Ok(reach.min(back_at))
}

/// Whether the hole's axis goes into `body`'s material at the datum's origin, which lies on
/// the boundary of the body met with the run-on's column (PF3182): the origin is inside the
/// material, or on a face whose normal out of the material leans against the axis. A datum
/// on a face with its axis pointing out of the material enters nothing there, so the
/// material behind it is not the hole's. An origin on an edge or a vertex is read as
/// entering, as before (its faces' normals there are not read).
fn enters(body: &Brep, at: &Frame, cx: &mut Cx<'_>) -> Result<bool, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    Ok(
        match classify_point(body, o, &mut budget, cx.stop).map_err(query)? {
            PointClass::In(r) => body.region(r).is_some_and(scx_brep::Region::is_solid),
            PointClass::On(Entity::Face(face)) => {
                face_normal_at(body, face, o, &mut budget, cx.stop)
                    .map_err(query)?
                    // No normal there (a pole, an apex): read as entering, as before.
                    .is_none_or(|n| n.dot(at.z().as_vec()) < 0.0)
            }
            _ => true,
        },
    )
}

/// The least height behind the datum plane, past the resolution's `zone`, at which `lump` of
/// `met` (the body met with the run-on's column) comes back after air along the axis
/// (PF3181): the lowest point of its faces' parts whose normal out of the material leans
/// along the axis, toward the plane, so that air lies just below them inside the column.
/// `None` where it never does: every line along the axis meets the lump in one stretch from
/// the plane, and the whole lump is the entry's.
fn reentry(
    met: &Brep,
    lump: RegionId,
    heights: &BTreeMap<FaceId, Ivl>,
    at: &Frame,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, CutError> {
    let Some(region) = met.region(lump) else {
        return Ok(None);
    };
    let mut least: Option<f64> = None;
    for shell in region.shells() {
        for (face, _) in shell.faces() {
            let Some(&h) = heights.get(&face.id()) else {
                continue;
            };
            if let Some(u) = underside(met, face, h, at, zone, cx)? {
                least = Some(least.map_or(u, |l| l.min(u)));
            }
        }
    }
    Ok(least)
}

/// The lowest height behind the datum plane, past `zone`, of `face`'s points whose normal
/// out of the material leans along the axis (`z`, toward the plane): air lies just below
/// them. Exact by the surface's form where the part is not the whole face: a plane leans
/// one way; a cylinder square to the axis or a sphere parts its leaning points at the
/// height of its axis or centre (above it for a bore or a cavity, below for a rod or a
/// ball). A face whose lean over its height stays within `zone` across the axis does not
/// lean (a wall along the axis). Any other face counts only if its normals are proved to
/// lean along the axis all over (a proved angle interval); one that leans both ways is not
/// read (the lump is drilled whole through it, as before).
fn underside(
    met: &Brep,
    face: Face<'_>,
    h: Ivl,
    at: &Frame,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let z = at.z().as_vec();
    let o = at.origin().to_vec();
    // `h`: the face's heights behind the plane (along -z, from it).
    if h.hi <= zone {
        return Ok(None);
    }
    // The normal out of the material is the surface's along its sense, reversed where the
    // face's front is the material.
    let out = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    // How far across the axis a lean of sine `s` toward the plane reaches over the face's
    // height: within the zone it is no overhang.
    let overhangs = |s: f64| s > 0.0 && (h.hi - h.lo) * s > zone * (1.0 - s * s).sqrt();
    // The height of an axis or a centre `c` along unit `a` over the face, from the plane.
    let parting = |c: Vec3, a: Option<Vec3>| -> Result<Ivl, CutError> {
        let base = Ivl::from(-z.dot(c - o));
        Ok(match a {
            Some(a) => {
                let t = face_range_along(face, a).map_err(query)? - Ivl::from(a.dot(c));
                base + Ivl::from(-z.dot(a)) * t
            }
            None => base,
        })
    };
    // A convex (`radial` out of the material) round surface leans toward the plane below
    // its parting height, a concave one above it.
    let round = |p: Ivl, radial: f64| {
        if radial > 0.0 {
            (p.lo > zone && h.lo < p.lo - zone).then_some(h.lo.max(zone))
        } else {
            (h.hi > p.hi + zone).then_some(h.lo.max(p.lo).max(zone))
        }
    };
    match face.surface() {
        Surface::Plane(p) => {
            let s = p.normal(Point2::new(0.0, 0.0)).as_vec().dot(z) * out;
            return Ok(overhangs(s).then_some(h.lo.max(zone)));
        }
        Surface::Cylinder(c) => {
            // Its normals are square to its axis, so they lean toward the plane by at most
            // the sine of the axis's angle to the hole's (none for a wall along the axis,
            // as the run-on column's own).
            let a = c.frame().z().as_vec();
            let az = a.dot(z);
            if !overhangs((1.0 - az * az).max(0.0).sqrt()) {
                return Ok(None);
            }
            let p = parting(c.frame().origin().to_vec(), Some(a))?;
            if p.hi - p.lo <= zone {
                return Ok(round(p, out * c.sense().sign()));
            }
        }
        Surface::Sphere(c) => {
            let p = parting(c.frame().origin().to_vec(), None)?;
            return Ok(round(p, out * c.sense().sign()));
        }
        _ => {}
    }
    let mut budget = cx.budget();
    let Some([lo, hi]) =
        face_normal_angle(met, face.id(), z, &mut budget, cx.stop).map_err(query)?
    else {
        return Ok(None);
    };
    let lean = scx_num::fmath::cos(lo);
    Ok((hi < FRAC_PI_2 && overhangs(lean)).then_some(h.lo.max(zone)))
}

/// The lumps of `met` (the body met with the run-on's column) that close round the datum's
/// origin on the datum plane, where that origin lies in `body`'s air: a lump with a face on
/// the plane (within the resolution's `zone` of it) whose outline holds the origin, so the
/// origin is in one of that face's openings, and whose outline is the column's cap circle
/// (every outer edge a circle of the first wall's `radius` about the axis), so the face
/// reaches the first wall all round. Empty where the origin is in or on `body`.
fn enclosing(
    body: &Brep,
    met: &Brep,
    at: &Frame,
    radius: f64,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<RegionId>, CutError> {
    let query = |e| fail(Feature::Hole, Stage::Make, CutCause::Query(e));
    let mut budget = cx.budget();
    let o = at.origin();
    let in_air = match classify_point(body, o, &mut budget, cx.stop).map_err(query)? {
        PointClass::In(r) => body.region(r).is_some_and(|r| !r.is_solid()),
        // On the body, or a class this crate does not read: not in its air.
        _ => false,
    };
    let mut found = BTreeSet::new();
    if !in_air {
        return Ok(found);
    }
    let n = at.z().as_vec();
    let base = n.dot(o.to_vec());
    let tol = Length::from_mm(zone);
    for lump in met.lumps() {
        let Some(region) = met.region(lump) else {
            continue;
        };
        'faces: for shell in region.shells() {
            for (face, _) in shell.faces() {
                let r = face_range_along(face, n).map_err(query)? - Ivl::from(base);
                if r.lo < -zone || r.hi > zone {
                    continue;
                }
                // A tube or a boss standing on the plane that stops short of the first wall
                // is not the material the datum would sit in: material ahead of the datum
                // decides nothing about it (PF3220 review 2: E2b, E3).
                if !reaches_wall(face, at, radius, zone) {
                    continue;
                }
                let held = point_within_face_outline(met, face.id(), o, tol, &mut budget, cx.stop)
                    .map_err(query)?;
                if held.is_some() {
                    found.insert(lump);
                    break 'faces;
                }
            }
        }
    }
    Ok(found)
}

/// Whether `face`'s outer loop is the column's cap: every edge of it a circle of the first
/// wall's `radius` about the datum's axis (within `zone`), so the face reaches the wall all
/// round.
fn reaches_wall(face: Face<'_>, at: &Frame, radius: f64, zone: f64) -> bool {
    let Some(outer) = face.loops().next() else {
        return false;
    };
    let (o, n) = (at.origin().to_vec(), at.z().as_vec());
    let mut any = false;
    for u in outer.uses() {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = u.edge().shape()
        else {
            return false;
        };
        let d = c.frame().origin().to_vec() - o;
        let off_axis = (d - n * d.dot(n)).length();
        if (c.radius().mm() - radius).abs() > zone || off_axis > zone || d.dot(n).abs() > zone {
            return false;
        }
        any = true;
    }
    any
}

/// The lumps of `body` with `e` on their boundary.
fn lumps_at(body: &Brep, e: Entity) -> BTreeSet<RegionId> {
    let faces: Vec<_> = match e {
        Entity::Face(x) => vec![x],
        Entity::Edge(x) => body
            .edge(x)
            .into_iter()
            .flat_map(|x| x.fins().map(|fin| fin.face))
            .collect(),
        Entity::Vertex(x) => body
            .vertex(x)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
            .flat_map(|x| x.fins().map(|fin| fin.face))
            .collect(),
        _ => Vec::new(),
    };
    faces
        .into_iter()
        .filter_map(|x| body.face(x))
        .flat_map(|face| [FaceSide::Front, FaceSide::Back].map(|side| face.shell(side).region()))
        .map(scx_brep::Region::id)
        .collect()
}
