// Written for solidcorex. Apache-2.0.
//! A closed spline extrusion's chart in an inward shell's cavity, where an axial bore grows
//! across its seam (the pin's `offset_executive/spline_seams.rs`, #29718, SolidCraft #29686;
//! row PF3906).
//!
//! A blind bore parallel to the rulings of a closed spline wall can break through the wall
//! at the wall's seam: above the bore's floor the edge there is the wall's and the bore's,
//! below it both uses of the seam are the wall's alone. Inward, the bore grows by the wall
//! and the wall moves in; where the inward parallel of the seam's ruling falls inside the
//! grown bore, the seam's end and the walls' intersection no longer meet at one vertex, and
//! the face-by-face offset changes topology. The cavity's source (only that: the Boolean or
//! the direct writer keeps the body's own chart for the outer skin) has its seam moved
//! ([`scx_brep::seam::turn_seam`]) to the middle of the widest run of whole knot spans that
//! are proved clear of every grown bore.
//!
//! **Which walls.** A face not open, on a closed B-spline (a NURBS net closed in `u` only, or
//! the extrusion of a closed B-spline generator: [`closed_spline`]), with a seam edge (one
//! edge it uses twice), that is a linear extrusion along `v` (its net of degree 1 across, one
//! translation for every pair across it, compared exactly: [`NurbsSurface::extrusion_axis`]).
//! Every face across its other edges is a plane square to the extrusion, or a circular
//! cylinder along it, not open, whose inset grows (a bore). Anything else keeps the chart.
//!
//! **The trigger.** At the seam's ruling (`u` at the domain's start, `v` at its middle) the
//! wall's point `p` is at least the bore's radius from some bore's axis, less the zone, and
//! its inward parallel `q = p + t n` (the unit normal into the material) is within that
//! bore's grown radius less the zone.
//!
//! **The proof.** A Bézier patch of the net lies in the convex hull of its control points
//! ([`NurbsSurface::hulls`]: certified boxes, nothing sampled), and the distance from an
//! axis is the length of the linear image `(x - o) x a`, so a patch whose every control
//! box's image clears the grown radius plus the wall plus the zone (interval arithmetic,
//! rounded outward) holds no point the wall's parallel could carry into the grown bore. A
//! `u` span is clear where every patch over it is. The new seam is the middle of the widest
//! run of clear spans; a run does not wrap past the domain's start (the old seam is in the
//! bore's band there, so no clear run reaches it).
//!
//! A face no placement is proved for, or whose turn the writer refuses, keeps its chart: the
//! offset then runs on it as before and any refusal is its own. Nothing is retried.
//!
//! Upstream: none. Bounded walks of the faces, their edges and the net's knot spans.

use scx_brep::op::Cx;
use scx_brep::seam::{Gap, SeamRoom, closed_spline, turn_seam};
use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Surface};

/// A bore beside the wall: a cylinder along the extrusion, with its radius before and after
/// the inward offset.
struct Bore {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    inset_radius: f64,
}

/// `[x, y, z]` as intervals.
type Box3 = [Ivl; 3];

/// A lower bound on the length of `b`: each coordinate's least magnitude, squared and
/// summed in interval arithmetic.
fn least_norm(b: Box3) -> f64 {
    let sq = b
        .map(|c| {
            let m = Ivl::from(c.mig());
            m * m
        })
        .into_iter()
        .fold(Ivl::from(0.0), |a, x| a + x);
    sq.sqrt().lo
}

impl Bore {
    /// `(p - o) x a`: its length is `p`'s distance from the axis.
    fn transverse(&self, p: Box3) -> Box3 {
        let [ox, oy, oz] = self.origin.to_array().map(Ivl::from);
        let [x, y, z] = [p[0] - ox, p[1] - oy, p[2] - oz];
        let [ax, ay, az] = self.axis.to_array().map(Ivl::from);
        [y * az - z * ay, z * ax - x * az, x * ay - y * ax]
    }

    /// The distance of the point `p` from the axis, as computed (a trigger, not a proof).
    fn distance(&self, p: Point3) -> f64 {
        (p - self.origin).cross(self.axis).length()
    }

    /// Whether every one of `points` (control boxes of a patch) is further from the axis
    /// than the grown radius, the wall and `zone`: the patch's convex hull then is too.
    fn clears(&self, points: &[Box3], t: f64, zone: f64) -> bool {
        let clearance = (Ivl::from(self.inset_radius) + Ivl::from(t) + Ivl::from(zone)).hi;
        points
            .iter()
            .all(|&p| least_norm(self.transverse(p)) > clearance)
    }
}

/// The extrusion direction of a wall extruded along `v`, as a unit vector; `None` for any
/// other surface. The net must be one, exactly ([`NurbsSurface::extrusion_axis`]), so the
/// wall's normal and distance from an axis along it are constant along each ruling.
fn extrusion_along_v(surface: &Surface, net: &NurbsSurface<3>) -> Option<Vec3> {
    match surface {
        Surface::Nurbs(_) => {}
        Surface::Procedural(p) if matches!(p.definition(), Definition::Extrusion(_)) => {}
        _ => return None,
    }
    if net.degree(ParamAxis::V) != 1 || net.degree(ParamAxis::U) == 1 {
        return None;
    }
    net.extrusion_axis()
}

/// The unit normal of `face` into its material at `uv`; `None` for a face with solid on both
/// sides or none, or no normal there.
fn into_material(face: Face<'_>, uv: Point2) -> Option<Vec3> {
    let solid = |side| face.shell(side).region().is_solid();
    let n = face.surface().normal(uv, [Approach::Above; 2])?.as_vec();
    // Along the natural normal the material lies on the front side (`faces::offsets_by`).
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some(n),
        (false, true) => Some(-n),
        _ => None,
    }
}

/// The bore `face` is, grown by the wall `t`: a cylinder along `axis` whose inward offset
/// grows its radius; `None` otherwise.
fn bore(face: Face<'_>, axis: Vec3, t: f64) -> Option<Bore> {
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    let z = c.frame().z().as_vec();
    if z.cross(axis).length() > EFF_ZERO {
        return None;
    }
    let solid = |side| face.shell(side).region().is_solid();
    // The inward offset moves the face `t` into the material: along the natural normal by
    // `t` where the front is solid, by `-t` where the back is (`faces::offsets_by`).
    let along = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => t,
        (false, true) => -t,
        _ => return None,
    };
    let (inset, _) = c.offset(Length::from_mm(along)).ok()?;
    let (radius, inset_radius) = (c.radius().mm(), inset.radius().mm());
    (inset_radius > radius).then_some(Bore {
        origin: c.frame().origin(),
        axis: z,
        radius,
        inset_radius,
    })
}

/// The `u` of the middle of the widest run of whole knot spans of `net` proved clear of
/// every bore (module docs); `None` where no span is.
fn clear_ruling(net: &NurbsSurface<3>, bores: &[Bore], t: f64, zone: f64) -> Option<f64> {
    let hulls = net.hulls()?;
    // Each u span, with whether every patch over it clears.
    let mut spans: Vec<(f64, f64, bool)> = Vec::new();
    for k in 0.. {
        let Some(h) = hulls.get(k) else { break };
        let uv = h.uv();
        let clear = bores.iter().all(|b| b.clears(h.points(), t, zone));
        match spans
            .iter_mut()
            .find(|s| s.0 == uv.x_min() && s.1 == uv.x_max())
        {
            Some(s) => s.2 &= clear,
            None => spans.push((uv.x_min(), uv.x_max(), clear)),
        }
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut run: Option<f64> = None;
    let mut best: Option<(f64, f64)> = None;
    for &(lo, hi, clear) in &spans {
        if !clear {
            run = None;
            continue;
        }
        let from = *run.get_or_insert(lo);
        if best.is_none_or(|(a, b)| hi - from > b - a) {
            best = Some((from, hi));
        }
    }
    best.map(|(a, b)| a + 0.5 * (b - a))
}

/// The turn that moves `face`'s seam clear of the bores beside it, as a share of its period;
/// `None` where none is proved or none is needed (module docs).
fn placement(body: &Brep, face: Face<'_>, open: &[FaceId], t: f64) -> Option<f64> {
    let surface = face.surface();
    let (net, period) = closed_spline(surface)?;
    let mut seam = false;
    let mut sides: Vec<FaceId> = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        if e.fins().all(|fin| fin.face == face.id()) {
            seam |= e.fins().count() == 2;
        } else {
            for g in e.fins().map(|fin| fin.face) {
                if g != face.id() && !sides.contains(&g) {
                    sides.push(g);
                }
            }
        }
    }
    if !seam {
        return None;
    }
    let axis = extrusion_along_v(surface, &net)?;
    let mut bores = Vec::new();
    for g in sides {
        let side = body.face(g)?;
        match side.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().cross(axis).length() <= EFF_ZERO => {}
            Surface::Cylinder(_) if !open.contains(&g) => bores.push(bore(side, axis, t)?),
            _ => return None,
        }
    }
    if bores.is_empty() {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let v = net.domain().y_min() + 0.5 * (net.domain().y_max() - net.domain().y_min());
    let uv = Point2::new(period.min(), v);
    let p = surface.point(uv);
    let q = p + into_material(face, uv)? * t;
    let crossed = bores
        .iter()
        .any(|b| b.distance(p) >= b.radius - zone && b.distance(q) < b.inset_radius - zone);
    if !crossed {
        return None;
    }
    let u = clear_ruling(&net, &bores, t, zone)?;
    let by = (u - period.min()) / period.length();
    (by > 0.0 && by < 1.0).then_some(by)
}

/// `body` with the seam of each closed spline wall that an inward wall `t` (positive) would
/// carry into a grown bore moved clear of every bore (module docs); `None` where no seam
/// moves. Chosen up front from the faces' closed forms, before anything is offset.
pub(crate) fn clear_crossed_seams(
    body: &Brep,
    open: &[FaceId],
    t: f64,
    cx: &Cx<'_>,
) -> Option<Brep> {
    let mut draft = None;
    let mut moved = false;
    for face in body.faces() {
        if open.contains(&face.id()) {
            continue;
        }
        let Some(by) = placement(body, face, open, t) else {
            continue;
        };
        let room = SeamRoom::Turn {
            by,
            gap: Gap::WHOLE,
        };
        // A refused turn leaves the draft as it was: the face keeps its chart (as the pin's
        // `turn_on_copy`, whose edit stands only where its rebuilt trims pass).
        moved |= turn_seam(
            draft.get_or_insert_with(|| body.edit()),
            face.id(),
            &room,
            cx.doc,
        )
        .is_ok();
    }
    if !moved {
        return None;
    }
    let (made, _) = draft?.finish(cx.doc).ok()?;
    Some(made)
}
