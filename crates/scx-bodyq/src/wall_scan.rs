// Written for solidcorex. Apache-2.0.
//! [`wall_scan`]: whether a plate can sit flat on a body's face, and what a bolt hole square to
//! that face would pass through (the pin's `solidcore_ops::wall_scan`, #26292, Weldments
//! end-plate mating). Rays along the face's inward normal through points of its plane, each
//! answered on the B-rep by this crate's queries: which face the ray enters by ([`pick`]), how
//! that face bends ([`principal_curvatures`]), where the material it enters ends and on what
//! face ([`outward_normal`]), and whether the space after a wall is a tube's enclosed hollow.
//! Along scan lines the places where the answer changes are found by bisection to
//! [`WALL_LINE_TOLERANCE`].
//!
//! **The pin's route, ported whole.** Every step, cap and constant is the pin's
//! (`wall_scan.rs`, its `Probe` reads in `probe.rs`); the pin's constants keep their values and
//! are named as the pin names them. The reads the pin's probe made of its own kernel are this
//! crate's: a ray's face hits are [`pick`]'s faces within the body's zone of the ray (the pin's
//! `face_hits`, whose rules [`pick`] follows); a face's box is the inner box of
//! [`tight_boxes_charged`] (the pin's tight face box); a point within a face's outline is
//! [`point_within_face_outline`] and on a face [`point_on_face`].
//!
//! **Refusals and failures.** A query outside the pin's caps is refused
//! ([`BodyqRefusal::WallQuery`]); a number not finite, a face the body does not have, or `x`
//! and `y` along one line likewise. Where the pin read a probe's `None` as "no answer here" (a
//! hit whose face gives no outward normal is passed over, a face with no curvature there is not
//! flat, an outline that cannot say falls back to rays along the plane), a refusal of the read
//! is that "no answer"; a read that runs out of budget, is cancelled, is unsupported on the face
//! or fails is the scan's error, never a verdict.
//!
//! **Work.** One budget for the whole scan; each ray is one [`pick`]. [`WallScan::rays`] counts
//! them (the pin's `Probe::rays`).

use std::collections::HashMap;

use scx_algo::geom::line::line_plane_intersect;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Entity, EntityKind, FaceId};
use scx_forms::curves::selection_normal;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::curvature::principal_curvatures;
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::pick::pick;
use crate::reads::{face_uv, outward_normal, point_on_face, point_within_face_outline};
use crate::tight::tight_boxes_charged;

/// The most points one query judges (the pin's `MAX_POINTS`).
pub const WALL_MAX_POINTS: usize = 4096;
/// The most scan lines one query takes (the pin's `MAX_LINES`).
pub const WALL_MAX_LINES: usize = 256;
/// The most faces one query's mating face has (the pin's `MAX_FACES`).
pub const WALL_MAX_FACES: usize = 64;
/// The deepest a query looks past the face, mm (the pin's `MAX_REACH`).
pub const WALL_MAX_REACH: f64 = 2000.0;
/// The cosine of a 14% slope, `1 / sqrt(1 + 0.14²)`: a wall's far face tilted up to this from
/// the face's plane is still a wall a plate's bolts can pass (taper washers take the slope).
pub const TAPER_COS: f64 = 0.990_341_746_674_330_2;
/// The cosine below which a far face is sloped, not parallel (the pin's `PARALLEL_COS`).
const PARALLEL_COS: f64 = 0.999_999_999;
/// The cosine below which a hit is a graze: the ray neither enters nor leaves there.
const GRAZE_COS: f64 = 1e-9;
/// The curvature (1/mm) at or below which a face is flat (the pin's `FLAT_CURVATURE`).
const FLAT_CURVATURE: f64 = 1e-6;
/// How closely a scan line's boundaries are bisected, mm (drawing precision): the body's zone
/// when that is coarser (the pin's `LINE_TOLERANCE`).
pub const WALL_LINE_TOLERANCE: f64 = 0.01;
/// The segments each scan line is sampled in before its boundaries are bisected.
const LINE_SEGMENTS: usize = 64;
/// The most bisection steps per boundary.
const BISECTION_STEPS: usize = 64;
/// The most boundaries looked for between two samples of a scan line.
const BOUNDARIES_PER_SEGMENT: usize = 8;
/// The most hits one ray reads.
const MAX_HITS: usize = 256;
/// The rays across the face's box, each way, that look for its back faces.
const BACK_GRID: usize = 12;
/// The least length of a direction a cosine is read from (the pin's `direction_cosine`).
const COSINE_LENGTH: f64 = 1e-9;

/// What [`wall_scan`] is asked: points and lines in the plane of the body's mating face.
#[derive(Clone, Debug, PartialEq)]
pub struct WallQuery {
    /// The mating face: one face, or coplanar faces of the body (an I-section's two flange
    /// toes); at least one and at most [`WALL_MAX_FACES`].
    pub faces: Vec<FaceId>,
    /// A point on the face's plane: the plane's coordinates start there.
    pub origin: Point3,
    /// Unit, in the face's plane.
    pub x: Vec3,
    /// Unit, in the face's plane; `z = x × y` points into the member.
    pub y: Vec3,
    /// The member's axis: the tube test runs in the plane square to it.
    pub section_axis: Vec3,
    /// How deep to look past the face (above zero, at most [`WALL_MAX_REACH`]).
    pub reach: Length,
    /// How far in front of the plane material counts as proud (at most [`WALL_MAX_REACH`]).
    pub front: Length,
    /// The plane points to judge (hole centres and rims, the plate's region); at most
    /// [`WALL_MAX_POINTS`].
    pub points: Vec<Point2>,
    /// The scan segments, from their first point to their second; at most
    /// [`WALL_MAX_LINES`].
    pub lines: Vec<(Point2, Point2)>,
}

/// What a ray along `z` through one point of the plane meets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WallVerdict {
    /// It enters by the face and passes one wall (or, for a tube, a wall, the enclosed hollow
    /// and one more wall), whose far faces are parallel to the plane within a 14% slope.
    Flat,
    /// It enters by a concave curved face: a root radius (material outside its circle).
    RootRadius,
    /// It enters by a convex curved face: a corner radius.
    CornerRadius,
    /// It enters by the face, but the material goes on past the wall's back face (a web, a
    /// stiffener), or ends on a face that is not parallel to the plane within a 14% slope.
    Behind,
    /// It misses the face, outside its outer boundary.
    Off,
    /// It misses the face inside its outer boundary: one of its holes.
    Open,
    /// Material stands in front of the plane, within `front`.
    Proud,
}

/// Where a scan line's verdict starts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallRun {
    /// Where the run starts along its line, 0 at the line's first point and 1 at its second.
    pub from: f64,
    /// The verdict from there to the next run.
    pub verdict: WallVerdict,
}

/// What [`wall_scan`] found.
#[derive(Clone, Debug, PartialEq)]
pub struct WallScan {
    /// The first wall's thickness at the plane's origin: the distance along `z` from the plane
    /// to the nearest back face there (a taper's, measured at the origin). A back face is a
    /// planar face of the body facing `z` within a 14% slope, behind the face and overlapping
    /// it in the plane. Zero when the face has no back face.
    pub thickness: Length,
    /// A second wall across an enclosed hollow: the member is a tube.
    pub tube: bool,
    /// The back face nearest the origin slopes (up to 14%): taper washers.
    pub taper: bool,
    /// One verdict per query point.
    pub points: Vec<WallVerdict>,
    /// Per query point, how deep a [`WallVerdict::Flat`] ray leaves the member (the first
    /// wall's back face, or for a tube the far wall's outside), from the plane; zero for any
    /// other verdict.
    pub exits: Vec<Length>,
    /// One list per query line, its runs in order along it.
    pub lines: Vec<Vec<WallRun>>,
    /// How many rays the scan cast (the pin's `Probe::rays`).
    pub rays: usize,
}

/// What a ray along `z` through each of `q`'s points and along each of `q`'s lines meets in
/// `body`: per point a [`WallVerdict`], per line the runs where its verdict holds (boundaries
/// bisected to [`WALL_LINE_TOLERANCE`]), the first wall's thickness and whether the member is
/// a tube or its wall tapers. The wall is the body's own: a ray that enters by the face is
/// [`WallVerdict::Flat`] when its material ends on the face's nearest back face there (a planar
/// face facing `z` within a 14% slope, behind the face and overlapping it in the plane, found by
/// a grid of rays across the face), and [`WallVerdict::Behind`] when it goes on past it. The
/// reading is conservative: a wall thicker than the nearest back face's plane, extended to the
/// point (a stepped wall, a pad behind), reads Behind. The pin's `wall_scan`.
///
/// # Errors
///
/// - [`BodyqError::Refused`]: a number not finite ([`NotFinite`](BodyqRefusal::NotFinite)), a
///   face the body does not have ([`NoEntity`](BodyqRefusal::NoEntity)), `x` and `y` along
///   one line ([`NoDirection`](BodyqRefusal::NoDirection)), a query past the caps
///   ([`WallQuery`](BodyqRefusal::WallQuery)).
/// - A ray, face box, normal, curvature or outline read that fails other than by refusing: as
///   [`pick`] and the reads give it (Unsupported, Exhausted, Cancelled, Defect).
pub fn wall_scan(
    body: &Brep,
    q: &WallQuery,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<WallScan, BodyqError> {
    let mut p = Probe {
        body,
        budget,
        stop,
        scratch: Scratch::new(),
        rays: 0,
    };
    let mut f = frame(body, q)?;
    f.backs = backs(&mut p, &mut f)?;
    // the faces the back faces' rays met: where every line starts from
    let met = f.planes.clone();
    let wall = nearest_back(&f, f.origin);
    let thickness = wall.map_or(0.0, |(d, _)| d);
    let taper = wall.is_some_and(|(_, b)| b.cos < PARALLEL_COS);
    let mut tube = false;
    let mut points = Vec::with_capacity(q.points.len());
    let mut exits = Vec::with_capacity(q.points.len());
    for &at in &q.points {
        let c = column(&mut p, &mut f, at)?;
        tube |= c.tube;
        points.push(c.verdict);
        exits.push(Length::from_mm(c.exit));
    }
    let mut lines = Vec::with_capacity(q.lines.len());
    for &line in &q.lines {
        // each line its own: the hollows and faces the points or the lines before it met decide
        // nothing of it, so lines scanned in any grouping read alike
        f.planes.clone_from(&met);
        f.hollows.clear();
        lines.push(runs(&mut p, &mut f, line, &mut tube)?);
    }
    Ok(WallScan {
        thickness: Length::from_mm(thickness),
        tube,
        taper,
        points,
        exits,
        lines,
        rays: p.rays,
    })
}

/// The body's reads one scan makes (the pin's `Probe`), under the scan's one budget.
struct Probe<'a> {
    body: &'a Brep,
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The face boxes' memo.
    scratch: Scratch,
    /// The rays cast.
    rays: usize,
}

/// Where a ray met a face (the pin's `ProbeHit`).
struct Hit {
    face: FaceId,
    point: Point3,
    distance: f64,
}

/// `r`, a refusal read as no answer (the pin's probe `None`); any other error is the scan's.
fn answer<T>(r: Result<T, BodyqError>) -> Result<Option<T>, BodyqError> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(BodyqError::Refused(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

impl Probe<'_> {
    /// The body's zone, mm (the pin's `zone_tolerance`).
    fn zone(&self) -> f64 {
        self.body.resolution().zone().mm()
    }

    /// Where the ray from `origin` along `direction` crosses or touches the body's faces,
    /// nearest first: [`pick`]'s faces within the body's zone of the ray (the pin's
    /// `ray_hits`, its `face_hits`).
    fn ray_hits(&mut self, origin: Point3, direction: Vec3) -> Result<Vec<Hit>, BodyqError> {
        self.rays = self.rays.saturating_add(1);
        let zone = self.body.resolution().zone();
        let picked = pick(
            self.body,
            origin,
            direction,
            EntityKind::Face,
            zone,
            self.budget,
            self.stop,
        )?;
        let mut hits: Vec<Hit> = picked
            .into_iter()
            .filter(|h| h.distance <= zone.mm())
            .filter_map(|h| match h.entity {
                Entity::Face(face) => Some(Hit {
                    face,
                    point: h.at,
                    distance: h.depth,
                }),
                _ => None,
            })
            .collect();
        hits.sort_by(|a, b| a.distance.total_cmp(&b.distance));
        Ok(hits)
    }

    /// The unit normal of `face` at `p`, out of the material, `p` taken onto the face within
    /// the zone; `None` for a point farther off, a face with material on both sides or a point
    /// with no normal (the pin's `outward_normal`).
    fn outward_normal(&mut self, face: FaceId, p: Point3) -> Result<Option<Vec3>, BodyqError> {
        let Some(foot) = answer(face_uv(self.body, face, p, self.budget, self.stop))? else {
            return Ok(None);
        };
        if foot.gap.mm() > self.zone() {
            return Ok(None);
        }
        Ok(answer(outward_normal(self.body, face, foot.uv))?.flatten())
    }

    /// Whether `face` lies on a plane (the pin's `planar`).
    fn planar(&self, face: FaceId) -> bool {
        self.body
            .face(face)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    }

    /// The inner tight box of `face` (the pin's `face_box`, its tight face box).
    fn face_box(&mut self, face: FaceId) -> Result<scx_num::extent3d::Extent3d, BodyqError> {
        tight_boxes_charged(
            self.body,
            Entity::Face(face),
            &mut self.scratch,
            self.budget,
            self.stop,
        )
        .map(|b| b.inner)
    }

    /// The principal curvatures `(k1, k2)` of `face` where `p` drops on it, convex positive
    /// against its outward normal; `None` where the face gives none (the pin's
    /// `principal_curvatures`).
    fn principal_curvatures(
        &mut self,
        face: FaceId,
        p: Point3,
    ) -> Result<Option<(f64, f64)>, BodyqError> {
        let pr = answer(principal_curvatures(
            self.body,
            face,
            p,
            self.budget,
            self.stop,
        ))?;
        Ok(pr.map(|pr| (pr.k1, pr.k2)))
    }

    /// Whether `p` lies on `face` itself within `tolerance` (the pin's `lies_on_face`).
    fn lies_on_face(
        &mut self,
        face: FaceId,
        p: Point3,
        tolerance: f64,
    ) -> Result<bool, BodyqError> {
        let on = answer(point_on_face(
            self.body,
            face,
            p,
            Length::from_mm(tolerance),
            self.budget,
            self.stop,
        ))?;
        Ok(on.flatten().is_some())
    }

    /// Whether `p`, within `tolerance` of `face`'s surface, lies inside its outer boundary;
    /// `None` when the read cannot say (the pin's `within_outline`). Unsupported is "cannot
    /// say" here too: the scan's route has its own answer for it, rays along the plane.
    fn within_outline(
        &mut self,
        face: FaceId,
        p: Point3,
        tolerance: f64,
    ) -> Result<Option<bool>, BodyqError> {
        match point_within_face_outline(
            self.body,
            face,
            p,
            Length::from_mm(tolerance),
            self.budget,
            self.stop,
        ) {
            Ok(inside) => Ok(Some(inside.is_some())),
            Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => Ok(None),
            Err(e) => Err(e),
        }
    }
}

/// The face's frame and the query's numbers, checked.
struct Frame {
    /// The mating face's faces.
    faces: Vec<FaceId>,
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// Into the member.
    z: Vec3,
    /// Across the member's section, square to `z`: `None` when the member's axis runs along `z`.
    w: Option<Vec3>,
    front: f64,
    /// How far along a ray from `front` in front of the plane the scan reads hits.
    far: f64,
    tol: f64,
    /// The face's back faces.
    backs: Vec<Back>,
    /// The face is a plane and the query's plane is its plane (every grid ray of [`backs`] that
    /// entered by it did so within `tol` of the plane): a point the ray misses the face at is
    /// judged by the face's outer loop.
    outline: bool,
    /// The faces met so far: a planar one's outward normal, `None` for a curved one.
    planes: HashMap<FaceId, Option<Vec3>>,
    /// Whether the space between a wall's back face and the next face entered is enclosed, by
    /// that pair of faces: for the points, and for each line on its own.
    hollows: HashMap<(FaceId, FaceId), bool>,
}

/// A back face of the mating face: a planar face of the body facing `z` within a 14% slope,
/// behind the face and overlapping it in the plane, by a point of it and its outward normal.
struct Back {
    face: FaceId,
    point: Point3,
    normal: Vec3,
    /// The cosine between the normal and `z`.
    cos: f64,
}

/// Where a ray enters or leaves the body's material.
struct Crossing {
    face: FaceId,
    point: Point3,
    distance: f64,
    entering: bool,
    /// The cosine between the face's outward normal and the ray.
    cos: f64,
    /// The face's outward normal there.
    normal: Vec3,
}

/// One ray's verdict, whether it crossed a tube's hollow, and for a flat one how deep it
/// leaves the member.
#[derive(Clone, Copy)]
struct Column {
    verdict: WallVerdict,
    tube: bool,
    exit: f64,
}

/// `verdict`, no tube, no exit.
fn only(verdict: WallVerdict) -> Column {
    Column {
        verdict,
        tube: false,
        exit: 0.0,
    }
}

/// A refusal of the scan's query.
fn refused(r: BodyqRefusal) -> BodyqError {
    BodyqError::Refused(r)
}

/// `q` checked, with its frame (the pin's `frame`).
fn frame(body: &Brep, q: &WallQuery) -> Result<Frame, BodyqError> {
    let numbers_ok = q.origin.is_finite()
        && q.x.is_finite()
        && q.y.is_finite()
        && q.section_axis.is_finite()
        && q.reach.mm().is_finite()
        && q.front.mm().is_finite()
        && q.points.iter().all(|v| v.x.is_finite() && v.y.is_finite())
        && q.lines
            .iter()
            .all(|(a, b)| a.x.is_finite() && a.y.is_finite() && b.x.is_finite() && b.y.is_finite());
    if !numbers_ok {
        return Err(refused(BodyqRefusal::NotFinite));
    }
    let (reach, front) = (q.reach.mm(), q.front.mm());
    let part = if !(reach > 0.0 && reach <= WALL_MAX_REACH) {
        Some("reach")
    } else if !(0.0..=WALL_MAX_REACH).contains(&front) {
        Some("front")
    } else if q.points.len() > WALL_MAX_POINTS {
        Some("points")
    } else if q.lines.len() > WALL_MAX_LINES {
        Some("lines")
    } else if q.faces.is_empty() || q.faces.len() > WALL_MAX_FACES {
        Some("faces")
    } else {
        None
    };
    if let Some(part) = part {
        return Err(refused(BodyqRefusal::WallQuery { part }));
    }
    if let Some(&face) = q.faces.iter().find(|&&f| body.face(f).is_none()) {
        return Err(refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }));
    }
    let z = selection_normal(q.x, q.y).ok_or_else(|| refused(BodyqRefusal::NoDirection))?;
    let w = selection_normal(q.section_axis, z);
    Ok(Frame {
        faces: q.faces.clone(),
        origin: q.origin,
        x: q.x,
        y: q.y,
        z,
        w,
        front,
        far: front + reach,
        tol: body.resolution().zone().mm(),
        backs: Vec::new(),
        outline: false,
        planes: HashMap::new(),
        hollows: HashMap::new(),
    })
}

/// The point `t` along `d` from `p`; refused when not finite (the pin's `point_along_line`).
fn along_line(p: Point3, d: Vec3, t: f64) -> Result<Point3, BodyqError> {
    let q = p + d * t;
    if q.is_finite() {
        Ok(q)
    } else {
        Err(refused(BodyqRefusal::NotFinite))
    }
}

/// The plane point at `(s, t)` (the pin's `parallelogram_point`).
fn plane_point(f: &Frame, s: f64, t: f64) -> Point3 {
    f.origin + f.x * s + f.y * t
}

/// The face's back faces, found by a grid of rays across the box of each of its faces: the
/// planar faces facing `z` within a 14% slope by which the rays that enter by one of its faces
/// leave material behind it (the pin's `backs`).
fn backs(p: &mut Probe<'_>, f: &mut Frame) -> Result<Vec<Back>, BodyqError> {
    let mut out: Vec<Back> = Vec::new();
    let mut on_plane = f.faces.iter().all(|&i| p.planar(i)).then_some(false);
    // each face's own box, so a narrow face beside a wide gap (a flange toe) is not missed
    for face in f.faces.clone() {
        let bx = p.face_box(face)?;
        let (sx, sy) = (bx.span_along(f.origin, f.x), bx.span_along(f.origin, f.y));
        if !(sx.iter().chain(&sy).all(|v| v.is_finite())) {
            return Err(BodyqError::Defect(BodyqDefect::NoFaceBox { face }));
        }
        // ponytail (the pin's): a back face narrower than a grid cell can be missed; a finer
        // grid if one is ever missed in practice.
        for i in 0..BACK_GRID {
            for j in 0..BACK_GRID {
                let s = fraction(2 * i + 1, 2 * BACK_GRID);
                let t = fraction(2 * j + 1, 2 * BACK_GRID);
                let on = plane_point(f, span_at(sx, s), span_at(sy, t));
                let start = along_line(on, f.z, -f.front)?;
                let hits = crossings(p, f, start)?;
                let Some(entry) = hits
                    .first()
                    .filter(|c| c.entering && f.faces.contains(&c.face))
                else {
                    continue;
                };
                let level = (entry.distance - f.front).abs() <= f.tol;
                on_plane = on_plane.filter(|_| level).map(|_| true);
                for c in hits.iter().skip(1) {
                    let back = !c.entering
                        && c.cos >= TAPER_COS
                        && c.distance - f.front > f.tol
                        && !out.iter().any(|b| b.face == c.face);
                    if back && flat(p, f, c)? {
                        out.push(Back {
                            face: c.face,
                            point: c.point,
                            normal: c.normal,
                            cos: c.cos,
                        });
                    }
                }
            }
        }
    }
    f.outline = on_plane == Some(true);
    Ok(out)
}

/// The back face nearest the plane at plane point `on`, along `z` (a sloped one's plane taken
/// at `on`), with its distance there (the pin's `nearest_back`).
fn nearest_back(f: &Frame, on: Point3) -> Option<(f64, &Back)> {
    f.backs
        .iter()
        .filter_map(|b| {
            line_plane_intersect(on, f.z, b.point, b.normal)
                .filter(|&d| d > f.tol)
                .map(|d| (d, b))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
}

/// The ray along `z` through plane point `at`, from `front` in front of the plane (the pin's
/// `column`).
fn column(p: &mut Probe<'_>, f: &mut Frame, at: Point2) -> Result<Column, BodyqError> {
    let on = plane_point(f, at.x, at.y);
    let start = along_line(on, f.z, -f.front)?;
    let hits = crossings(p, f, start)?;
    let Some(first) = hits.first() else {
        return open_or_off(p, f, on, None);
    };
    if !first.entering {
        return Ok(only(WallVerdict::Proud));
    }
    let depth = first.distance - f.front;
    // in front of the plane only a root radius rises out of the face (anything else standing
    // there, a round bar or a lug, is proud); behind it only a corner radius falls away
    if depth < -f.tol {
        return Ok(only(match bend(p, f, first, depth)? {
            Some(WallVerdict::RootRadius) => WallVerdict::RootRadius,
            _ => WallVerdict::Proud,
        }));
    }
    if depth > f.tol {
        return match bend(p, f, first, depth)? {
            Some(WallVerdict::CornerRadius) => Ok(only(WallVerdict::CornerRadius)),
            _ => open_or_off(p, f, on, Some(depth)),
        };
    }
    let mut on_face = f.faces.contains(&first.face);
    for &i in &f.faces {
        if on_face {
            break;
        }
        on_face = p.lies_on_face(i, on, f.tol)?;
    }
    if !on_face {
        return Ok(only(bend(p, f, first, depth)?.unwrap_or(WallVerdict::Off)));
    }
    wall(p, f, on, start, &hits)
}

/// The wall entered at plane point `on` by `hits[0]` of the ray from `start`: flat when its
/// material ends on the nearest back face there (the pin's `wall`).
fn wall(
    p: &mut Probe<'_>,
    f: &mut Frame,
    on: Point3,
    start: Point3,
    hits: &[Crossing],
) -> Result<Column, BodyqError> {
    let behind = only(WallVerdict::Behind);
    let Some(exit) = hits.get(1) else {
        return Ok(behind);
    };
    if exit.cos < TAPER_COS || !flat(p, f, exit)? {
        return Ok(behind);
    }
    let Some((depth, _)) = nearest_back(f, on) else {
        return Ok(behind);
    };
    if exit.distance - f.front > depth + f.tol {
        return Ok(behind);
    }
    let open = Column {
        exit: exit.distance - f.front,
        ..only(WallVerdict::Flat)
    };
    let Some(next) = hits.get(2) else {
        return Ok(open);
    };
    // the hollow between one pair of faces is tested once for the points and once a line
    let pair = (exit.face, next.face);
    let enclosed = if let Some(e) = f.hollows.get(&pair).copied() {
        e
    } else {
        let hollow = along_line(start, f.z, middle(exit.distance, next.distance));
        let e = match hollow {
            Ok(h) => enclosed(p, f, h)?,
            Err(_) => false,
        };
        f.hollows.insert(pair, e);
        e
    };
    if !enclosed {
        return Ok(open);
    }
    // a tube: the far wall the same way, entered and left by faces parallel to the plane
    let Some(far) = hits.get(3) else {
        return Ok(behind);
    };
    if next.cos > -TAPER_COS || far.cos < TAPER_COS || !flat(p, f, next)? || !flat(p, f, far)? {
        return Ok(behind);
    }
    Ok(Column {
        verdict: WallVerdict::Flat,
        tube: true,
        exit: far.distance - f.front,
    })
}

/// Where the ray from `from` along `z` enters and leaves the material within `far` of `from`,
/// nearest first; a graze, or a hit that neither enters from outside nor leaves from inside, is
/// passed over (the pin's `crossings`).
fn crossings(p: &mut Probe<'_>, f: &mut Frame, from: Point3) -> Result<Vec<Crossing>, BodyqError> {
    let dir = f.z;
    let mut hits = p.ray_hits(from, dir)?;
    hits.retain(|h| h.distance >= 0.0 && h.distance <= f.far);
    hits.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    let mut out: Vec<Crossing> = Vec::new();
    for h in hits.iter().take(MAX_HITS) {
        let Some(normal) = outward(p, f, h.face, h.point)? else {
            continue;
        };
        let Some(cos) = normal.direction_cosine(dir, COSINE_LENGTH) else {
            continue;
        };
        let entering = cos < -GRAZE_COS;
        let leaving = cos > GRAZE_COS;
        // a ray through an edge meets both its faces at one distance, in no set order: the
        // crossing there is read on the plane when one of them is (at a tangent seam the
        // plane is the wall's own tangent), so a line's verdict at a seam does not hang on
        // face order (an scx choice; the pin keeps the first)
        if let Some(last) = out.last_mut()
            && (h.distance - last.distance).abs() <= f.tol
            && entering == last.entering
            && (entering || leaving)
        {
            if !matches!(f.planes.get(&last.face), Some(Some(_)))
                && matches!(f.planes.get(&h.face), Some(Some(_)))
            {
                *last = Crossing {
                    face: h.face,
                    point: h.point,
                    distance: h.distance,
                    entering,
                    cos,
                    normal,
                };
            }
            continue;
        }
        let inside = out.last().is_some_and(|c| c.entering);
        // the first crossing may leave: the ray started in the material
        if (entering && !inside) || (leaving && (inside || out.is_empty())) {
            out.push(Crossing {
                face: h.face,
                point: h.point,
                distance: h.distance,
                entering,
                cos,
                normal,
            });
        }
    }
    Ok(out)
}

/// The outward normal of `face` at `at`: a planar face's asked once a scan (the pin's
/// `outward`).
fn outward(
    p: &mut Probe<'_>,
    f: &mut Frame,
    face: FaceId,
    at: Point3,
) -> Result<Option<Vec3>, BodyqError> {
    if let Some(&Some(n)) = f.planes.get(&face) {
        return Ok(Some(n));
    }
    let Some(n) = p.outward_normal(face, at)? else {
        return Ok(None);
    };
    let planar = p.planar(face);
    f.planes.entry(face).or_insert_with(|| planar.then_some(n));
    Ok(Some(n))
}

/// Whether `c`'s face is a plane, as [`outward`] found it.
fn plane(f: &Frame, c: &Crossing) -> bool {
    matches!(f.planes.get(&c.face), Some(Some(_)))
}

/// Whether the face the ray crosses at `c` is flat there (the pin's `flat`).
fn flat(p: &mut Probe<'_>, f: &Frame, c: &Crossing) -> Result<bool, BodyqError> {
    if plane(f, c) {
        return Ok(true);
    }
    Ok(p.principal_curvatures(c.face, c.point)?
        .is_some_and(|(k1, k2)| k1.abs() <= FLAT_CURVATURE && k2.abs() <= FLAT_CURVATURE))
}

/// A radius entered at `c`, `depth` from the plane: concave a root radius, convex a corner
/// radius; `None` for a flat face, or one farther from the plane than its own radius (not a
/// radius at the face's edge) (the pin's `bend`).
fn bend(
    p: &mut Probe<'_>,
    f: &Frame,
    c: &Crossing,
    depth: f64,
) -> Result<Option<WallVerdict>, BodyqError> {
    if plane(f, c) {
        return Ok(None);
    }
    let Some((k1, k2)) = p.principal_curvatures(c.face, c.point)? else {
        return Ok(None);
    };
    let (verdict, k) = if k2 < -FLAT_CURVATURE {
        (WallVerdict::RootRadius, k2.abs())
    } else if k1 > FLAT_CURVATURE {
        (WallVerdict::CornerRadius, k1)
    } else {
        return Ok(None);
    };
    Ok(within_radius(depth, k).then_some(verdict))
}

/// A point the ray misses the face at: in one of the face's holes when it lies inside the outer
/// loop of one of its faces, else off the face (between two coplanar faces, off). When the loop
/// can't say (the query's plane is not the face's, the read cannot tell), in one of its holes
/// when rays along the plane, halfway through the wall there (just behind the plane when the
/// face has no back face), meet the body every way, else off the face. When the ray first meets
/// the body `entry` behind the plane (a chamfer, a lower step), they start no deeper than
/// halfway to it, outside the material (the pin's `open_or_off`).
fn open_or_off(
    p: &mut Probe<'_>,
    f: &Frame,
    on: Point3,
    entry: Option<f64>,
) -> Result<Column, BodyqError> {
    if f.outline
        && let Some(inside) = within_outlines(p, f, on)?
    {
        return Ok(only(if inside {
            WallVerdict::Open
        } else {
            WallVerdict::Off
        }));
    }
    let wall = nearest_back(f, on).map_or_else(|| skin(f.tol), |(d, _)| middle(0.0, d));
    let depth = entry.map_or(wall, |e| wall.min(middle(0.0, e)));
    let behind = along_line(on, f.z, depth)?;
    for (s, t) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)] {
        let dir = f.x * s + f.y * t;
        if !p.ray_hits(behind, dir)?.iter().any(|h| h.distance > 0.0) {
            return Ok(only(WallVerdict::Off));
        }
    }
    Ok(only(WallVerdict::Open))
}

/// Whether `on` lies inside the outer loop of any of the face's faces: `None` when none takes
/// it and the read can't say for one (the pin's `within_outlines`).
fn within_outlines(p: &mut Probe<'_>, f: &Frame, on: Point3) -> Result<Option<bool>, BodyqError> {
    let mut out = Some(false);
    for &face in &f.faces {
        match p.within_outline(face, on, f.tol)? {
            Some(true) => return Ok(Some(true)),
            Some(false) => {}
            None => out = None,
        }
    }
    Ok(out)
}

/// Whether the space at `at` is enclosed by the body in the member's section plane: rays
/// across it, along `z`, along `w` and between them, all meet the body (the pin's `enclosed`;
/// a ray the pick refuses meets nothing, as the pin's probe read it).
fn enclosed(p: &mut Probe<'_>, f: &Frame, at: Point3) -> Result<bool, BodyqError> {
    let Some(w) = f.w else {
        return Ok(false);
    };
    let ways = [
        (0.0, 1.0),
        (0.0, -1.0),
        (1.0, 1.0),
        (1.0, -1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
    ];
    for (s, t) in ways {
        let dir = f.z * s + w * t;
        let met =
            answer(p.ray_hits(at, dir))?.is_some_and(|hits| hits.iter().any(|h| h.distance > 0.0));
        if !met {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The runs along line `(a, b)`, sampled in [`LINE_SEGMENTS`] and each change between
/// neighbouring samples bisected to [`WALL_LINE_TOLERANCE`]; `tube` set when a sample crossed a
/// tube's hollow (the pin's `runs`).
fn runs(
    p: &mut Probe<'_>,
    f: &mut Frame,
    (a, b): (Point2, Point2),
    tube: &mut bool,
) -> Result<Vec<WallRun>, BodyqError> {
    let length = plane_point(f, a.x, a.y).distance(plane_point(f, b.x, b.y));
    if !length.is_finite() {
        return Err(refused(BodyqRefusal::NotFinite));
    }
    let bracket = WALL_LINE_TOLERANCE.max(f.tol);
    let first = column(p, f, a)?;
    *tube |= first.tube;
    let (mut from, mut now) = (0.0, first.verdict);
    let mut out = vec![WallRun {
        from: 0.0,
        verdict: now,
    }];
    // ponytail (the pin's): a verdict narrower than a sample step can be missed; sample finer
    // if needed
    for i in 1..=LINE_SEGMENTS {
        let to = fraction(i, LINE_SEGMENTS);
        let sample = column(p, f, lerp(a, b, to))?;
        *tube |= sample.tube;
        let next = sample.verdict;
        for _ in 0..BOUNDARIES_PER_SEGMENT {
            if now == next {
                break;
            }
            let (mut lo, mut hi, mut after) = (from, to, next);
            for _ in 0..BISECTION_STEPS {
                if !wider(lo, hi, length, bracket) {
                    break;
                }
                let mid = middle(lo, hi);
                let v = column(p, f, lerp(a, b, mid))?.verdict;
                if v == now {
                    lo = mid;
                } else {
                    (hi, after) = (mid, v);
                }
            }
            push_run(&mut out, hi, after, length, f.tol);
            (from, now) = (hi, after);
        }
        (from, now) = (to, next);
    }
    Ok(out)
}

/// `out` with a run of `verdict` from `from`: a run before it narrower than ten zones (a ray
/// grazing a face's edge, within the edge's own band) takes `verdict` instead, and a run
/// repeating the one before it is folded into that one (the pin's `push_run`).
fn push_run(out: &mut Vec<WallRun>, from: f64, verdict: WallVerdict, length: f64, tol: f64) {
    match out.last_mut() {
        Some(last) if !wider(last.from, from, length, skin(tol)) => last.verdict = verdict,
        _ => out.push(WallRun { from, verdict }),
    }
    let n = out.len();
    if n >= 2 && out.get(n - 2).map(|r| r.verdict) == Some(verdict) {
        out.pop();
    }
}

/// The middle of a bracket.
fn middle(a: f64, b: f64) -> f64 {
    a + (b - a) / 2.0
}

/// A sample's parameter along a scan line.
fn fraction(i: usize, n: usize) -> f64 {
    i as f64 / n as f64
}

/// A parameter along a scan line to the plane coordinates the query gives.
fn lerp(a: Point2, b: Point2, s: f64) -> Point2 {
    Point2::new(a.x + (b.x - a.x) * s, a.y + (b.y - a.y) * s)
}

/// Whether a bracket along a line of `length` is wider than `tol`.
fn wider(lo: f64, hi: f64, length: f64, tol: f64) -> bool {
    (hi - lo) * length > tol
}

/// Whether `depth` lies within the radius of curvature `1 / curvature` (the pin's
/// `within_radius`, its `1e-9` slack).
fn within_radius(depth: f64, curvature: f64) -> bool {
    depth.abs() * curvature <= 1.0 + 1e-9
}

/// The zone scaled for a probe depth or a sliver width: ten zones (the pin's `skin`).
fn skin(tol: f64) -> f64 {
    10.0 * tol
}

/// A parameter across a span of the plane to its plane coordinate.
fn span_at(span: [f64; 2], s: f64) -> f64 {
    span[0] + (span[1] - span[0]) * s
}
