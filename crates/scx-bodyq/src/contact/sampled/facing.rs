// Written for solidcorex. Apache-2.0. Ported from SolidCraft's
// `crates/kernel-solidcore/src/distance.rs` (`settle_from_cores`, `from_cores_of_b`,
// `cores_of`, `closed_form`, `crossing`) and `solidcore/crates/cad-geom/src/facing.rs`
// (`Core`, `same_way_round`).
//! Where two features face each other (row PF6542, SolidCraft's #33138): the pairs of points
//! whose common normal runs through what each feature keeps one distance from, its core (a
//! cylinder's axis, a sphere's centre, the circle in a torus's tube).
//!
//! Alternating projections between two features a gap `g` apart and curved to a radius `r`
//! turn towards the nearest pair by about `g / r` of what is left each round, so for a rod
//! beside a rod or along a plate they stop far short of it. Seen from the other feature's
//! core the gap is no longer small, and the same search is there in a round or two. Which
//! search runs is read from the two features' kinds alone ([`facing`]):
//!
//! - against a plane, a cylinder, sphere, torus or circle has its point of least height in
//!   closed form ([`lowest`]); any other feature is searched from a plane far behind
//!   ([`BEHIND`], the pin's `PLANE_CORE_SIZES`);
//! - two cylinders face each other along the common perpendicular of their axes ([`beside`]);
//! - any other pair is searched from each feature's core that has one ([`from_core`]); a
//!   circular edge's is its centre.
//!
//! A pair with a fitted (NURBS) edge has no such search, as at the pin: the edge lies off both
//! its faces within its record, and its nearest point is the deepest place of the fit. A NURBS
//! face is the body's own surface, so unlike the pin it takes part, as the cylinder, sphere,
//! plane or torus it is recognised as where it is one.
//!
//! Every pair is of points projected onto both features, so none can read nearer than the
//! features are. Where a facing pair lies the other way round from the settled one, the
//! features cross between the two and [`crossing`] gives the place.

use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::frame::Frame;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{RecognizeKinds, Surface};

use super::{Feature, Hint, Near, SETTLED, project};
use crate::error::BodyqError;

/// Most rounds between a feature and the other's core (the pin adapter's `CORE_ROUNDS`).
const CORE_ROUNDS: usize = 32;

/// A round that moves the point less than this fraction of the bodies' size ends a search from
/// a core (the pin adapter's `1e-10`: the distance is flat there, so it is off by its square).
const CORE_SETTLED: f64 = 1e-10;

/// How far behind a plane the plane a feature is searched from lies, in sizes of the larger
/// body (the pin adapter's `PLANE_CORE_SIZES`).
const BEHIND: f64 = 1e3;

/// Halvings of the way between two pairs the features cross between (the pin adapter's 64).
const HALVINGS: usize = 64;

/// What a feature is, as far as facing another goes.
#[derive(Clone, Copy)]
pub(super) enum Shape {
    Plane {
        at: Point3,
        normal: Vec3,
    },
    Cylinder {
        at: Point3,
        along: Vec3,
        radius: f64,
    },
    Sphere {
        centre: Point3,
        radius: f64,
    },
    Torus {
        ring: Ring,
        minor: f64,
    },
    Circle(Ring),
    /// A feature with no core: a cone, a straight or other conic edge, a free-form face.
    Other,
    /// A fitted or collapsed edge: takes no part.
    Fitted,
}

/// A circle in space.
#[derive(Clone, Copy)]
pub(super) struct Ring {
    centre: Point3,
    axis: Vec3,
    /// A direction square to the axis, for a point on it.
    across: Vec3,
    radius: f64,
}

impl Ring {
    fn new(frame: &Frame, radius: f64) -> Self {
        Self {
            centre: frame.origin(),
            axis: frame.z().as_vec(),
            across: frame.x().as_vec(),
            radius,
        }
    }

    /// The direction from the axis towards `p`.
    fn out(&self, p: Point3) -> Vec3 {
        let w = p - self.centre;
        (w - self.axis * w.dot(self.axis))
            .normalized()
            .map_or(self.across, UnitVec3::as_vec)
    }
}

/// The shape of feature `f`. A NURBS or procedural face is read as the plane, sphere, cylinder
/// or torus it is within its own accuracy (the body's resolution where none is recorded).
pub(super) fn shape_of(
    _: &Licence<'_>,
    f: Feature<'_>,
    resolution: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Shape, BodyqError> {
    let face: Face<'_> = match f {
        Feature::Face(face) => face,
        Feature::Edge(edge) => {
            return Ok(match edge.shape() {
                EdgeShape::Curve { curve, .. } => match curve {
                    Curve::Circle(c) => Shape::Circle(Ring::new(c.frame(), c.radius().mm())),
                    Curve::Nurbs(_) => Shape::Fitted,
                    _ => Shape::Other,
                },
                EdgeShape::Collapsed => Shape::Fitted,
            });
        }
    };
    let analytic = |s: &Surface| match s {
        Surface::Plane(p) => Shape::Plane {
            at: p.frame().origin(),
            normal: p.frame().z().as_vec(),
        },
        Surface::Cylinder(c) => Shape::Cylinder {
            at: c.frame().origin(),
            along: c.frame().z().as_vec(),
            radius: c.radius().mm(),
        },
        Surface::Sphere(s) => Shape::Sphere {
            centre: s.frame().origin(),
            radius: s.radius().mm(),
        },
        Surface::Torus(t) => Shape::Torus {
            ring: Ring::new(t.frame(), t.major().mm()),
            minor: t.minor().mm(),
        },
        _ => Shape::Other,
    };
    if !matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(analytic(face.surface()));
    }
    // perf: recognising the kind is paid once a face and search, whole torus nets the most
    // (row PF6542: a ring over a plate, both NURBS, 44M to 201M instructions; a ball, 27M to
    // 44M). The rounds alone were cheaper there and read up to 0.0087 too far.
    let read = crate::face_surface::of_face(face)?.recognized_kinds(
        face.accuracy().unwrap_or(resolution),
        RecognizeKinds::AllButCone,
        budget,
        stop,
    )?;
    Ok(read.map_or(Shape::Other, |r| analytic(&r.surface)))
}

/// The pairs of points at which features `a` and `b` face each other (see the module note),
/// looked for from the pair the projections settled to, each with the place the features
/// cross between it and that pair, where they do. `size` is the larger body's.
pub(super) fn facing(
    licence: &Licence<'_>,
    a: (Feature<'_>, Shape),
    b: (Feature<'_>, Shape),
    settled: (Near, Near),
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Near, Near)>, BodyqError> {
    let (sa, sb) = (settled.0.point, settled.1.point);
    let swap = |(q, p): (Near, Near)| (p, q);
    let mut pairs: Vec<(Near, Near)> = Vec::new();
    match (a.1, b.1) {
        (Shape::Fitted, _) | (_, Shape::Fitted) | (Shape::Plane { .. }, Shape::Plane { .. }) => {}
        (_, Shape::Plane { at, normal }) => {
            pairs = over_plane(licence, a, (b.0, at, normal), sa, size, budget, stop)?;
        }
        (Shape::Plane { at, normal }, _) => {
            let found = over_plane(licence, b, (a.0, at, normal), sb, size, budget, stop)?;
            pairs.extend(found.into_iter().map(swap));
        }
        (
            Shape::Cylinder { at, along, radius },
            Shape::Cylinder {
                at: at_b,
                along: along_b,
                radius: radius_b,
            },
        ) => {
            for p in beside(
                licence,
                (at, along, radius),
                (at_b, along_b, radius_b),
                sa,
                size,
            ) {
                pairs.extend(onto_both(licence, a.0, b.0, p, budget, stop)?);
            }
        }
        _ => {
            pairs.extend(from_core(licence, a.0, b, sb, size, budget, stop)?);
            let found = from_core(licence, b.0, a, sa, size, budget, stop)?;
            pairs.extend(found.map(swap));
        }
    }
    let mut out = Vec::new();
    for pair in pairs {
        out.extend(crossing(licence, a.0, b.0, settled, pair, budget, stop)?);
        out.push(pair);
    }
    Ok(out)
}

/// The point of `x` nearest `p`, and the point of `y` nearest that.
fn onto_both(
    licence: &Licence<'_>,
    x: Feature<'_>,
    y: Feature<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Near, Near)>, BodyqError> {
    let Some(on_x) = project(licence, x, p, &mut Hint::default(), budget, stop)? else {
        return Ok(None);
    };
    let on_y = project(licence, y, on_x.point, &mut Hint::default(), budget, stop)?;
    Ok(on_y.map(|q| (on_x, q)))
}

/// Where `x` faces the plane `y` through `at` square to `normal`: its lowest point over it in
/// closed form where it has one, else searched from a plane far behind on each side.
fn over_plane(
    licence: &Licence<'_>,
    x: (Feature<'_>, Shape),
    (y, at, normal): (Feature<'_>, Point3, Vec3),
    start: Point3,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Near, Near)>, BodyqError> {
    if !matches!(x.1, Shape::Other) {
        let low = lowest(licence, x.1, at, normal, start, size);
        return Ok(match low {
            Some(p) => onto_both(licence, x.0, y, p, budget, stop)?,
            None => None,
        }
        .into_iter()
        .collect());
    }
    let mut out = Vec::new();
    for side in [-1.0, 1.0] {
        let behind = at + normal * (side * BEHIND * size);
        let near = |p: Point3| Some(p - normal * (p - behind).dot(normal));
        out.extend(search(licence, x.0, y, &near, start, size, budget, stop)?);
    }
    Ok(out)
}

/// The point of a cylinder (at the height of `start` along it), sphere, torus or circle whose
/// tangent plane is the plane through `at` square to `n`'s, on the side nearest that plane. On
/// a ring that lies flat over the plane, every direction being as near, `start`'s. `None` for
/// the other shapes and for a cylinder square to the plane, which faces it nowhere.
fn lowest(
    _: &Licence<'_>,
    x: Shape,
    at: Point3,
    n: Vec3,
    start: Point3,
    size: f64,
) -> Option<Point3> {
    let least = |points: &[Point3]| {
        let height = |p: &Point3| (*p - at).dot(n).abs();
        points
            .iter()
            .copied()
            .min_by(|p, q| height(p).total_cmp(&height(q)))
    };
    // The direction in a ring's plane that goes down fastest, where the ring is not level to
    // within what a settled search leaves.
    let down = |r: &Ring| {
        let tilt = n - r.axis * n.dot(r.axis);
        if tilt.length() * r.radius <= SETTLED * size {
            r.out(start)
        } else {
            tilt.normalized().map_or(r.across, UnitVec3::as_vec)
        }
    };
    match x {
        Shape::Sphere { centre, radius } => least(&[centre - n * radius, centre + n * radius]),
        Shape::Cylinder { at, along, radius } => {
            let on_axis = at + along * (start - at).dot(along);
            let u = (n - along * n.dot(along)).normalized()?.as_vec();
            least(&[on_axis - u * radius, on_axis + u * radius])
        }
        Shape::Circle(ring) => {
            let u = down(&ring);
            least(&[ring.centre - u * ring.radius, ring.centre + u * ring.radius])
        }
        Shape::Torus { ring, minor } => {
            let u = down(&ring);
            // A level ring has one nearest point in the tube on `start`'s side of the axis.
            let (near, far) = (ring.centre + u * ring.radius, ring.centre - u * ring.radius);
            least(&[
                near - n * minor,
                near + n * minor,
                far - n * minor,
                far + n * minor,
            ])
        }
        Shape::Plane { .. } | Shape::Other | Shape::Fitted => None,
    }
}

/// The points of cylinder `a` that face cylinder `b` (each a point of its axis, its direction
/// and its radius): on the common perpendicular of the axes, and at the height of `start`
/// along `a` (the whole line faces `b` where the axes are parallel). None where the axes meet
/// (every direction, or no side, is the near one).
fn beside(
    _: &Licence<'_>,
    (oa, da, ra): (Point3, Vec3, f64),
    (ob, db, rb): (Point3, Vec3, f64),
    start: Point3,
    size: f64,
) -> Vec<Point3> {
    let mut at = vec![oa + da * (start - oa).dot(da)];
    let c = da.cross(db);
    let sine2 = c.dot(c);
    if sine2 > 0.0 {
        let t = (ob - oa).cross(db).dot(c) / sine2;
        if t.is_finite() {
            at.push(oa + da * t);
        }
    }
    let mut out = Vec::new();
    for p in at {
        let w = ob + db * (p - ob).dot(db) - p;
        let apart = w.length();
        let Some(u) = w.normalized().filter(|_| apart > SETTLED * size) else {
            continue;
        };
        // Side by side, `a` inside `b` (its far side is nearest), `b` inside `a`: the one
        // whose walls are nearest each other.
        let ways = [
            (apart - ra - rb, 1.0),
            (rb - apart - ra, -1.0),
            (ra - apart - rb, 1.0),
        ];
        let way = ways
            .into_iter()
            .min_by(|x, y| x.0.abs().total_cmp(&y.0.abs()));
        out.extend(way.map(|(_, side)| p + u * (side * ra)));
    }
    out
}

/// The pair whose point on `x` is the one nearest the core of `y`, looked for from `start` on
/// `y`; `None` where `y` has no core.
fn from_core(
    licence: &Licence<'_>,
    x: Feature<'_>,
    y: (Feature<'_>, Shape),
    start: Point3,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Near, Near)>, BodyqError> {
    let near = |p: Point3| match y.1 {
        Shape::Cylinder { at, along, .. } => Some(at + along * (p - at).dot(along)),
        Shape::Sphere { centre, .. } => Some(centre),
        Shape::Torus { ring, .. } => Some(ring.centre + ring.out(p) * ring.radius),
        Shape::Circle(ring) => Some(ring.centre),
        Shape::Plane { .. } | Shape::Other | Shape::Fitted => None,
    };
    search(licence, x, y.0, &near, start, size, budget, stop)
}

/// Alternating projections between `x` and the core of `y` whose nearest point to a point is
/// `near`, then onto `y`.
#[allow(clippy::too_many_arguments)]
fn search(
    licence: &Licence<'_>,
    x: Feature<'_>,
    y: Feature<'_>,
    near: &dyn Fn(Point3) -> Option<Point3>,
    start: Point3,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Near, Near)>, BodyqError> {
    let mut hint = Hint::default();
    let mut from = start;
    let mut last: Option<Near> = None;
    for _ in 0..=CORE_ROUNDS {
        stop.check()?;
        let Some(core) = near(from) else {
            return Ok(None);
        };
        let Some(p) = project(licence, x, core, &mut hint, budget, stop)? else {
            return Ok(None);
        };
        let rested = last.is_some_and(|l| l.point.distance(p.point) <= CORE_SETTLED * size);
        (from, last) = (p.point, Some(p));
        if rested {
            break;
        }
    }
    let Some(p) = last else {
        return Ok(None);
    };
    let q = project(licence, y, p.point, &mut Hint::default(), budget, stop)?;
    Ok(q.map(|q| (p, q)))
}

/// Where the features cross between the pairs `outside` and `inside`, when they lie the other
/// way round at `inside`: the nearest pair met halving the way between the two.
fn crossing(
    licence: &Licence<'_>,
    fa: Feature<'_>,
    fb: Feature<'_>,
    outside: (Near, Near),
    inside: (Near, Near),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Near, Near)>, BodyqError> {
    let gap = outside.0.point - outside.1.point;
    let same_way = |(p, q): &(Near, Near)| (p.point - q.point).dot(gap) > 0.0;
    let apart = |(p, q): &(Near, Near)| p.point.distance(q.point);
    if apart(&inside) == 0.0 || same_way(&inside) {
        return Ok(None);
    }
    let (mut ha, mut hb) = (Hint::default(), Hint::default());
    let (mut lo, mut hi) = (outside.1.point, inside.1.point);
    let mut best = inside;
    for _ in 0..HALVINGS {
        stop.check()?;
        let Some(p) = project(licence, fa, lo.midpoint(hi), &mut ha, budget, stop)? else {
            return Ok(None);
        };
        let Some(q) = project(licence, fb, p.point, &mut hb, budget, stop)? else {
            return Ok(None);
        };
        let pair = (p, q);
        if apart(&pair) < apart(&best) {
            best = pair;
        }
        if same_way(&pair) {
            lo = q.point;
        } else {
            hi = q.point;
        }
    }
    Ok(Some(best))
}
