// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::placement3` at the pin 784a872481 (PF5077, research 107 S11).
//! Placing the points of a DXF read as lines in space: the object coordinate system an entity is
//! drawn in ([`object_frame`]), its arcs as three points in the world ([`arc_pieces`],
//! [`circle_pieces`], [`bulge_middle`]), and the drawing's turn, scale and move ([`WirePlacement`]).
//!
//! An arc of a 3-D sketch is held by three points. Whether three points are one, and the box it
//! fills, is [`arc_from_3_points`](scx_planar::wire3d::arc_from_3_points) and
//! [`Arc3::extent`](scx_planar::wire3d::Arc3::extent).

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::MEET;

/// An `ARC` this near a whole turn (degrees), or nearer, is one: what a writer's rounding of
/// 0 to 360 leaves (the pin's allowance).
const WHOLE_TURN: f64 = 1e-9;

/// An `ARC` this far past a whole turn (degrees), or less, is one too: 360 rounded up. It is 1e-13 of
/// one turn (the pin's 2-D reader's allowance), however many turns the angles hold.
const TURN_ROUNDING: f64 = 360.0 * 1e-13;

/// The longest arc (degrees) held by one triple of points. The ends of a longer one are so close
/// that their rounding turns the chord between them, and with it the circle through the three
/// points: the centre is off by the rounding times `2 / (turn left out, in radians)`, 1146 here,
/// which stays under [`MEET`] for a drawing some metres across. It grows without limit from there:
/// 0.04 mm on a radius of 100 near (1000, 1000, 1000) where the ends are 1e-9 apart.
const ONE_ARC: f64 = 359.9;

/// The object coordinate system of an entity with this extrusion direction (groups 210, 220, 230),
/// by the DXF reference's arbitrary axis algorithm: z along the direction, x along world Y × z
/// where z lies within 1/64 of the world's Z axis in both x and y, along world Z × z elsewhere.
/// The direction `(0, 0, 1)` gives [`Frame::WORLD`]. A point of the entity (x and y as the file
/// gives them, z the elevation) is in the world at [`Frame::to_world`].
///
/// `None` for the zero vector or one with a component that is not finite: no direction.
#[must_use]
pub fn object_frame(extrusion: Vec3) -> Option<Frame> {
    let (_, z) = extrusion.length_and_unit()?;
    let up = if z.x.abs() < 1.0 / 64.0 && z.y.abs() < 1.0 / 64.0 {
        Vec3::Y
    } else {
        Vec3::Z
    };
    Frame::new(Point3::ORIGIN, *z, up.cross(*z))
}

/// Why [`arc_pieces`] draws nothing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoArc {
    /// A value is not finite, the radius is not above 0, or a point is out of an `f64`'s range.
    BadValue,
    /// The arc has no length: its two angles are equal, or so near each other that its ends are
    /// one point. The caller names the entity as skipped, as the 2-D reader does.
    Degenerate,
}

/// Where an `ARC`'s angles (degrees) start, within a turn of 0, and how far it runs
/// counter-clockwise from there: 0 for equal angles, 360 exactly for a whole turn. The angles are
/// directions: each is brought within a turn by itself, exactly, so any number of turns more or
/// less changes nothing, but where the two directions all but agree. Then the angles as written
/// tell a whole turn from an arc of almost no length:
/// - up to 1e-9 short of a turn ([`WHOLE_TURN`]) is a whole turn;
/// - up to 3.6e-11 past one ([`TURN_ROUNDING`]) is a whole turn where the angles are written a turn
///   or more apart (0 to 360, or to 360 rounded up; 360 to 0), and as short as it reads where they
///   are written side by side (0 to 1e-11).
pub(crate) fn start_and_sweep([from, to]: [f64; 2]) -> (f64, f64) {
    let start = from % 360.0;
    let sweep = (to % 360.0 - start).rem_euclid(360.0);
    // Directions this close are written next to a whole number of turns apart: 0, or 1 and more.
    let turned = sweep <= TURN_ROUNDING && (to - from).abs() > 180.0;
    let whole = turned || sweep >= 360.0 - WHOLE_TURN;
    (start, if whole { 360.0 } else { sweep })
}

/// A circle of an entity: its centre in the object coordinate system `frame`.
struct Round<'a> {
    centre: Point3,
    radius: f64,
    frame: &'a Frame,
}

impl<'a> Round<'a> {
    fn new(centre: Point3, radius: f64, frame: &'a Frame) -> Option<Self> {
        (centre.is_finite() && radius.is_finite() && radius > 0.0).then_some(Self {
            centre,
            radius,
            frame,
        })
    }

    /// The point at `degrees`, in the world. `None` out of an `f64`'s range.
    fn at(&self, degrees: f64) -> Option<Point3> {
        let (sin, cos) = fmath::sincosd(degrees);
        let (c, r) = (self.centre, self.radius);
        let local = Point3::new(c.x + r * cos, c.y + r * sin, c.z);
        Some(self.frame.to_world(local)).filter(|p| p.is_finite())
    }

    /// The arc of `sweep` degrees from `start`, the point at `from`, to `end`, in two halves.
    fn halves(&self, from: f64, sweep: f64, [start, end]: [Point3; 2]) -> Option<[[Point3; 3]; 2]> {
        let half = self.at(from + sweep * 0.5)?;
        Some([
            [start, self.at(from + sweep * 0.25)?, half],
            [half, self.at(from + sweep * 0.75)?, end],
        ])
    }
}

/// A `CIRCLE` as two half arcs that meet exactly at both ends, each held by three points (start,
/// middle, end) in the world. `centre` is in the entity's object coordinate system `frame` (its z
/// the elevation). The two are one entity, for the caller to keep as one.
///
/// `None` when a value is not finite, `radius` is not above 0, or a point is out of an `f64`'s
/// range.
#[must_use]
pub fn circle_pieces(centre: Point3, radius: f64, frame: &Frame) -> Option<[[Point3; 3]; 2]> {
    let round = Round::new(centre, radius, frame)?;
    let start = round.at(0.0)?;
    round.halves(0.0, 360.0, [start, start])
}

/// An `ARC` as arcs held by three points (start, middle, end) in the world. `centre` is in the
/// entity's object coordinate system `frame` (its z the elevation); the arc runs counter-clockwise
/// there from `degrees[0]` to `degrees[1]`, each read modulo 360. A `CIRCLE` is [`circle_pieces`].
///
/// One arc, or two halves for one longer than 359.9 degrees: three points of which two all but
/// meet do not hold a circle. The pieces are one entity, for the caller to keep as one. The
/// halves meet exactly, and at both ends for a whole turn: angles a turn or more apart in one
/// direction (0 to 360, 360 to 0), or within a writer's rounding of that (1e-9 degrees short of a
/// turn, 3.6e-11 past it), or an arc over a half turn whose ends a sketch takes as one point
/// ([`MEET`]). An arc of almost no length keeps its three points while its ends differ.
///
/// # Errors
/// [`NoArc::BadValue`] for a value or a point it cannot place, [`NoArc::Degenerate`] for an arc of
/// no length, equal angles among them.
pub fn arc_pieces(
    centre: Point3,
    radius: f64,
    degrees: [f64; 2],
    frame: &Frame,
) -> Result<Vec<[Point3; 3]>, NoArc> {
    let round = Round::new(centre, radius, frame).ok_or(NoArc::BadValue)?;
    if !degrees.iter().all(|d| d.is_finite()) {
        return Err(NoArc::BadValue);
    }
    let at = |deg: f64| round.at(deg).ok_or(NoArc::BadValue);
    let (from, sweep) = start_and_sweep(degrees);
    let (start, end) = (at(from)?, at(degrees[1] % 360.0)?);
    if sweep <= 180.0 && start == end {
        return Err(NoArc::Degenerate);
    }
    // The ends of an arc over a half turn that a sketch takes as one point close it.
    let meet = sweep > 180.0 && start.distance_squared(end) < MEET * MEET;
    let (sweep, end) = if meet || sweep >= 360.0 {
        (360.0, start)
    } else {
        (sweep, end)
    };
    if sweep > ONE_ARC {
        let halves = round.halves(from, sweep, [start, end]);
        return Ok(halves.ok_or(NoArc::BadValue)?.to_vec());
    }
    Ok(vec![[start, at(from + sweep * 0.5)?, end]])
}

/// The point halfway along the arc of a polyline's segment from `from` to `to` with a bulge, in
/// the world. The ends are in the object coordinate system `frame`, at one height (`from`'s is
/// read). The bulge is the tangent of a quarter of the arc's angle: above 0 the arc turns
/// counter-clockwise, and lies to the right of the way from `from` to `to`.
///
/// `None` when the ends are one point of the plane, or a value or the result is not finite.
#[must_use]
pub fn bulge_middle(from: Point3, to: Point3, bulge: f64, frame: &Frame) -> Option<Point3> {
    let (dx, dy) = (to.x - from.x, to.y - from.y);
    if dx == 0.0 && dy == 0.0 {
        return None;
    }
    // The arc stands `bulge` half chords off the chord, square to it: the chord's length cancels.
    let half = bulge * 0.5;
    let middle = from.midpoint(to);
    let local = Point3::new(middle.x + half * dy, middle.y - half * dx, from.z);
    Some(frame.to_world(local)).filter(|p| to.z.is_finite() && p.is_finite())
}

/// A drawing's place in a sketch: `pivot` to the origin, a turn about Z, a scale (heights too),
/// then a move in x and y.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WirePlacement {
    pivot: Point2,
    sin: f64,
    cos: f64,
    scale: f64,
    shift: Vec2,
}

impl WirePlacement {
    /// The placement that turns by `degrees` counter-clockwise (exactly, at a multiple of 90) and
    /// scales by `scale` about `pivot`, then moves `pivot` to `shift`. `None` unless every value
    /// is finite and `scale` is above 0.
    #[must_use]
    pub fn new(pivot: Point2, degrees: f64, scale: f64, shift: Vec2) -> Option<Self> {
        let finite =
            pivot.is_finite() && degrees.is_finite() && scale.is_finite() && shift.is_finite();
        if !(finite && scale > 0.0) {
            return None;
        }
        let (sin, cos) = fmath::sincosd(degrees);
        Some(Self {
            pivot,
            sin,
            cos,
            scale,
            shift,
        })
    }

    /// The point `p` placed. It is measured from the pivot before it is turned, so a drawing far
    /// from its origin (a survey) loses nothing to the distance.
    #[must_use]
    pub fn point(&self, p: Point3) -> Point3 {
        let (x, y) = (p.x - self.pivot.x, p.y - self.pivot.y);
        Point3::new(
            (x * self.cos - y * self.sin) * self.scale + self.shift.x,
            (x * self.sin + y * self.cos) * self.scale + self.shift.y,
            p.z * self.scale,
        )
    }
}
