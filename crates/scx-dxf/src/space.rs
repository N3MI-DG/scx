// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::placement3` at the pin 784a872481 (PF5077, research 107 S11).
//! Placing the points of a DXF read as lines in space: the object coordinate system an entity is
//! drawn in ([`object_frame`]), its arcs as three points in the world ([`arc_pieces`],
//! [`bulge_middle`]), and the drawing's turn, scale and move ([`WirePlacement`]).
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

/// An `ARC` this short (degrees) is a whole turn too: 360 rounded up. It is 1e-13 of one turn (the
/// pin's 2-D reader's allowance), however many turns the angles hold. No sketch holds an arc so
/// short: on the largest radius it takes, 1e9, the ends are 6e-10 apart, one point ([`MEET`]).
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

/// Where an `ARC`'s angles (degrees) start, within a turn of 0, and how far it runs
/// counter-clockwise from there: above 0, and 360 exactly for a whole turn. The angles are
/// directions: each is brought within a turn by itself, exactly, so any number of turns more or
/// less changes nothing. A whole turn is equal directions, or ones a writer's rounding of a turn
/// leaves: within 1e-9 short of it ([`WHOLE_TURN`]), or 3.6e-11 past it ([`TURN_ROUNDING`]).
pub(crate) fn start_and_sweep([from, to]: [f64; 2]) -> (f64, f64) {
    let start = from % 360.0;
    let sweep = (to % 360.0 - start).rem_euclid(360.0);
    let open = sweep > TURN_ROUNDING && sweep < 360.0 - WHOLE_TURN;
    (start, if open { sweep } else { 360.0 })
}

/// An `ARC` as arcs held by three points (start, middle, end) in the world. `centre` is in the
/// entity's object coordinate system `frame` (its z the elevation); the arc runs counter-clockwise
/// there from `degrees[0]` to `degrees[1]`, each read modulo 360. Equal angles are a whole turn, so
/// a `CIRCLE` is `[0.0, 0.0]`.
///
/// One arc, or two halves for one longer than 359.9 degrees: three points of which two all but
/// meet do not hold a circle. The pieces are one entity, for the caller to keep as one. The
/// halves meet exactly, and at both ends for a whole turn: equal angles, or ones
/// within 1e-9 degrees short of a turn or 3.6e-11 past it, or an arc over a half turn whose ends a
/// sketch takes as one point ([`MEET`]).
///
/// `None` when a value is not finite, `radius` is not above 0, or a point is out of an `f64`'s
/// range.
#[must_use]
pub fn arc_pieces(
    centre: Point3,
    radius: f64,
    degrees: [f64; 2],
    frame: &Frame,
) -> Option<Vec<[Point3; 3]>> {
    let [from, to] = degrees;
    if !(centre.is_finite() && radius > 0.0 && from.is_finite() && to.is_finite()) {
        return None;
    }
    let at = |deg: f64| {
        let (sin, cos) = fmath::sincosd(deg);
        let local = Point3::new(centre.x + radius * cos, centre.y + radius * sin, centre.z);
        Some(frame.to_world(local)).filter(|p| p.is_finite())
    };
    let (from, sweep) = start_and_sweep(degrees);
    let (start, end) = (at(from)?, at(to % 360.0)?);
    // The ends of an arc over a half turn that a sketch takes as one point close it.
    let meet = sweep > 180.0 && start.distance_squared(end) < MEET * MEET;
    let (sweep, end) = if meet || sweep >= 360.0 {
        (360.0, start)
    } else {
        (sweep, end)
    };
    let half = at(from + sweep * 0.5)?;
    Some(if sweep > ONE_ARC {
        vec![
            [start, at(from + sweep * 0.25)?, half],
            [half, at(from + sweep * 0.75)?, end],
        ]
    } else {
        vec![[start, half, end]]
    })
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
