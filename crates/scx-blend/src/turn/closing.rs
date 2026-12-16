// Written for solidcorex. Apache-2.0.
//! Where the rails of a turn whose round's other face closes to a point at the vertex cross
//! (the pin's `rails_crossing` with its `closing` rail, `closing_rail`, `rail_crossings` and
//! `plane_rail_crossings`, `fillet_geom/p2.rs`, #30686).
//!
//! A chamfer's top edge running tangent into a cone's rim: at the vertex the side edge
//! between the chamfer and the cone leaves along the chamfer's edge, so the chamfer closes to
//! a point there. The chamfer's round has no face to run on along past the vertex, while the
//! cone's runs on over the side edge, so their rails on the top cross ahead of the vertex
//! along the chamfer's rail, behind it along the cone's. Their crossing nearest the vertex
//! itself is no crossing: the rails run side by side there, as far apart as their setbacks
//! differ, and alternating feet from the vertex stall between them. The crossing is found
//! from each rail's osculating circle at the vertex, the one ahead along the closing round's
//! rail, nearest the midpoint of the rails' points beside the vertex.

use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

/// A round's rail beside a turn's vertex, read off its edge there (the pin's
/// `RailAtVertex`): the edge's point at the vertex, the unit direction it leaves the vertex
/// along, the unit normal from it towards the rail in the shared support's tangent plane, the
/// edge's curvature towards that normal, how far the rail stands from the edge (its offset)
/// and the edge's tolerance.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RailAtVertex {
    pub(crate) point: Point3,
    pub(crate) leaving: Vec3,
    pub(crate) binormal: Vec3,
    pub(crate) curvature: f64,
    pub(crate) offset: f64,
    pub(crate) tolerance: f64,
}

impl RailAtVertex {
    /// The rail's point beside the vertex: the edge's point there moved to the rail.
    fn at_vertex(self) -> Point3 {
        self.point + self.binormal * self.offset
    }

    /// The rail of edge `e` at `v`, whose point beside the vertex is `beside` (the rail's end
    /// there): its offset is `beside`'s distance from the edge's tangent line, its binormal
    /// the direction to it square to the edge. `None` where the edge has no curve or no
    /// tangent at `v`, or `beside` lies on its tangent line.
    pub(crate) fn of_edge(body: &Brep, e: EdgeId, v: VertexId, beside: Point3) -> Option<Self> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (t, side, sign) = if edge.start().id() == v {
            (interval.min(), Approach::Above, 1.0)
        } else if edge.end().id() == v {
            (interval.max(), Approach::Below, -1.0)
        } else {
            return None;
        };
        let jet = curve.jet::<2>(t, side);
        let speed = jet.d[0].length();
        let leaving = (jet.d[0] * (sign / speed)).normalized()?.as_vec();
        let to = beside - jet.point;
        let across = to - leaving * to.dot(leaving);
        let offset = across.length();
        let binormal = across.normalized()?.as_vec();
        // the curvature vector, square to the tangent, read towards the rail
        let d2 = jet.d[1] - leaving * jet.d[1].dot(leaving);
        let curvature = d2.dot(binormal) / (speed * speed);
        Some(Self {
            point: jet.point,
            leaving,
            binormal,
            curvature,
            offset,
            tolerance: crate::chain::accuracy(body, edge),
        })
    }
}

/// Which of a turn's two rounded edges `edges` leaves `v` along the tangent of the vertex's
/// one other edge, the side edge, within the pin's fillet tangency: the face between them
/// closes to a point at `v` (the pin's `closing_rail`). `None` where neither does, the vertex
/// has other than three edges, or the side edge has no tangent there.
pub(crate) fn closing_edge(body: &Brep, v: VertexId, edges: [EdgeId; 2]) -> Option<usize> {
    let vertex = body.vertex(v)?;
    let mut others: Vec<EdgeId> = Vec::new();
    for x in vertex.edges() {
        let id = x.id();
        if !matches!(x.shape(), EdgeShape::Collapsed)
            && !edges.contains(&id)
            && !others.contains(&id)
        {
            others.push(id);
        }
    }
    let &[side] = others.as_slice() else {
        return None;
    };
    let away = crate::runout::leaving(body, side, v)?;
    let sin = crate::corner::PIN_TANGENCY_SIN;
    let cos = (1.0 - sin * sin).sqrt();
    edges
        .iter()
        .position(|&e| crate::runout::leaving(body, e, v).is_some_and(|l| l.dot(away) >= cos))
}

/// Where the rails of two rounds meeting at a vertex cross, to second order, ahead of the
/// vertex along the rail `closing` whose round's other face closes to a point there: of the
/// crossings of their osculating circles ([`rail_crossings`]) ahead along that rail, the one
/// nearest the midpoint of the rails' points beside the vertex (the pin's `rails_crossing`
/// with `closing`). `None` where there is none, or a rail's offset shrinks it to a point.
pub(crate) fn crossing_ahead(rails: [RailAtVertex; 2], closing: usize) -> Option<Point3> {
    let [r0, r1] = rails;
    let mid = r0.at_vertex() + (r1.at_vertex() - r0.at_vertex()) * 0.5;
    let origin = r0.point;
    let (eu, ev) = (r0.leaving, r0.binormal);
    let m = Vec2::new((mid - origin).dot(eu), (mid - origin).dot(ev));
    rail_crossings(rails)?
        .into_iter()
        .flatten()
        .filter(|&(_, ahead)| ahead.get(closing).copied().unwrap_or(false))
        .map(|(x, _)| x)
        .min_by(|a, b| (*a - m).length().total_cmp(&(*b - m).length()))
        .map(|x| origin + eu * x.x + ev * x.y)
}

/// Where the rails of two rounds meeting at a vertex cross to second order (the pin's
/// `rails_crossing`): of the crossings of their osculating circles ([`rail_crossings`]) ahead
/// along both rails, or along the rail `closing` where one closes ([`crossing_ahead`]), the
/// one nearest the midpoint of the rails' points beside the vertex; that midpoint where
/// there is none, or a rail's offset shrinks it to a point.
pub(crate) fn rails_crossing(rails: [RailAtVertex; 2], closing: Option<usize>) -> Point3 {
    let [r0, r1] = rails;
    let mid = r0.at_vertex() + (r1.at_vertex() - r0.at_vertex()) * 0.5;
    if let Some(i) = closing {
        return crossing_ahead(rails, i).unwrap_or(mid);
    }
    let origin = r0.point;
    let (eu, ev) = (r0.leaving, r0.binormal);
    let m = Vec2::new((mid - origin).dot(eu), (mid - origin).dot(ev));
    rail_crossings(rails)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|&(_, ahead)| ahead == [true, true])
        .map(|(x, _)| x)
        .min_by(|a, b| (*a - m).length().total_cmp(&(*b - m).length()))
        .map_or(mid, |x| origin + eu * x.x + ev * x.y)
}

/// A rail's osculating circle at the vertex in a plane frame, as the generalised circle
/// `k |X - q|^2 - 2 (X - q) . b = 0`: its point at the vertex `q`, the unit normal `b` towards
/// its centre side, its curvature `k` (`0` for a line) and the unit direction it leaves the
/// vertex along (the pin's `PlaneRail`).
#[derive(Debug, Clone, Copy)]
struct PlaneRail {
    q: Vec2,
    b: Vec2,
    k: f64,
    leaving: Vec2,
}

impl PlaneRail {
    fn value(self, x: Vec2) -> f64 {
        let d = x - self.q;
        self.k * d.dot(d) - 2.0 * d.dot(self.b)
    }
}

/// A crossing of two rails, and whether it lies ahead of the vertex along each.
type RailCrossing = (Vec2, [bool; 2]);

/// The crossings of two rails' osculating circles, each with whether it lies ahead of the
/// vertex along each rail, in the plane frame of the first rail (its edge's direction leaving
/// the vertex and its direction towards the rail, from its edge's point at the vertex); `None`
/// where a rail's offset shrinks it to a point (the pin's `rail_crossings`). A rail that bends
/// off its tangent line by no more than its edge's tolerance over the corner's reach (twice
/// the larger offset) is that line (the pin's #25628).
fn rail_crossings(rails: [RailAtVertex; 2]) -> Option<[Option<RailCrossing>; 2]> {
    let [r0, r1] = rails;
    let reach = 2.0 * r0.offset.max(r1.offset);
    let origin = r0.point;
    let (eu, ev) = (r0.leaving, r0.binormal);
    let to2 = |w: Vec3| Vec2::new(w.dot(eu), w.dot(ev));
    let plane = |r: RailAtVertex| -> Option<PlaneRail> {
        // the rail's curvature: the edge's over the offset's shrink, its direction reversed
        // where the offset passes the edge's centre (none where it shrinks to a point)
        let shrink = 1.0 - r.curvature * r.offset;
        if shrink == 0.0 {
            return None;
        }
        let leaving = to2(r.leaving) * shrink.signum();
        let k = r.curvature / shrink;
        let k = if 0.5 * k.abs() * reach * reach <= r.tolerance {
            0.0
        } else {
            k
        };
        Some(PlaneRail {
            q: to2(r.at_vertex() - origin),
            b: to2(r.binormal),
            k,
            leaving,
        })
    };
    let (p0, p1) = (plane(r0)?, plane(r1)?);
    Some(plane_rail_crossings(p0, p1).map(|x| {
        x.filter(|x| x.x.is_finite() && x.y.is_finite()).map(|x| {
            (
                x,
                [
                    (x - p0.q).dot(p0.leaving) > 0.0,
                    (x - p1.q).dot(p1.leaving) > 0.0,
                ],
            )
        })
    }))
}

/// The crossings of two generalised circles in the plane ([`PlaneRail`]): at most two, none
/// for coincident, parallel or apart ones (the pin's `plane_rail_crossings`).
fn plane_rail_crossings(a: PlaneRail, b: PlaneRail) -> [Option<Vec2>; 2] {
    // b.k a - a.k b is linear: X . w = h
    let w = (a.q - b.q) * (a.k * b.k) + a.b * b.k - b.b * a.k;
    let h =
        0.5 * (a.k * b.k * (a.q.dot(a.q) - b.q.dot(b.q))) + b.k * a.q.dot(a.b) - a.k * b.q.dot(b.b);
    if a.k == 0.0 && b.k == 0.0 {
        // two lines: X . a.b = a.q . a.b and X . b.b = b.q . b.b
        let det = a.b.cross(b.b);
        if det == 0.0 {
            return [None, None];
        }
        let (ha, hb) = (a.q.dot(a.b), b.q.dot(b.b));
        let x = Vec2::new(
            (ha * b.b.y - hb * a.b.y) / det,
            (a.b.x * hb - b.b.x * ha) / det,
        );
        return [Some(x), None];
    }
    let ww = w.dot(w);
    if ww == 0.0 {
        return [None, None];
    }
    // the line X = x0 + t m, met with the rail of the larger curvature (where one rail is a
    // line, the line is that rail and the other is the circle it meets)
    let x0 = w * (h / ww);
    let m = Vec2::new(-w.y, w.x) * (1.0 / ww.sqrt());
    let c = if a.k.abs() >= b.k.abs() { a } else { b };
    let d = x0 - c.q;
    let qa = c.k;
    let qb = 2.0 * (c.k * d.dot(m) - m.dot(c.b));
    let qc = c.value(x0);
    if qa == 0.0 {
        if qb == 0.0 {
            return [None, None];
        }
        return [Some(x0 + m * (-qc / qb)), None];
    }
    let disc = qb * qb - 4.0 * qa * qc;
    if disc < 0.0 {
        return [None, None];
    }
    // the root of the larger magnitude first, the other from the product (no cancellation)
    let big = -0.5 * (qb + qb.signum() * disc.sqrt());
    let t0 = big / qa;
    let t1 = if big == 0.0 { 0.0 } else { qc / big };
    [Some(x0 + m * t0), Some(x0 + m * t1)]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The pin's `a_rail_whose_face_closes_at_the_vertex_meets_the_other_ahead_of_it`
    /// (#30686): a 45 degree chamfer's top edge running tangent into a cone's rim of radius
    /// 7.5 whose wall rises 2 per 1 of radius, both rounded 1 into the top face, the side edge
    /// between the chamfer and the cone leaving the vertex along the chamfer's edge: the
    /// chamfer closes to a point there. With the vertex at the origin, the chamfer's edge
    /// leaving along x and the rim along -x, curving away from the rails about (0, -7.5): the
    /// chamfer's rail is y = tan 22.5 = sqrt 2 - 1, the rim's the circle of radius
    /// 7.5 + tan(atan(2) / 2) = 7.5 + (sqrt 5 - 1) / 2 about (0, -7.5). They cross at
    /// x = +-sqrt(R^2 - (7.5 + s)^2), ahead along one rail and behind along the other: the
    /// crossing is the one ahead along the chamfer's rail, whichever rail comes first.
    #[test]
    fn a_rail_whose_face_closes_at_the_vertex_meets_the_other_ahead_of_it() {
        let s = 2.0_f64.sqrt() - 1.0;
        let t = (5.0_f64.sqrt() - 1.0) / 2.0;
        let rail = |leaving: Vec3, curvature: f64, offset: f64| RailAtVertex {
            point: Point3::new(0.0, 0.0, 0.0),
            leaving,
            binormal: Vec3::new(0.0, 1.0, 0.0),
            curvature,
            offset,
            tolerance: 1e-5,
        };
        let x_axis = Vec3::new(1.0, 0.0, 0.0);
        let rails = [rail(x_axis, 0.0, s), rail(-x_axis, -1.0 / 7.5, t)];
        let (rt, rs) = (7.5 + t, 7.5 + s);
        let along = (rt * rt - rs * rs).sqrt();
        let want = Point3::new(along, s, 0.0);
        let x = crossing_ahead(rails, 0).unwrap();
        assert!((x - want).length() < 1e-12, "{x:?}");
        let x = crossing_ahead([rails[1], rails[0]], 1).unwrap();
        assert!((x - want).length() < 1e-12, "{x:?}");
        // ahead along the rim's rail instead: the other crossing
        let x = crossing_ahead(rails, 1).unwrap();
        assert!((x - Point3::new(-along, s, 0.0)).length() < 1e-12, "{x:?}");
    }

    /// Two parallel lines never cross, and a rail whose offset reaches its edge's centre
    /// shrinks to a point: no crossing either way.
    #[test]
    fn parallel_lines_and_a_rail_shrunk_to_a_point_have_no_crossing() {
        let rail = |leaving: Vec3, curvature: f64, offset: f64| RailAtVertex {
            point: Point3::new(0.0, 0.0, 0.0),
            leaving,
            binormal: Vec3::new(0.0, 1.0, 0.0),
            curvature,
            offset,
            tolerance: 1e-5,
        };
        let x_axis = Vec3::new(1.0, 0.0, 0.0);
        assert!(crossing_ahead([rail(x_axis, 0.0, 0.4), rail(-x_axis, 0.0, 0.6)], 0).is_none());
        assert!(crossing_ahead([rail(x_axis, 0.0, 0.4), rail(-x_axis, 2.0, 0.5)], 0).is_none());
    }
}
