// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use super::{Brep, FaceId, Motion, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::vector3d::Point3;

fn straight(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

fn distance(request: Request<'_>, id: FaceId, p: Point3, n: Vec3) -> Option<f64> {
    match request {
        Request::Motion(Motion::Offset(d)) => Some(d.mm()),
        Request::Motion(Motion::Translate(v)) => Some(v.dot(n)),
        Request::Supports(with) => {
            let (_, Surface::Plane(q)) = with.iter().find(|(i, _)| *i == id)? else {
                return None;
            };
            (q.frame().z().as_vec().cross(n).length() <= 64. * f64::EPSILON)
                .then(|| (q.frame().origin() - p).dot(n))
        }
        Request::Motion(_) => None,
    }
}

fn closes(b: &Brep, id: FaceId, ids: &[FaceId], request: Request<'_>) -> Option<bool> {
    let f = b.face(id)?;
    let (p, n) = outward_plane(f)?;
    let d = distance(request, id, p, n)?;
    let zone = b.resolution().zone().mm();
    if !d.is_finite() || d.abs() <= zone || f.loops().len() != 1 {
        return None;
    }
    // A circular end can run arbitrarily fast near a tangency.
    // Allow only rounding in the contact calculation, capped at
    // a millionth of the zone, not a zone of normal travel.
    if let Some(at) = rail_meeting(b, id, ids, p, n) {
        return Some(
            at.is_finite()
                && at * d > 0.
                && at.abs() > zone
                && at.abs() - d.abs() <= (128. * f64::EPSILON * at.abs()).min(zone * 1e-6),
        );
    }
    let moves = n * d.signum();
    let mut ring = Vec::new();
    let mut next_vertex = f64::INFINITY;
    for u in f.uses() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if !straight(edge)
            || edge.fins().len() != 2
            || ids.contains(&other)
            || !matches!(b.face(other)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let v = u.start();
        let mut spokes = v.edges().filter(|e| e.fins().all(|fin| fin.face != id));
        let spoke = spokes.next()?;
        if spokes.next().is_some() || !straight(spoke) || spoke.fins().len() != 2 {
            return None;
        }
        let far = if spoke.start().id() == v.id() {
            spoke.end()
        } else {
            spoke.start()
        };
        let r = far.point() - v.point();
        let speed = r.dot(moves);
        // A re-entrant end can shorten a spoke even while both
        // supporting faces extend. Stop before any far endpoint.
        if speed.abs() <= zone {
            return None;
        }
        if speed > 0. {
            next_vertex = next_vertex.min(speed);
        }
        ring.push((v.point(), r / speed));
    }
    let mut first = f64::INFINITY;
    for (&(a, x), &(b, y)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        let along = b - a;
        let rate = along.dot(x - y);
        if rate > 0. {
            first = first.min(along.dot(along) / rate);
        }
    }
    if !first.is_finite() || first <= zone || first + zone >= next_vertex {
        return None;
    }
    // A small gap along the normal need not be small along the
    // spokes of an oblique cap. Before contact, bound the whole
    // straight rim by its endpoints, including both ridge ends.
    if d.abs() < first
        && ring
            .iter()
            .any(|&(_, v)| v.length() * (first - d.abs()) > zone)
    {
        return None;
    }
    let mut destinations = ring.iter().map(|&(q, v)| q + v * first);
    let a = destinations.next()?;
    let Some(b) = destinations.find(|q| (*q - a).length() > zone) else {
        return Some(true);
    };
    Some(destinations.all(|q| (q - a).length() <= zone || (q - b).length() <= zone))
}

pub(super) fn all(body: &Brep, faces: &[FaceId], request: Request<'_>) -> bool {
    !faces.is_empty()
        && faces
            .iter()
            .all(|&id| closes(body, id, faces, request) == Some(true))
}

/// A cylindrical or spherical end can give the bevel a curved boundary and curved
/// spokes. Its two planar rails still meet on a straight line. Intersect
/// the supports in a section normal to that line. The ordinary deletion
/// must then certify the finite ends on the trimmed neighbouring faces.
fn rail_meeting(b: &Brep, id: FaceId, ids: &[FaceId], p: Point3, n: Vec3) -> Option<f64> {
    let f = b.face(id)?;
    let edges = f.loops().next()?.uses();
    if edges.len() != 4 {
        return None;
    }
    let mut rails = [None; 4];
    let mut curved = false;
    let mut generator = None;
    for (i, (rail, u)) in rails.iter_mut().zip(edges).enumerate() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if edge.fins().len() != 2 || ids.contains(&other) {
            return None;
        }
        let face = b.face(other)?;
        match face.surface() {
            Surface::Plane(_) if straight(edge) => *rail = outward_plane(face),
            Surface::Sphere(_) => curved = true,
            Surface::Cylinder(c) => {
                let axis = c.frame().z().as_vec();
                if straight(edge) && axis.dot(n).abs() <= 128. * f64::EPSILON {
                    generator = Some((face, edge.start().point(), i));
                }
                curved = true;
            }
            _ => return None,
        }
    }
    if !curved {
        return None;
    }
    if let Some((wall, q, i)) = generator {
        rails.rotate_left(i);
        let [None, Some((_, a)), Some(opposite), Some((_, b))] = rails else {
            return None;
        };
        return axial_meeting(wall, q, n, opposite, [a, b]);
    }
    let [a, b, c, d] = rails;
    let ((x, u), (y, v)) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c),
        (_, Some(b), _, Some(d)) => (b, d),
        _ => return None,
    };
    let along = u.cross(v);
    let vv = along.dot(along);
    let eps = 128. * f64::EPSILON;
    if vv <= eps || along.dot(n).abs() > eps * vv.sqrt() {
        return None;
    }
    // The moving plane must separate the two supports as a bevel.
    let alpha = n.cross(v).dot(along) / vv;
    let beta = u.cross(n).dot(along) / vv;
    if alpha <= eps || beta <= eps {
        return None;
    }
    Some(alpha * (x - p).dot(u) + beta * (y - p).dot(v))
}

/// A bevel running along the generator of a cylinder meets a plane
/// parallel to its axis. In a normal section the sharp corner is one
/// of two line-circle intersections. Keep the branch of the original
/// rail and require the moving normal between both support normals
/// throughout the sweep. The transverse caps stay fixed.
fn axial_meeting(
    wall: scx_brep::Face<'_>,
    q: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    ends: [Vec3; 2],
) -> Option<f64> {
    use scx_brep::FaceSide;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let origin = c.frame().origin();
    let eps = 128. * f64::EPSILON;
    if u.dot(axis).abs() > eps || ends.iter().any(|e| e.cross(axis).length() > eps) {
        return None;
    }
    let solid = |side| wall.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let t = axis.cross(u);
    let at = (x - origin).dot(u);
    let r = c.radius().mm();
    let d = (r - at.abs()) * (r + at.abs());
    if d <= eps * r * r {
        return None;
    }
    let from = q - origin;
    let y = from.dot(t);
    if y.abs() <= eps * r {
        return None;
    }
    let to = u * at + t * d.sqrt().copysign(y);
    let between = |v: Vec3| {
        let v = v * (sign * c.sense().sign() / r);
        let direction = u.cross(v);
        u.cross(n).dot(direction) > eps && n.cross(v).dot(direction) > eps
    };
    if !between(from - axis * from.dot(axis)) || !between(to) {
        return None;
    }
    Some((to - from).dot(n))
}
