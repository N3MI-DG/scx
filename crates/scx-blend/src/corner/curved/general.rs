// Written for solidcorex. Apache-2.0.
//! The least setbacks at a corner on any supports (row `PF6266`, slice 1): the rails beside
//! each face solved on the faces themselves, so a corner on NURBS faces (a body's NURBS
//! twin, a free-form face) has the least its analytic partner has, with no face read as a
//! plane or a quadric. The pin refuses these corners (`CornerUnsupported`); the closed forms
//! ([`super::super::clearing`] between planes, [`super::Ring::least`] beside quadrics) stay
//! for the corners they take ([`takes`] chooses up front, from the faces' surfaces).
//!
//! **The ring.** The corner's rounds and its other edges in [`super::ring_parts`]: a sharp
//! edge is a round of radius zero, its rail the edge itself, as [`super::super::clearing`]
//! takes one. Each face is beside two of them, `a` and `b`, and each of those has one other
//! face, `A` and `B`. Every surface is read with its normal `n` out of the material.
//!
//! **The crossing.** On face `i` the rails of `a` and `b` cross at the point `P = S_i(u_i,
//! v_i)` whose ball centres `P - s r_a n_i(P)` and `P - s r_b n_i(P)` are the centres of
//! balls touching `A` and `B` too: `Q_a - s r_a n_A(Q_a)` and `Q_b - s r_b n_B(Q_b)` for
//! feet `Q_a` on `A` and `Q_b` on `B` (`s` 1 at a convex corner, -1 at a concave one). Six
//! equations in the six parameters of `P`, `Q_a` and `Q_b`, solved by Newton in those
//! parameters from the vertex's feet on the three surfaces (each the surface's nearest point
//! to the vertex, [`Surface::invert`]), the Jacobian from the surfaces' second derivatives
//! (the normal's partials by Weingarten's form), at most [`STEPS`] steps, to `1e-13` of the
//! corner's size. A radius of zero makes `P` the foot on the other face: the rail meets the
//! sharp edge. A face between two sharp edges has no rail on it.
//!
//! **What is checked.** Every parameter found lies in its surface's domain; each ball's
//! centre has no point of its faces nearer than its radius (the certified nearest point,
//! [`Surface::invert`], so a fold or a far sheet of a face that comes nearer is refused, not
//! read as a contact). Each ball's centre lies as far along its round's edge as the plane
//! square to the edge through it ([`super::Round::along`], the pin's `along_edge`, an arc
//! length), and a round's least is the farther of its two faces'.
//!
//! **What is owed.** Newton finds a crossing on the branch it starts on, from the vertex;
//! that no other crossing lies nearer the vertex is not proved, and a foot inside a surface's
//! domain is not checked against the face's trim.
//!
//! **What is refused.** A corner whose edges and faces are not a ring
//! ([`SetbackError::NotRing`]); a crossing Newton does not find or a check above fails
//! ([`SetbackError::NoCrossing`] naming the face and the step); the budget or a stop.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::matrix::Matrix;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use super::{STEPS, ring_parts};
use crate::corner::{CrossingMiss, SetbackError};
use crate::{Bend, BlendAsk, Corner, CornerKind, Plan};

/// Whether `corner`'s least is solved on its faces here rather than in a closed form: some
/// face at it is not a plane, and either some face is no quadric (a NURBS, a torus, a
/// procedural surface) or an edge at it is left sharp, which the quadrics' ring does not
/// take. Read from the faces' planned surfaces, before anything is solved.
pub(crate) fn takes(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let (mut planes, mut quadrics) = (true, true);
    for &e in corner.blended().iter().chain(corner.others()) {
        let Some(edge) = body.edge(e) else {
            return false;
        };
        for fin in edge.fins() {
            let Some(face) = body.face(fin.face) else {
                return false;
            };
            match plan.surface_of(fin.face, face.surface()) {
                Surface::Plane(_) => {}
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => planes = false,
                _ => (planes, quadrics) = (false, false),
            }
        }
    }
    !(planes || (quadrics && corner.others().is_empty()))
}

/// One face at the corner: its surface, `1` or `-1` turning `S_u x S_v` out of the
/// material, and the vertex's foot on it.
struct Side<'a> {
    id: FaceId,
    surface: &'a Surface,
    out: f64,
    seed: Point2,
}

/// A surface's point, partials and unit normal out of the material, and the normal's
/// partials, at a parameter.
struct Station {
    p: Vec3,
    d: [Vec3; 2],
    n: Vec3,
    dn: [Vec3; 2],
}

impl Station {
    /// The ball centre `s r` in from the point along the normal, and its partials.
    fn centre(&self, sr: f64) -> (Vec3, [Vec3; 2]) {
        let [du, dv] = self.d;
        let [nu, nv] = self.dn;
        (self.p - self.n * sr, [du - nu * sr, dv - nv * sr])
    }
}

impl Side<'_> {
    /// The station at `uv`; `None` where the partials are not finite or their cross product
    /// vanishes.
    fn at(&self, uv: Point2) -> Option<Station> {
        // the span inside the domain: from below at a bounded direction's upper end
        let side = |d: ParamDomain, x: f64| match d {
            ParamDomain::Bounded(e) if x >= e.max() => Approach::Below,
            _ => Approach::Above,
        };
        let dom = self.surface.domain();
        let j = self
            .surface
            .jet::<2>(uv, [side(dom.u, uv.x), side(dom.v, uv.y)]);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let big = su.cross(sv);
        let len = big.length();
        if !(len > 0.0 && len.is_finite()) {
            return None;
        }
        let n = big * (1.0 / len);
        // Weingarten: the unit normal's partial is the cross product's, less its part along
        // the normal, over its length
        let turn = |b: Vec3| (b - n * n.dot(b)) * (self.out / len);
        let dn = [
            turn(suu.cross(sv) + su.cross(suv)),
            turn(suv.cross(sv) + su.cross(svv)),
        ];
        Some(Station {
            p: j.point(),
            d: [su, sv],
            n: n * self.out,
            dn,
        })
    }

    /// Whether `uv` lies in the surface's domain, to `tol` on the surface: a foot on a
    /// face's boundary (a sharp edge's rail is the edge) lands a rounding either side.
    fn holds(&self, uv: Point2, tol: f64) -> bool {
        let Some(st) = self.at(uv) else {
            return false;
        };
        let within = |d: ParamDomain, x: f64, speed: f64| match d {
            ParamDomain::Bounded(e) => {
                let slack = tol / speed;
                x >= e.min() - slack && x <= e.max() + slack
            }
            _ => d.holds(x),
        };
        let d = self.surface.domain();
        let [du, dv] = st.d;
        within(d.u, uv.x, du.length()) && within(d.v, uv.y, dv.length())
    }
}

/// `m x = f` for the 6 by 6 `m` in row-major order ([`Matrix::solve_linear_system`]);
/// `None` where it is near singular.
fn solve6(m: Vec<f64>, f: &[f64; 6]) -> Option<Vec<f64>> {
    let m = Matrix::from_row_major(6, 6, m).ok()?;
    let x = m.solve_linear_system(f).ok()?;
    (!x.near_singular && x.x.iter().all(|v| v.is_finite())).then_some(x.x)
}

/// The surface errors a solve passes on as the setback's.
fn from_surface(e: SurfaceError, face: FaceId) -> SetbackError {
    match e {
        SurfaceError::Exhausted(e) => SetbackError::Exhausted(e),
        SurfaceError::Stopped => SetbackError::Stopped,
        _ => SetbackError::NoCrossing {
            face,
            why: CrossingMiss::NoFoot,
        },
    }
}

/// The least setbacks of `corner`'s rounds solved on its faces (module docs), in the order
/// of its blended edges.
///
/// # Errors
///
/// [`SetbackError::NotRing`] where the corner is no ring of rounds and faces of one
/// convexity; [`SetbackError::NoCrossing`] where a crossing is not found or fails a check;
/// [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
pub(crate) fn least(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, SetbackError> {
    let v = corner.vertex();
    let not_ring = SetbackError::NotRing { vertex: v };
    let bend = match corner.kind() {
        CornerKind::Meet { bend: Some(bend) } => bend,
        CornerKind::Turn => {
            let mut bends = corner
                .blended()
                .iter()
                .map(|&e| super::super::bend_of(plan, e));
            let first = bends.next().flatten().ok_or(not_ring)?;
            if !bends.all(|b| b == Some(first)) {
                return Err(not_ring);
            }
            first
        }
        _ => return Err(not_ring),
    };
    let parts = ring_parts(body, plan, asks, corner, bend).ok_or(not_ring)?;
    let s = match bend {
        Bend::Convex => 1.0,
        Bend::Concave => -1.0,
    };
    let at = parts.at;
    let mut sides = Vec::with_capacity(parts.faces.len());
    for &id in &parts.faces {
        let face = body.face(id).ok_or(not_ring)?;
        let surface = plan.surface_of(id, face.surface());
        let out = super::face_out(body, id).ok_or(not_ring)?;
        let seed = surface
            .invert(at, None, None, budget, stop)
            .map_err(|e| from_surface(e, id))?
            .foot()
            .at;
        sides.push(Side {
            id,
            surface,
            out,
            seed,
        });
    }
    let tol = body.resolution().approx().mm();
    let scale = parts.rounds.iter().fold(1.0_f64, |m, r| m.max(r.radius));
    let size = scale.max(at.x.abs()).max(at.y.abs()).max(at.z.abs());
    let mut least = vec![0.0_f64; parts.rounds.len()];
    for (i, side) in sides.iter().enumerate() {
        stop.check().map_err(|_| SetbackError::Stopped)?;
        let miss = |why| SetbackError::NoCrossing { face: side.id, why };
        // the two rounds beside face i, and each one's other face
        let mut beside = parts
            .rounds
            .iter()
            .enumerate()
            .filter(|(_, r)| r.faces.contains(&i));
        let (Some((ka, ra)), Some((kb, rb))) = (beside.next(), beside.next()) else {
            return Err(not_ring);
        };
        if !(ra.radius > 0.0 || rb.radius > 0.0) {
            continue;
        }
        let other = |r: &super::Round| {
            let [f0, f1] = r.faces;
            sides.get(if f0 == i { f1 } else { f0 }).ok_or(not_ring)
        };
        let (fa, fb) = (other(ra)?, other(rb)?);
        let (sa, sb) = (s * ra.radius, s * rb.radius);
        let mut x = [
            side.seed.x,
            side.seed.y,
            fa.seed.x,
            fa.seed.y,
            fb.seed.x,
            fb.seed.y,
        ];
        let uv = |x: &[f64; 6], k: usize| {
            Point2::new(
                x.get(2 * k).copied().unwrap_or(f64::NAN),
                x.get(2 * k + 1).copied().unwrap_or(f64::NAN),
            )
        };
        let mut found = None;
        for _ in 0..STEPS {
            budget.charge(1).map_err(SetbackError::Exhausted)?;
            let (Some(pi), Some(pa), Some(pb)) =
                (side.at(uv(&x, 0)), fa.at(uv(&x, 1)), fb.at(uv(&x, 2)))
            else {
                return Err(miss(CrossingMiss::Singular));
            };
            let (ci_a, di_a) = pi.centre(sa);
            let (ci_b, di_b) = pi.centre(sb);
            let (ca, da) = pa.centre(sa);
            let (cb, db) = pb.centre(sb);
            let (ra3, rb3) = (ci_a - ca, ci_b - cb);
            let f = [ra3.x, ra3.y, ra3.z, rb3.x, rb3.y, rb3.z];
            if f.iter().map(|x| x.abs()).sum::<f64>() <= 1e-13 * size {
                found = Some((ci_a, ci_b));
                break;
            }
            let mut m = vec![0.0; 36];
            let mut put = |row: usize, col: usize, w: Vec3| {
                for (r, x) in [w.x, w.y, w.z].into_iter().enumerate() {
                    if let Some(slot) = m.get_mut((row + r) * 6 + col) {
                        *slot = x;
                    }
                }
            };
            for (k, ((ia, ib), (a, b))) in di_a
                .into_iter()
                .zip(di_b)
                .zip(da.into_iter().zip(db))
                .enumerate()
            {
                put(0, k, ia);
                put(3, k, ib);
                put(0, 2 + k, -a);
                put(3, 4 + k, -b);
            }
            let dx = solve6(m, &f).ok_or_else(|| miss(CrossingMiss::Singular))?;
            for (xk, d) in x.iter_mut().zip(dx) {
                *xk -= d;
            }
        }
        let (ca, cb) = found.ok_or_else(|| miss(CrossingMiss::NotFound))?;
        // a crossing behind the vertex along a round's edge claims nothing of it (as
        // `clearing`'s least is at least zero): a face whose rounds' crossings both lie
        // behind adds nothing, and its feet (on the faces continued past the vertex) are
        // not read
        let ahead = |r: &super::Round, c: Vec3| {
            let side = if r.forward {
                Approach::Above
            } else {
                Approach::Below
            };
            let j = r.curve.jet::<1>(r.start(), side);
            let [d] = j.d;
            let d = if r.forward { d } else { -d };
            r.radius > 0.0 && (Point3::ORIGIN + c - j.point).dot(d) > 0.0
        };
        let counts = [ahead(ra, ca), ahead(rb, cb)];
        if counts == [false; 2] {
            continue;
        }
        if !(side.holds(uv(&x, 0), tol) && fa.holds(uv(&x, 1), tol) && fb.holds(uv(&x, 2), tol)) {
            return Err(miss(CrossingMiss::OffDomain));
        }
        // no point of a ball's faces nearer its centre than its radius: the feet found are
        // the balls' contacts, not a fold's or a far sheet's
        for (c, r, faces, counts) in [
            (ca, ra.radius, [side, fa], counts[0]),
            (cb, rb.radius, [side, fb], counts[1]),
        ] {
            if !counts {
                continue;
            }
            let point = Point3::ORIGIN + c;
            for f in faces {
                let near = f
                    .surface
                    .invert(point, None, None, budget, stop)
                    .map_err(|e| from_surface(e, f.id))?
                    .foot()
                    .distance;
                if !(near >= r - 1e-9 * size) {
                    return Err(miss(CrossingMiss::NearerFoot));
                }
            }
        }
        for (k, c, r, counts) in [(ka, ca, ra, counts[0]), (kb, cb, rb, counts[1])] {
            if !counts {
                continue;
            }
            let d = r
                .along(Point3::ORIGIN + c, tol)
                .ok_or_else(|| miss(CrossingMiss::NoStation))?;
            let slot = least.get_mut(k).ok_or(not_ring)?;
            *slot = slot.max(d);
        }
    }
    least.truncate(corner.blended().len());
    Ok(least)
}
