// Written for solidcorex. Apache-2.0.
//! Option F on a torus, and on a rod once row `PF1992` lands (rows `PF6268`, `PF6270`; ruling
//! D95, reviews 1220zzME, 1221zzNS): the closing groove's two rims chamfered where the host
//! is not a sphere, so no cone section turned about a wall's normal is its rim's chamfer.
//!
//! The law is the sphere's ([`super`]): each rim's chamfer is its D59 section run on along the
//! whole rim its wall cuts in the host, and each wall's chamfer is kept on its own side of the
//! walls' bisector. Here the whole-rim chamfer is the blend's own: with `H_w` the half-space
//! wall `w` faces (the groove's air and the other wall's side), `T_w = P \ H_w` is the host cut
//! by wall `w` alone, whose rim on the wall is one closed loop, and `C_w` the equal chamfer of
//! that loop (held at every station, row `PF6269`). On wall `w`'s side `K_w` of the bisector
//! the part is `T_w` there (the other wall's cut lies wholly on the other side), so option F
//! is the part less, on each side, what its wall's whole-rim chamfer takes off there:
//!
//! `F = P \ ((T_a \ C_a) ∩ K_a) \ ((T_b \ C_b) ∩ K_b)`.
//!
//! Only the loop through the groove's rim is chamfered, so where a wall's plane also cuts the
//! host elsewhere (a torus's far side) that cut is no part of the removal. Past `s*` each
//! chamfer runs on round the host and closes on itself (row `PF6109`), as the sphere's does;
//! below it the two meet on the bisector.
//!
//! Where it applies: the groove's topology ([`super::groove`]), its host face an analytic
//! torus (the dispatch in [`super::chamfer_closing_groove`]; a cylinder is read here too, for
//! when a rod's whole-rim chamfer holds its setbacks, row `PF1992`), its walls analytic
//! planes meeting in a concave root, and mirror geometry (the bisector takes the host onto
//! itself, where the two chamfers meet on it: the truth's equal-q trim, t2 zzQK; a tilted
//! torus groove is the blend's). Every other face of the part is the blend's business inside
//! `C_w` (a rod's end discs).
//!
//! Cost: two blocks per wall and the bisector, two equal chamfers of a closed rim, eight
//! Booleans, on one allowance.

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_make::{MakeError, block};
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Groove, GrooveTipError, SAME_AXIS, booled, middle, refused};
use crate::carry_on::own;
use crate::insert::{Blended, InsertError, MadeFace};
use crate::{BlendAsk, BlendOptions};

/// The equal chamfer of `asks` (one distance) on the groove `g` of `body` whose host is a
/// cylinder or a torus, as option F (module docs); `None`, nothing done, where it does not
/// apply.
///
/// # Errors
///
/// Once it applies: a wall's whole-rim chamfer's refusal as the blend gives it, and
/// [`InsertError::GrooveTip`] for a Boolean, a block, or a result not sound.
pub(super) fn option_f(
    body: &Brep,
    asks: &[BlendAsk],
    g: &Groove,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(host) = body.face(g.ball).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let tips = g.tips.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    let [Some(t0), Some(_)] = tips else {
        return Ok(None);
    };
    let [(w0, rim0), (w1, rim1)] = &g.walls;
    let (Some(&e0), Some(&e1)) = (rim0.first(), rim1.first()) else {
        return Ok(None);
    };
    let (Some(m0), Some(m1)) = (middle(body, e0), middle(body, e1)) else {
        return Ok(None);
    };
    // each wall a plane, its normal into its material, the other wall's rim on its outer
    // side (the root is concave)
    let mut axes = [Vec3::ZERO; 2];
    for (k, (w, other)) in [(*w0, m1), (*w1, m0)].into_iter().enumerate() {
        let Some(Surface::Plane(p)) = body.face(w).map(|f| f.surface().clone()) else {
            return Ok(None);
        };
        let Some(out) = crate::chain::outward(body, w, Vec3::from(p.frame().z())) else {
            return Ok(None);
        };
        if (other - p.frame().origin()).dot(-out) >= -zone {
            return Ok(None);
        }
        if let Some(a) = axes.get_mut(k) {
            *a = -out;
        }
    }
    let [a0, a1] = axes;
    // the bisector through the root, its normal towards wall 0's side
    let Some(n) = (a0 - a1)
        .normalized()
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    if !mirrors(&host, n, t0, zone) {
        return Ok(None);
    }
    let Some(reach) = body.bounding_box().map(|b| b.max_distance_to_point(t0)) else {
        return Ok(None);
    };
    // from here the plan applies: where it does not build, that is the answer
    let tip = g.tips[0];
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let mut removals = Vec::with_capacity(2);
    let mut made_by = Vec::with_capacity(2);
    for ((axis, side), (w, rim)) in [(a0, n), (a1, -n)].into_iter().zip(&g.walls) {
        let Some(&first) = rim.first() else {
            return Ok(None);
        };
        let at = middle(body, first).unwrap_or(t0);
        let away =
            half_space(t0, -axis, reach, &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
        let alone = booled(body, &away, BooleanOp::Subtract, &mut budget, cx)
            .map_err(|e| refused(e, tip, cx))?
            .body;
        let Some(loop_edges) = rim_loop(&alone, t0, axis, at, zone) else {
            return Err(refused(GrooveTipError::NoConeFace, tip, cx));
        };
        let Some(ask) = asks.first() else {
            return Ok(None);
        };
        let whole = BlendAsk {
            edges: loop_edges,
            size: ask.size.clone(),
            section: ask.section,
        };
        // the blend's own chamfer of the wall's whole rim (row PF6269 holds its setbacks)
        let chamfered = cx.metered(&mut budget, |cx| {
            crate::insert::blend_with(&alone, &[whole], opts, cx)
        })?;
        let ring = booled(
            &alone,
            &chamfered.done.body,
            BooleanOp::Subtract,
            &mut budget,
            cx,
        )
        .map_err(|e| refused(e, tip, cx))?
        .body;
        let keep = half_space(t0, side, reach, &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
        let kept = booled(&ring, &keep, BooleanOp::Intersect, &mut budget, cx)
            .map_err(|e| refused(e, tip, cx))?
            .body;
        removals.push(kept);
        let surfaces: Vec<(Surface, crate::MadeBlend)> = chamfered
            .made
            .iter()
            .filter_map(|m| {
                let f = chamfered.done.body.face(m.face)?;
                Some((f.surface().clone(), m.blend.clone()))
            })
            .collect();
        made_by.push((*w, rim.clone(), surfaces));
    }
    let [r0, r1] = removals.as_slice() else {
        return Ok(None);
    };
    let first =
        booled(body, r0, BooleanOp::Subtract, &mut budget, cx).map_err(|e| refused(e, tip, cx))?;
    let second = booled(&first.body, r1, BooleanOp::Subtract, &mut budget, cx)
        .map_err(|e| refused(e, tip, cx))?;
    let done = first.then(second);
    if done.body.faces().len() == 0 {
        return Err(refused(GrooveTipError::LeavesNone, tip, cx));
    }
    if let Some(p) = scx_check::pinched(&done.body).first() {
        let at = done.body.vertex(p.vertex).map(scx_brep::Vertex::point);
        return Err(refused(
            GrooveTipError::Broken {
                at: at.unwrap_or(t0),
            },
            tip,
            cx,
        ));
    }
    // the made faces: the result's faces on a wall's whole-rim chamfer's made surfaces, each
    // named by the wall's first asked rim edge
    let mut made = Vec::new();
    for (_, rim, surfaces) in &made_by {
        let Some(&edge) = rim.first() else {
            continue;
        };
        let ask = asks
            .iter()
            .position(|a| a.edges.contains(&edge))
            .unwrap_or(0);
        let before = made.len();
        for f in done.body.faces() {
            if let Some((_, blend)) = surfaces.iter().find(|(s, _)| s == f.surface()) {
                made.push(MadeFace {
                    face: f.id(),
                    edge,
                    chain: 0,
                    ask,
                    blend: blend.clone(),
                });
            }
        }
        if made.len() == before {
            return Err(refused(GrooveTipError::NoConeFace, tip, cx));
        }
    }
    let changes = own(done.changes, &made);
    let mut out = done.body;
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, Vec::new(), Vec::new(), budget.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// Whether the plane through `at` square to `n` takes `host` onto itself: a cylinder's or a
/// torus's axis in the plane through its centre, or square to it (a torus's centre on it).
fn mirrors(host: &Surface, n: Vec3, at: Point3, zone: f64) -> bool {
    let (frame, centred) = match host {
        Surface::Cylinder(c) => (c.frame(), false),
        Surface::Torus(t) => (t.frame(), true),
        _ => return false,
    };
    let (o, z) = (frame.origin(), Vec3::from(frame.z()));
    let on = (o - at).dot(n).abs() <= zone;
    let across = z.dot(n).abs();
    // the axis in the plane: the centre (a point of the axis) on it
    let lies_in = across <= SAME_AXIS && on;
    // the axis square to the plane: a cylinder is its own image, a torus only about its
    // centre's plane
    let square = 1.0 - across <= SAME_AXIS && (!centred || on);
    lies_in || square
}

/// The half-space on the `n` side of the plane through `at` square to `n`, as a block
/// holding every point within `reach` of `at` on that side.
///
/// # Errors
///
/// The block's, [`GrooveTipError::Tool`].
fn half_space(
    at: Point3,
    n: Vec3,
    reach: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, GrooveTipError> {
    let defect = || GrooveTipError::Tool(MakeError::Defect(scx_make::Defect::PlaneFrame));
    let hint = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let square = Frame::new(at, n, hint).ok_or_else(defect)?;
    let (x, y) = (Vec3::from(square.x()), Vec3::from(square.y()));
    // twice the reach and a margin on each side (the reach is a box's corner distance)
    let side = 2.0 * reach * (1.0 + super::MARGIN);
    let corner = at - x * (side / 2.0) - y * (side / 2.0);
    let frame = Frame::new(corner, n, x).ok_or_else(defect)?;
    let size = Length::from_mm(side);
    Ok(cx
        .metered(budget, |cx| block(&frame, [size; 3], cx))
        .map_err(GrooveTipError::Tool)?
        .body)
}

/// The edges of the loop of `body`'s face on the plane through `at` square to `axis` whose
/// box holds `point` (the groove rim's middle, on that loop): the wall's whole rim on the host
/// cut by that wall alone. `None` where no such face holds it.
fn rim_loop(body: &Brep, at: Point3, axis: Vec3, point: Point3, zone: f64) -> Option<Vec<EdgeId>> {
    let on_wall = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Plane(p) => {
            Vec3::from(p.frame().z()).cross(axis).length() <= SAME_AXIS
                && (p.frame().origin() - at).dot(axis).abs() <= zone
        }
        _ => false,
    };
    let faces: Vec<FaceId> = body
        .faces()
        .filter(on_wall)
        .map(scx_brep::Face::id)
        .collect();
    for f in faces {
        for lp in body.face(f)?.loops() {
            let edges: Vec<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
            let holds = edges.iter().any(|&e| {
                body.edge(e)
                    .and_then(scx_brep::Edge::bounding_box)
                    .is_some_and(|b| b.contains_point(point, zone))
            });
            if holds {
                return Some(edges);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::fmath;
    use scx_num::frame::Sense;
    use scx_surface::{Cylinder, Torus};

    use super::*;

    /// Option F trims the two chamfers on the walls' bisector, which holds only where that
    /// plane mirrors the host: off it the two bevels cross the plane in different curves and
    /// the trim leaves a step. So a slit turned about z on the case lab's torus (tube 10 about z
    /// through (0, -35, 0)) or on its rod along x is the blend's, at 15 and 20 degrees as at a
    /// hundredth; only the untilted slit is option F's.
    #[test]
    fn a_tilted_slit_is_not_option_f() {
        let mm = Length::from_mm;
        let ring = Frame::new(Point3::new(0.0, -35.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let rod = Frame::new(Point3::new(-40.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let torus = Surface::Torus(Torus::new(ring, mm(35.0), mm(10.0), Sense::Forward).unwrap());
        let cylinder = Surface::Cylinder(Cylinder::new(rod, mm(10.0), Sense::Forward).unwrap());
        for (tilt, option_f) in [(0.0_f64, true), (0.01, false), (15.0, false), (20.0, false)] {
            let (sn, c) = fmath::sin_cos(tilt.to_radians());
            // the bisector's normal, x turned about z; the root's tip on y turned the same
            let (n, tip) = (Vec3::new(c, sn, 0.0), Point3::new(-6.0 * sn, 6.0 * c, 8.0));
            for host in [&torus, &cylinder] {
                assert_eq!(mirrors(host, n, tip, 1e-5), option_f, "{tilt} {host:?}");
            }
        }
    }
}
