// Written for solidcorex. Apache-2.0.
//! A smaller round between two cylindrical walls that meet a rounded planar rim, in two passes
//! (row `PF6517`; the pin's #34094, `blend::blend_corner::mixed_saddle::curved_rim_plan` and
//! `wall_mitre`): the rim first, then the wall's round running on along the rim's mitre.
//!
//! On a plane square to the two walls the rim's rounds are tori (a straight part of the rim
//! gives a cylinder). At a wall edge their crossing, the rim's mitre, leaves along the walls'
//! common ruling and ends where the rim's rails cross on the plane. There the two rounds'
//! normals agree, so a smaller ball rolled along the crossing closes up at that point
//! ([`crate::TraceEnd::Vanishes`]): the corner needs no setback, which a neighbouring mitre of
//! the same rim can cut off (a scalloped knob: the side left between two scallops is shorter
//! than the two setbacks on it).
//!
//! The single pass builds such a corner with a setback fill wherever the setback has room, so
//! this plan is read only after every other route refused the corner, as the pin reads it
//! (`crate::insert`'s `curved_rim_in_passes`): a selection that builds keeps its result.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::saddle::{Along, Saddle, SaddleCorner};
use super::{ball_round, bend_of};
use crate::on_edge::{face_edges, faces_of};
use crate::plan::Plan;
use crate::{BlendAsk, BlendOptions, CornerChoice};

/// How square (a sine) the walls stand to the plane: the rounding a mitre's two evaluations
/// agree within (the pin's `section_mitre::AGREE`).
const SQUARE: f64 = 1e-12;

/// The passes of `asks` where they are the whole rim of a plane face at one radius `r` and
/// smaller rounds on edges between two cylinders square to that plane, at least one of them
/// ending on the rim (module docs): the rim's edges first, with each such end's join. All are
/// a ball's circular rounds, the three edges at each join are of one convexity and the only
/// ones there, and the wall edge is longer than `r` by the resolution. `None` where any of
/// this fails, or a corner style is picked at a join.
///
/// Work: one pass over the asks, the rim face's edges and each smaller edge's ends.
pub(crate) fn curved_rim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Option<Saddle> {
    let mut picked: Vec<(EdgeId, f64)> = Vec::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        if !ball_round(plan, asks, e) {
            return None;
        }
        // an edge's own ask, not its chain's first
        let own = asks.iter().find(|a| a.edges.contains(&e))?;
        picked.push((e, own.size.radius()?.mm()));
    }
    let r = picked.iter().map(|&(_, s)| s).fold(0.0, f64::max);
    let (rim, walls): (Vec<_>, Vec<_>) = picked.iter().partition(|&&(_, s)| s >= r);
    let rim: Vec<EdgeId> = rim.into_iter().map(|(e, _)| e).collect();
    if walls.is_empty() || rim.len() < 2 {
        return None;
    }
    // the whole rim together: an edge of it not asked still ends at a turn of the rim, which
    // decides where the rails beside it stop
    let (plane, normal) = faces_of(body, *rim.first()?).into_iter().find_map(|f| {
        let Surface::Plane(p) = body.face(f)?.surface() else {
            return None;
        };
        let all = face_edges(body, f);
        (all.len() == rim.len() && all.iter().all(|e| rim.contains(e)))
            .then(|| (f, Vec3::from(p.frame().z())))
    })?;
    let room = r + body.resolution().approx().mm();
    let mut corners = Vec::new();
    for (wall, radius) in walls {
        let edge = body.edge(wall)?;
        let ends = edge.ends();
        for v in ends {
            let star: Vec<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
            let on_rim: Vec<EdgeId> = star.iter().copied().filter(|e| rim.contains(e)).collect();
            if on_rim.is_empty() {
                continue;
            }
            let &[left, right] = on_rim.as_slice() else {
                return None;
            };
            if left == right || star.len() != 3 || opts.corner_style(v) != CornerChoice::Auto {
                return None;
            }
            // the walls' common ruling, so as long as its ends are apart
            let [a, b] = ends;
            let long = (body.vertex(a)?.point() - body.vertex(b)?.point()).length();
            let sides = faces_of(body, wall);
            let square = |f: &FaceId| {
                body.face(*f).is_some_and(|x| {
                    matches!(x.surface(), Surface::Cylinder(c)
                        if Vec3::from(c.frame().z()).cross(normal).length()
                            <= SQUARE * normal.length())
                })
            };
            if long <= room || sides.len() != 2 || !sides.iter().all(square) {
                return None;
            }
            let bend = bend_of(plan, wall)?;
            if [left, right]
                .iter()
                .any(|&e| bend_of(plan, e) != Some(bend))
            {
                return None;
            }
            corners.push(SaddleCorner {
                vertex: v,
                odd: left,
                pair: [wall, wall],
                runs: [vec![wall], Vec::new()],
                radius,
                along: Along::Mitre { plane },
            });
        }
    }
    (!corners.is_empty()).then_some(Saddle {
        first: rim,
        corners,
    })
}

/// The one edge of `at` between two faces the first pass made (`made`) that runs from an end of
/// `pieces`, what that pass left of a wall edge, to a vertex of one of `planes`, what it left
/// of the rim's plane: the rim's mitre over the wall edge. `None` where there is none (a turn
/// swept or filled there) or more than one.
pub(crate) fn wall_mitre(
    at: &Brep,
    made: &[FaceId],
    pieces: &[EdgeId],
    planes: &[FaceId],
) -> Option<EdgeId> {
    let ends: Vec<VertexId> = pieces
        .iter()
        .filter_map(|&e| at.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    let on_plane = |v: VertexId| {
        at.vertex(v).is_some_and(|x| {
            x.edges()
                .any(|e| e.fins().any(|f| planes.contains(&f.face)))
        })
    };
    let mut mitres = at.edges().filter(|e| {
        let sides = faces_of(at, e.id());
        let [u, v] = e.ends();
        sides.len() == 2
            && sides.iter().all(|f| made.contains(f))
            && ((ends.contains(&u) && on_plane(v)) || (ends.contains(&v) && on_plane(u)))
    });
    match (mitres.next(), mitres.next()) {
        (Some(e), None) => Some(e.id()),
        _ => None,
    }
}
