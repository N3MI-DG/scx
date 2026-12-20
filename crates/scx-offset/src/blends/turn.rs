// Written for solidcorex. Apache-2.0.
//! Prepare one selection and require every carried blend on the new supports.
use super::{
    AskSize, BlendWhy, Brep, Carried, Cx, Done, EdgeShape, FaceId, Length, Moves, OffsetError,
    Picks, Section, Surface, found, rebuild, unsupported,
};
use scx_brep::{Edge, Face, FaceSide};
use scx_curve::Curve;

/// A fixed selection during a drag. The original body stays borrowed by
/// the caller, so this cannot be reused with a different set of faces.
#[derive(Debug)]
pub(crate) struct Turn {
    carried: Vec<Carried>,
    sharp: Done<scx_local::Moved>,
}

pub(crate) fn prepare_turn(
    body: &Brep,
    faces: &[FaceId],
    chamfers: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Turn>, OffsetError> {
    let mark = cx.scratch.owed_mark();
    let asks: Vec<_> = faces.iter().map(|&id| (id, Length::ZERO)).collect();
    let mut carried = found(body, &asks, Moves::Turned, Picks::Not, cx)?;
    for &id in chamfers {
        if faces.contains(&id) || carried.iter().any(|c| c.face == id) {
            return Err(unsupported(id, BlendWhy::Supports));
        }
        carried.push(bevel(body, id, faces).ok_or_else(|| unsupported(id, BlendWhy::Size))?);
    }
    if carried.is_empty() {
        return Ok(None);
    }
    let gone: Vec<_> = carried.iter().map(|c| c.face).collect();
    let mut sharp = scx_local::delete_faces(body, &gone, cx)
        .map_err(OffsetError::Local)?
        .kind();
    sharp.settle(cx.scratch, mark);
    Ok(Some(Turn { carried, sharp }))
}

impl Turn {
    pub(crate) fn apply(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        apply_turn(body, &self.carried, self.sharp.clone(), cx, step)
    }

    pub(crate) fn once(
        self,
        body: &Brep,
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
    ) -> Result<Done<scx_local::Moved>, OffsetError> {
        apply_turn(body, &self.carried, self.sharp, cx, step)
    }
}

/// A valid sharp crease is still a failed direct edit. Require the
/// descendants on *both* supports, including after a change of topology.
fn apply_turn(
    body: &Brep,
    carried: &[Carried],
    sharp: Done<scx_local::Moved>,
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<scx_local::Moved>, OffsetError>,
) -> Result<Done<scx_local::Moved>, OffsetError> {
    let out = rebuild(body, carried, sharp, cx, |b, cx| step(b, cx).map(Some))?;
    for c in carried {
        let mut found = false;
        for id in out.changes.faces.kept(c.face) {
            let Some(face) = out.body.face(id) else {
                continue;
            };
            if let (Section::Circle, AskSize::Radius(r), Surface::Cylinder(q)) =
                (&c.section, &c.size, face.surface())
                && (r.mm() - q.radius().mm()).abs() > body.resolution().zone().mm()
            {
                return Err(unsupported(c.face, BlendWhy::Size));
            }
            for support in c.supports {
                let peers = out.changes.faces.kept(support);
                let mut rail = false;
                for u in face.uses() {
                    let edge = u.edge();
                    if let Some(peer) = edge
                        .fins()
                        .find(|n| n.face != id && peers.contains(&n.face))
                    {
                        if c.section == Section::Circle
                            && !tangent(&out.body, face, edge, peer.face, cx)?
                        {
                            return Err(unsupported(c.face, BlendWhy::NotExact));
                        }
                        rail = true;
                    }
                }
                if !rail {
                    return Err(unsupported(c.face, BlendWhy::Supports));
                }
            }
            found = true;
        }
        if !found {
            return Err(unsupported(c.face, BlendWhy::NoEdge));
        }
    }
    Ok(out)
}

fn side(f: Face<'_>) -> f64 {
    if f.shell(FaceSide::Front).region().is_solid() {
        -1.
    } else {
        1.
    }
}

/// On a straight rail the radial vector before normalising is affine.
/// At both ends it must equal the signed plane normal times the radius,
/// hence everywhere in between. Comparing vectors also resolves angles
/// so small that their cosine rounds to one.
fn tangent(
    body: &Brep,
    round: Face<'_>,
    edge: Edge<'_>,
    peer: FaceId,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some(support) = body.face(peer) else {
        return Ok(false);
    };
    if let (
        Surface::Cylinder(c),
        Surface::Plane(p),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        },
    ) = (round.surface(), support.surface(), edge.shape())
    {
        let n = p.frame().z().as_vec() * (side(support) * side(round) * c.sense().sign());
        let z = c.frame().z().as_vec();
        let r = c.radius().mm();
        let tol = body
            .resolution()
            .zone()
            .mm()
            .min(scx_local::TANGENT_ANGLE * r);
        return Ok([edge.start(), edge.end()].iter().all(|v| {
            let d = v.point() - c.frame().origin();
            (d - z * d.dot(z) - n * r).length() <= tol
        }));
    }
    crate::standing::tangent(body, edge.id(), cx)
}

/// A flat face has no intrinsic chamfer tag. When named, read a pair
/// of parallel straight rails. The distance from one to the opposite
/// plane divided by the sine of the wedge angle is its setback.
fn bevel(body: &Brep, id: FaceId, picks: &[FaceId]) -> Option<Carried> {
    let f = body.face(id)?;
    if !matches!(f.surface(), Surface::Plane(_)) || f.loops().count() != 1 {
        return None;
    }
    let rails: Vec<_> = f
        .uses()
        .filter_map(|u| {
            let e = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = e.shape()
            else {
                return None;
            };
            let other = e.fins().find(|n| n.face != id)?.face;
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            let a = e.start().point();
            Some((
                other,
                p.frame(),
                a,
                (e.end().point() - a).normalized()?.as_vec(),
            ))
        })
        .collect();
    let mut result = None;
    for &(a, p, x, u) in &rails {
        if !picks.contains(&a) {
            continue;
        }
        for &(b, q, y, v) in &rails {
            if a == b
                || (picks.contains(&b) && a > b)
                || u.cross(v).length() > scx_local::TANGENT_ANGLE
            {
                continue;
            }
            let n = p.z().as_vec();
            let m = q.z().as_vec();
            let sine = n.cross(m).length();
            if sine <= scx_local::TANGENT_ANGLE {
                continue;
            }
            let left = (x - q.origin()).dot(m).abs() / sine;
            let right = (y - p.origin()).dot(n).abs() / sine;
            let tol = body.resolution().zone().mm();
            if left <= tol || (left - right).abs() > tol {
                continue;
            }
            if result.is_some() {
                return None;
            }
            result = Some(Carried {
                face: id,
                supports: [a, b],
                size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(left))),
                section: Section::Chord,
                route: super::Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            });
        }
    }
    result
}
