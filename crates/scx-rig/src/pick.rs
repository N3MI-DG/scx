// Written for solidcorex. Apache-2.0.
//! A traced pick read on an operand.
//!
//! The rig traces a selection as `{kind, picked: [{index, at}], points, tolerance}`: each
//! picked entity's index in the traced body's record order, and its place (`at`: an edge's two
//! ends, a vertex's point; empty for a face), with the points the user picked by and the pick
//! aperture. On a body opened from the traced record ([`Operand::index`]) a pick is read by
//! its index. On a body scx built itself (the whole-case chain) the record's order means
//! nothing, so a pick is read by its place: an edge by its two ends, a vertex by its point
//! (each within the body's coincidence zone), a face by the nearest face to its pick point
//! within the aperture, the first of equal ones (`scx_bodyq::pick_by_points`, `Tie::First`).
//!
//! A pick that names nothing lands [`Land::Input`] with the bare reason; the op's mapping puts
//! its own name before it.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, Entity, EntityKind, FaceId, VertexId};
use scx_import_sc::RecordIndex;
use scx_import_sc::Value as Json;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::json::{get, num};

use crate::Land;
use crate::profile::point;

/// An operand body and, where it was opened from a traced record, where each record entity
/// went.
#[derive(Debug, Clone, Copy)]
pub struct Operand<'a> {
    /// The body.
    pub body: &'a Brep,
    /// The record's entities' ids in `body`; `None` for a body scx built.
    pub index: Option<&'a RecordIndex>,
}

impl<'a> Operand<'a> {
    /// A body scx built: picks are read by their places.
    #[must_use]
    pub const fn built(body: &'a Brep) -> Self {
        Self { body, index: None }
    }

    /// A body opened from a traced record: picks are read by their record indices.
    #[must_use]
    pub const fn opened(body: &'a Brep, index: &'a RecordIndex) -> Self {
        Self {
            body,
            index: Some(index),
        }
    }
}

/// The record indices of `sel`'s picks.
///
/// # Errors
///
/// [`Land::Input`] for a selection with no picks, or a traced miss (a pick with no index).
pub fn indices(sel: &Json) -> Result<Vec<usize>, Land> {
    get(sel, "picked")
        .as_array()
        .ok_or_else(|| Land::Input("no picks".into()))?
        .iter()
        .map(|p| {
            get(p, "index")
                .as_u64()
                .and_then(|i| usize::try_from(i).ok())
                .ok_or_else(|| Land::Input("a traced miss".into()))
        })
        .collect()
}

fn places(sel: &Json) -> Result<Vec<Vec<Point3>>, Land> {
    get(sel, "picked")
        .as_array()
        .ok_or_else(|| Land::Input("no picks".into()))?
        .iter()
        .map(|p| {
            get(p, "at")
                .as_array()
                .ok_or_else(|| Land::Input("no place".into()))?
                .iter()
                .map(|q| point(q).ok_or_else(|| Land::Input("place".into())))
                .collect()
        })
        .collect()
}

fn by_index<T: Copy>(ids: &[T], at: &[usize], what: &str) -> Result<Vec<T>, Land> {
    at.iter()
        .map(|&i| {
            ids.get(i)
                .copied()
                .ok_or_else(|| Land::Input(format!("{what} out of range")))
        })
        .collect()
}

/// The one entity a place names, or the input landing for none or several.
fn one<T: Copy>(found: &[T], what: &str) -> Result<T, Land> {
    match found {
        [x] => Ok(*x),
        [] => Err(Land::Input(format!("no {what} at its place"))),
        _ => Err(Land::Input(format!("several {what}s at its place"))),
    }
}

/// The edges `sel` picks on `o`, each pick's run ([`edge_runs`]) in order.
///
/// # Errors
///
/// As [`edge_runs`].
pub fn edges(sel: &Json, o: Operand<'_>, cx: &Cx<'_>) -> Result<Vec<EdgeId>, Land> {
    Ok(edge_runs(sel, o, cx)?.into_iter().flatten().collect())
}

/// For each of `sel`'s picks the edges it names on `o`: on an opened body the one edge of its
/// index; on a built body its run, the edges from one end of its place to the other.
///
/// A run is one edge whose ends are the place's two ends (as before row `PF5460`), or the
/// pieces of one smooth edge that scx parts where the pin keeps it whole (a seam's end on it,
/// row `PF5460`): edges stepped end to end, each across a vertex where only a seam parts the
/// curve or a bare vertex where it runs on between the same two faces
/// ([`scx_blend::seam_continuation`], the blend's own `seam_step`). A corner, a branch or a
/// change of faces ends a run, so no walk crosses them.
///
/// One candidate (one edge or one run) is the pick. Where several join the two ends (a
/// notch's arc on a cap and its wall's curve down into a cone, both from the arc's ends),
/// the pick's point (`points[i]` for pick `i`, where there is one point per pick) chooses
/// among those within the pick's aperture (`tolerance`): the nearest, when the runner-up is
/// farther by more than the two pieces' coincidence (the body's resolution, or a larger
/// recorded accuracy). None within it, or two as near within that coincidence (a point on or
/// a rounding off a vertex two runs share), name several edges.
///
/// # Errors
///
/// [`Land::Input`] for a pick that names no edge, or (by place) several; a distance the
/// body's query refuses as [`Land::Refused`]; a seam step's refusal as [`Land::Refused`].
pub fn edge_runs(sel: &Json, o: Operand<'_>, cx: &Cx<'_>) -> Result<Vec<Vec<EdgeId>>, Land> {
    if let Some(ix) = o.index {
        return Ok(by_index(&ix.edges, &indices(sel)?, "edge")?
            .into_iter()
            .map(|e| vec![e])
            .collect());
    }
    let zone = o.body.resolution().zone().mm();
    let picks = places(sel)?;
    let pts: Vec<Point3> = get(sel, "points")
        .as_array()
        .map_or_else(Vec::new, |a| a.iter().filter_map(point).collect());
    let aperture = num(get(sel, "tolerance"));
    picks
        .iter()
        .enumerate()
        .map(|(i, at)| {
            let [a, b] = at.as_slice() else {
                return Err(Land::Input("an edge's place is its two ends".into()));
            };
            let found = runs(o.body, *a, *b, zone)?;
            match (found.as_slice(), pts.get(i), aperture) {
                ([one], _, _) => Ok(one.clone()),
                ([], _, _) => Err(Land::Input("no edge at its place".into())),
                (_, Some(&p), Some(r)) if pts.len() == picks.len() => {
                    nearest(o.body, found, p, r, cx)
                }
                _ => Err(Land::Input("several edges at its place".into())),
            }
        })
        .collect()
}

/// The candidates for a pick placed from `a` to `b` (each end within `zone`; [`edge_runs`]):
/// each edge with those ends, then each run of two or more pieces of one smooth edge from
/// `a` to `b`.
fn runs(body: &Brep, a: Point3, b: Point3, zone: f64) -> Result<Vec<Vec<EdgeId>>, Land> {
    let near = |v: VertexId, p: Point3| {
        body.vertex(v)
            .is_some_and(|x| (x.point() - p).length() <= zone)
    };
    let refused = |w: scx_blend::TraceError| Land::Refused(format!("seam_continuation: {w}"));
    let mut out: Vec<Vec<EdgeId>> = body
        .edges()
        .filter(|e| {
            let [s, t] = e.ends();
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map(|e| vec![e.id()])
        .collect();
    let mut pieces: Vec<Vec<EdgeId>> = Vec::new();
    for e in body.edges() {
        let [s0, t0] = e.ends();
        for (s, t) in [(s0, t0), (t0, s0)] {
            if !near(s, a) || near(t, b) {
                continue;
            }
            // `e` stepped on across the vertices where only a seam parts its curve
            let mut run = vec![e.id()];
            let (mut cur, mut w) = (e.id(), t);
            while !near(w, b) {
                let Some(n) = scx_blend::seam_continuation(body, cur, w).map_err(refused)? else {
                    break;
                };
                let Some(x) = body.edge(n).filter(|_| !run.contains(&n)) else {
                    break;
                };
                let [p, q] = x.ends();
                run.push(n);
                (cur, w) = (n, if p == w { q } else { p });
            }
            if near(w, b) {
                let mut key = run.clone();
                key.sort_unstable();
                if !pieces.iter().any(|r| {
                    let mut k = r.clone();
                    k.sort_unstable();
                    k == key
                }) {
                    pieces.push(run);
                }
            }
        }
    }
    out.extend(pieces);
    Ok(out)
}

/// The candidate of `found` nearest `p` among those within `aperture` of it, when it is
/// distinguishably nearest: its distance (that of its piece nearest `p`) short of the
/// runner-up's by more than the two pieces' coincidence (`scx_bodyq::pick_apart`, the rule the
/// point picker's ambiguous tie uses). None within, or a runner-up within the coincidence (a
/// point on a vertex two runs share, or rounded off it), name several edges (review 1218zz8).
fn nearest(
    body: &Brep,
    found: Vec<Vec<EdgeId>>,
    p: Point3,
    aperture: f64,
    cx: &Cx<'_>,
) -> Result<Vec<EdgeId>, Land> {
    let mut best: Vec<(f64, EdgeId, Vec<EdgeId>)> = Vec::new();
    for run in found {
        let mut near: Option<(f64, EdgeId)> = None;
        for &e in &run {
            let x = scx_bodyq::edge_distance(body, e, p, &mut cx.budget(), cx.stop)
                .map_err(|w| Land::Refused(format!("edge_distance: {w}")))?
                .mm();
            if near.is_none_or(|(d, _)| x < d) {
                near = Some((x, e));
            }
        }
        if let Some((d, e)) = near.filter(|&(d, _)| d <= aperture) {
            best.push((d, e, run));
        }
    }
    best.sort_by(|x, y| x.0.total_cmp(&y.0));
    match best.as_slice() {
        [(_, _, run)] => Ok(run.clone()),
        [(d0, e0, run), (d1, e1, _), ..]
            if d1 - d0 > scx_bodyq::pick_apart(body, Entity::Edge(*e0), Entity::Edge(*e1)) =>
        {
            Ok(run.clone())
        }
        _ => Err(Land::Input("several edges at its place".into())),
    }
}

/// The vertices `sel` picks on `o`.
///
/// # Errors
///
/// [`Land::Input`] for a pick that names no vertex, or (by place) several.
pub fn vertices(sel: &Json, o: Operand<'_>) -> Result<Vec<VertexId>, Land> {
    if let Some(ix) = o.index {
        return by_index(&ix.vertices, &indices(sel)?, "vertex");
    }
    let zone = o.body.resolution().zone().mm();
    places(sel)?
        .into_iter()
        .map(|at| {
            let [a] = at.as_slice() else {
                return Err(Land::Input("a vertex's place is its point".into()));
            };
            let found: Vec<VertexId> = o
                .body
                .vertices()
                .filter(|v| (v.point() - *a).length() <= zone)
                .map(scx_brep::Vertex::id)
                .collect();
            one(&found, "vertex")
        })
        .collect()
}

/// The faces `sel` picks on `o`: on a built body, for each pick point the nearest face within
/// the selection's aperture.
///
/// # Errors
///
/// [`Land::Input`] for a pick that names no face; the pick query's own refusal as
/// [`Land::Unsupported`] or [`Land::Refused`].
pub fn faces(sel: &Json, o: Operand<'_>, cx: &Cx<'_>) -> Result<Vec<FaceId>, Land> {
    if let Some(ix) = o.index {
        return by_index(&ix.faces, &indices(sel)?, "face");
    }
    let pts: Vec<Point3> = get(sel, "points")
        .as_array()
        .ok_or_else(|| Land::Input("no points".into()))?
        .iter()
        .map(|q| point(q).ok_or_else(|| Land::Input("point".into())))
        .collect::<Result<_, _>>()?;
    let aperture = num(get(sel, "tolerance")).ok_or_else(|| Land::Input("tolerance".into()))?;
    let rule = scx_bodyq::PickRule {
        tie: scx_bodyq::Tie::First,
        smooth: None,
        splits: &[],
    };
    let found = scx_bodyq::pick_by_points(
        o.body,
        &pts,
        EntityKind::Face,
        Length::from_mm(aperture),
        rule,
        &mut cx.budget(),
        cx.stop,
    )
    .map_err(|e| match e {
        scx_bodyq::BodyqError::Refused(scx_bodyq::BodyqRefusal::PickNone { .. }) => {
            Land::Input("no face at its point".into())
        }
        e => crate::landed(e.kind(), e.name()),
    })?;
    (0..pts.len())
        .map(|i| match found.entity_of(i) {
            Some(Entity::Face(f)) => Ok(f),
            _ => Err(Land::Input("no face at its point".into())),
        })
        .collect()
}
