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
/// A run is one edge between the two ends, or pieces of one edge: edges between the same two
/// faces, met end to end at vertices away from the two ends (where scx parts what the pin
/// keeps whole: a seam's end on it, row `PF5460`). Where several runs join the two ends (a
/// notch's arc on a cap and its wall's curve down into a cone), the pick's point
/// (`points[i]` for pick `i`, where there is one point per pick) chooses: the run nearest
/// it, a run no nearer than another naming several.
///
/// # Errors
///
/// [`Land::Input`] for a pick that names no edge, or (by place) several; a distance the
/// body's query refuses as [`Land::Refused`].
pub fn edge_runs(sel: &Json, o: Operand<'_>, cx: &Cx<'_>) -> Result<Vec<Vec<EdgeId>>, Land> {
    if let Some(ix) = o.index {
        return Ok(by_index(&ix.edges, &indices(sel)?, "edge")?
            .into_iter()
            .map(|e| vec![e])
            .collect());
    }
    let zone = o.body.resolution().zone().mm();
    let at = places(sel)?;
    let pts: Vec<Point3> = get(sel, "points")
        .as_array()
        .map_or_else(Vec::new, |a| a.iter().filter_map(point).collect());
    at.iter()
        .enumerate()
        .map(|(i, at)| {
            let [a, b] = at.as_slice() else {
                return Err(Land::Input("an edge's place is its two ends".into()));
            };
            let found = runs(o.body, *a, *b, zone);
            match (found.as_slice(), pts.get(i)) {
                ([one], _) => Ok(one.clone()),
                ([], _) => Err(Land::Input("no edge at its place".into())),
                (_, Some(&p)) if pts.len() == at_len(sel) => nearest(o.body, found, p, cx),
                _ => Err(Land::Input("several edges at its place".into())),
            }
        })
        .collect()
}

fn at_len(sel: &Json) -> usize {
    get(sel, "picked").as_array().map_or(0, <[Json]>::len)
}

/// The runs of `body`'s edges from `a` to `b` (each within `zone`; [`edge_runs`]).
fn runs(body: &Brep, a: Point3, b: Point3, zone: f64) -> Vec<Vec<EdgeId>> {
    let near = |v: VertexId, p: Point3| {
        body.vertex(v)
            .is_some_and(|x| (x.point() - p).length() <= zone)
    };
    let faces = |e: EdgeId| -> Vec<FaceId> {
        let mut f: Vec<FaceId> = body
            .edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|fin| fin.face).collect());
        f.sort_unstable();
        f
    };
    let mut out: Vec<Vec<EdgeId>> = Vec::new();
    for e in body.edges() {
        let [s0, t0] = e.ends();
        for (s, t) in [(s0, t0), (t0, s0)] {
            if !near(s, a) {
                continue;
            }
            // the edge's pieces between its two faces, followed on to `b`
            let pair = faces(e.id());
            let mut run = vec![e.id()];
            let mut w = t;
            while !near(w, b) && !near(w, a) {
                let next: Vec<(EdgeId, VertexId)> = body.vertex(w).map_or_else(Vec::new, |x| {
                    x.edges()
                        .filter(|n| !run.contains(&n.id()) && faces(n.id()) == pair)
                        .map(|n| {
                            let [p, q] = n.ends();
                            (n.id(), if p == w { q } else { p })
                        })
                        .collect()
                });
                let [(n, x)] = next.as_slice() else { break };
                run.push(*n);
                w = *x;
            }
            if near(w, b) {
                let mut key = run.clone();
                key.sort_unstable();
                let seen = out.iter().any(|r| {
                    let mut k = r.clone();
                    k.sort_unstable();
                    k == key
                });
                if !seen {
                    out.push(run);
                }
            }
        }
    }
    out
}

/// The run of `found` nearest `p`; several equally near name several edges.
fn nearest(
    body: &Brep,
    found: Vec<Vec<EdgeId>>,
    p: Point3,
    cx: &Cx<'_>,
) -> Result<Vec<EdgeId>, Land> {
    let mut best: Vec<(f64, Vec<EdgeId>)> = Vec::new();
    for run in found {
        let mut d = f64::INFINITY;
        for &e in &run {
            let x = scx_bodyq::edge_distance(body, e, p, &mut cx.budget(), cx.stop)
                .map_err(|w| Land::Refused(format!("edge_distance: {w}")))?
                .mm();
            d = d.min(x);
        }
        best.push((d, run));
    }
    best.sort_by(|x, y| x.0.total_cmp(&y.0));
    match best.as_slice() {
        [(d0, run), (d1, _), ..] if d0 < d1 => Ok(run.clone()),
        [(_, run)] => Ok(run.clone()),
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
