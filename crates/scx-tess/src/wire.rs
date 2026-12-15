// Written for solidcorex. Apache-2.0.
//! [`wireframe`]: a body's vertices and edge polylines, the part of its [`Mesh`] every face
//! shares.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};

use crate::edge::{EdgeSamples, insert_parameters, sample_edge_for};
use crate::error::{TessDefect, TessError, TessRefusal};
use crate::grid::{Cells, Grids};
use crate::ids::edge_index;
use crate::mesh::{EdgePolyline, Mesh};
use crate::spec::TessSpec;
use crate::stats::RefusedEdge;
use crate::{MAX_ANGLE_BOUNDARY, MAX_RELAX};

/// The vertices and edge polylines of `body` under `spec`, with no triangles: the points a
/// face's triangulation must use on its boundary.
///
/// `positions` holds the live vertices in id order, then each live edge's samples
/// ([`sample_edge`](crate::sample_edge)) in edge id order. Each polyline starts at its start vertex's index and
/// ends at its end vertex's, so a closed edge's starts and ends at one index.
///
/// # Errors
///
/// [`TessRefusal::Resolution`] for a body of another resolution than the spec's;
/// [`TessRefusal::TooFine`] when the points outgrow a `u32` index; otherwise as
/// [`sample_edge`](crate::sample_edge).
pub fn wireframe(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    wire(body, spec, &Grids::proved(body, Cells::OnAsk), budget, stop).map(|(mesh, _)| mesh)
}

/// [`wireframe`], with each polyline's sample parameters beside it (`params[i]` for
/// `mesh.edges[i]`, its interior points' curve parameters): where a face's pcurve of the
/// edge is evaluated for the points' `uv`.
pub(crate) fn wire(
    body: &Brep,
    spec: &TessSpec,
    grids: &Grids,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, Vec<Vec<f64>>), TessError> {
    wire_for(body, spec, |_| true, grids, &[], None, budget, stop)
}

/// [`wire`] for the faces `meshed` keeps ([`sample_edge_for`]). With `refused`, an edge that
/// cannot be sampled is left out (no polyline) and named there, so the rest is still
/// sampled; running out of budget or being stopped still ends it. `stations[e]`, for the
/// edge of slot `e`, are parameters each made a sample of it ([`insert_parameters`]): display
/// guides' stations on it (none for a slot past the list).
#[allow(clippy::too_many_arguments)]
pub(crate) fn wire_for(
    body: &Brep,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool + Copy,
    grids: &Grids,
    stations: &[Vec<f64>],
    refused: Option<&mut Vec<RefusedEdge>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, Vec<Vec<f64>>), TessError> {
    wire_levels_for(
        body, spec, meshed, grids, stations, refused, false, budget, stop,
    )
    .map(|(mesh, params, _)| (mesh, params))
}

/// A wireframe, its sample parameters ([`wire`]) and each face slot's relaxed level
/// ([`wire_levels_for`]).
pub(crate) type Leveled = (Mesh, Vec<Vec<f64>>, Vec<u8>);

/// [`wire_for`], with each face slot's relaxed level beside it ([`relax_crowded_faces`], where
/// `relax` asks: the display plan's Sample arm; every level 0 otherwise):
/// its faces' meshes are held to [`TessSpec::relaxed`] at that level, so a face never cuts the
/// edges a crowded face's relaxing left coarse back to the full turning bound.
#[allow(clippy::too_many_arguments)]
pub(crate) fn wire_levels_for(
    body: &Brep,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool + Copy,
    grids: &Grids,
    stations: &[Vec<f64>],
    mut refused: Option<&mut Vec<RefusedEdge>>,
    relax: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leveled, TessError> {
    spec.check(body.resolution())?;
    let mut index: Vec<Option<u32>> = vec![None; body.vertex_slots()];
    let mut positions = Vec::with_capacity(body.vertices().len());
    for v in body.vertices() {
        // Vertex ids are `u32`, so a rank among the live ones fits too.
        let at = positions.len() as u32;
        if let Some(slot) = index.get_mut(v.id().index()) {
            *slot = Some(at);
        }
        positions.push(v.point());
    }
    let all: Vec<_> = body.edges().collect();
    let mut sampled: Vec<Result<EdgeSamples, TessError>> = Vec::with_capacity(all.len());
    for &e in &all {
        match sample_edge_for(e, spec, meshed, Some(grids), grids.edges(), budget, stop) {
            Err(e) if e.ends_run() || refused.is_none() => return Err(e),
            s => sampled.push(s),
        }
    }
    let levels = if relax {
        relax_crowded_faces(body, spec, meshed, grids, &all, &mut sampled, budget, stop)?
    } else {
        vec![0; body.face_slots()]
    };
    let mut edges = Vec::with_capacity(all.len());
    let mut params = Vec::with_capacity(all.len());
    for (e, samples) in all.into_iter().zip(sampled) {
        let id = e.id();
        let sampled = samples.and_then(|mut samples| {
            if let Some(at) = stations.get(id.index()).filter(|s| !s.is_empty()) {
                insert_parameters(e, &mut samples, at)?;
            }
            let [start, end] = e.ends().map(|v| index.get(v.index()).copied().flatten());
            let (Some(start), Some(end)) = (start, end) else {
                return Err(TessError::Defect(TessDefect::Unindexed {
                    edge: edge_index(id),
                }));
            };
            let after = positions.len() + samples.points().len();
            if u32::try_from(after).is_err() {
                return Err(too_fine(id, after));
            }
            Ok((samples, start, end))
        });
        let (samples, start, end) = match (sampled, refused.as_deref_mut()) {
            (Ok(s), _) => s,
            (Err(reason), Some(list)) if !reason.ends_run() => {
                list.push(RefusedEdge {
                    edge: edge_index(id),
                    reason,
                });
                continue;
            }
            (Err(e), _) => return Err(e),
        };
        let base = positions.len();
        let after = base + samples.points().len();
        let mut points = Vec::with_capacity(samples.points().len() + 2);
        points.push(start);
        points.extend((base..after).map(|i| i as u32));
        points.push(end);
        positions.extend_from_slice(samples.points());
        edges.push(EdgePolyline {
            edge: edge_index(id),
            points,
            chord: samples.chord(),
        });
        params.push(samples.params().to_vec());
    }
    let mesh = Mesh {
        positions,
        triangles: Vec::new(),
        normals: Vec::new(),
        face_of: Vec::new(),
        edges,
        chord_bound: Vec::new(),
    };
    Ok((mesh, params, levels))
}

/// Bounded work for the turning bound (the pin's `relax_crowded_faces`), the display plan's
/// Sample arm (under Prove and Defer nothing is relaxed),
/// each face it reaches owing [`Owed::RelaxedAngle`](scx_num::cert::Owed::RelaxedAngle)
/// (pending; named in `PlanStats::relaxed_faces`):
/// a meshed face whose
/// boundary takes more than [`MAX_ANGLE_BOUNDARY`] segments has its curved edges sampled again
/// under [`TessSpec::relaxed`], one level more each round up to [`MAX_RELAX`], so a plate with
/// a thousand small holes is not a hundred times the work to draw each hole round. The chord
/// still holds; only the turning bound is let go. An edge keeps one set of samples for both
/// its faces, at the coarser of their levels, so every rim of a crowded face gets the same
/// share whatever the order of the faces. An edge whose coarser sampling is refused keeps the
/// finer samples it has, as the pin's does; running out of budget or being stopped ends it.
/// Gives each face slot's level: the most of its edges', 0 for a face none of whose edges was
/// relaxed (every face when the spec has no turning bound).
#[allow(clippy::too_many_arguments)]
fn relax_crowded_faces(
    body: &Brep,
    spec: &TessSpec,
    meshed: impl Fn(FaceId) -> bool + Copy,
    grids: &Grids,
    all: &[Edge<'_>],
    sampled: &mut [Result<EdgeSamples, TessError>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<u8>, TessError> {
    let mut faces = vec![0u8; body.face_slots()];
    if spec.angle().is_none() {
        return Ok(faces);
    }
    let slot: Vec<Option<usize>> = {
        let mut slot = vec![None; body.edge_slots()];
        for (k, e) in all.iter().enumerate() {
            if let Some(s) = slot.get_mut(e.id().index()) {
                *s = Some(k);
            }
        }
        slot
    };
    let boundaries: Vec<(FaceId, Vec<usize>)> = body
        .faces()
        .filter(|f| meshed(f.id()))
        .map(|f| {
            (
                f.id(),
                f.uses()
                    .filter_map(|u| slot.get(u.edge().id().index()).copied().flatten())
                    .collect(),
            )
        })
        .collect();
    let curved = |k: usize| {
        all.get(k).is_some_and(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
        })
    };
    let segments =
        |s: &Result<EdgeSamples, TessError>| s.as_ref().map_or(0, |s| s.points().len() + 1);
    let mut level = vec![0u8; all.len()];
    for l in 1..=MAX_RELAX {
        let mut crowded: Vec<usize> = boundaries
            .iter()
            .filter(|(_, es)| {
                es.iter()
                    .map(|&k| sampled.get(k).map_or(0, segments))
                    .sum::<usize>()
                    > MAX_ANGLE_BOUNDARY
            })
            .flat_map(|(_, es)| es.iter().copied())
            .filter(|&k| level.get(k).is_some_and(|v| *v < l) && curved(k))
            .collect();
        crowded.sort_unstable();
        crowded.dedup();
        if crowded.is_empty() {
            break;
        }
        let relaxed = spec.relaxed(l);
        for k in crowded {
            let (Some(&e), Some(out)) = (all.get(k), sampled.get_mut(k)) else {
                continue;
            };
            if out.is_ok() {
                match sample_edge_for(
                    e,
                    &relaxed,
                    meshed,
                    Some(grids),
                    grids.edges(),
                    budget,
                    stop,
                ) {
                    Ok(s) => *out = Ok(s),
                    Err(e) if e.ends_run() => return Err(e),
                    Err(_) => {}
                }
            }
            if let Some(v) = level.get_mut(k) {
                *v = l;
            }
        }
    }
    for (f, es) in &boundaries {
        if let Some(slot) = faces.get_mut(f.index()) {
            *slot = es
                .iter()
                .filter_map(|&k| level.get(k).copied())
                .max()
                .unwrap_or(0);
        }
    }
    Ok(faces)
}

fn too_fine(edge: EdgeId, needed: usize) -> TessError {
    TessError::Refused(TessRefusal::TooFine {
        edge: edge_index(edge),
        needed: needed as f64,
    })
}
