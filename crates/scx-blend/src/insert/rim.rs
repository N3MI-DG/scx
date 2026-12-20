// Written for solidcorex. Apache-2.0.
//! A corner edge and its continuation across a rim. Round
//! the sharp corner first, then roll the rim around the new support.
//! At a reentrant corner this gives R + r on the cap, not a shelf.
use super::{
    BlendAsk, BlendOptions, Blended, Brep, Cx, EdgeId, FaceId, InsertError, Length, Surface,
};
use crate::Size;
use scx_brep::{EdgeShape, Origin, Origins};
use scx_curve::Curve;
use scx_surface::blend::Section;
use std::collections::{BTreeMap, BTreeSet};

struct Rim {
    cap: FaceId,
    faces: BTreeSet<FaceId>,
    small: Length,
    lines: Vec<EdgeId>,
    arcs: BTreeMap<EdgeId, Vec<EdgeId>>,
}

fn across(body: &Brep, id: EdgeId) -> Option<BTreeSet<FaceId>> {
    Some(body.edge(id)?.fins().map(|f| f.face).collect())
}
fn sides(body: &Brep, id: FaceId) -> Option<BTreeSet<FaceId>> {
    Some(
        body.face(id)?
            .uses()
            .flat_map(|u| u.edge().fins())
            .map(|f| f.face)
            .filter(|&f| f != id)
            .collect(),
    )
}
fn one<T: Copy>(mut it: impl Iterator<Item = T>) -> Option<T> {
    let x = it.next()?;
    it.next().is_none().then_some(x)
}

fn read(b: &Brep, ask: &BlendAsk) -> Option<Rim> {
    let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
        return None;
    };
    let mut at = BTreeMap::new();
    let mut lines = Vec::new();
    let mut curved = Vec::new();
    for id in ask.edges.iter().copied().collect::<BTreeSet<_>>() {
        let e = b.edge(id)?;
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => {
                lines.push(id);
                for v in e.ends() {
                    at.entry(v).or_insert_with(Vec::new).push(id);
                }
            }
            EdgeShape::Curve { .. } => curved.push(id),
            EdgeShape::Collapsed => return None,
        }
    }
    if lines.is_empty() || curved.is_empty() {
        return None;
    }
    let mut cap = None;
    let mut radius = None;
    let mut arcs = BTreeMap::new();
    for arc in curved {
        let line = one(b
            .edge(arc)?
            .ends()
            .into_iter()
            .flat_map(|v| at.get(&v).into_iter().flatten().copied()))?;
        let supports = across(b, line)?;
        let mut found = false;
        for g in across(b, arc)? {
            let Surface::Cylinder(c) = b.face(g)?.surface() else {
                continue;
            };
            let r = c.radius();
            // The major radius at an inside corner is R + r. Only
            // an outside corner needs room for a positive R - r.
            if r.mm() >= big.mm()
                && !matches!(
                    scx_bodyq::convex_mid(b, line, 1e-6),
                    Ok(scx_bodyq::Convexity::Concave)
                )
            {
                return None;
            }
            if radius.replace(r).is_some_and(|s| s != r) {
                return None;
            }
            let planes = sides(b, g)?;
            let f = one(planes.into_iter().filter(|p| {
                !supports.contains(p)
                    && b.face(*p)
                        .is_some_and(|t| matches!(t.surface(), Surface::Plane(_)))
            }))?;
            if cap.replace(f).is_some_and(|old| old != f) {
                return None;
            }
            found = true;
        }
        if !found {
            return None;
        }
        arcs.entry(line).or_insert_with(Vec::new).push(arc);
    }
    let cap = cap?;
    let small = radius?;
    let faces = sides(b, cap)?;
    for list in arcs.values() {
        for &arc in list {
            let adjacent = across(b, arc)?;
            if adjacent.is_disjoint(&faces) {
                return None;
            }
        }
    }
    Some(Rim {
        cap,
        faces,
        small,
        lines,
        arcs,
    })
}

// A horn at an inside corner has a point for its second rail.
// It closes the gap between the two equal round ends on this cap.
fn horn(b: &Brep, id: FaceId, rim: &Rim) -> Option<[FaceId; 2]> {
    let f = b.face(id)?;
    let Surface::Torus(t) = f.surface() else {
        return None;
    };
    if t.major() != rim.small || t.minor() != rim.small || t.pole().is_none() {
        return None;
    }
    let Surface::Plane(p) = b.face(rim.cap)?.surface() else {
        return None;
    };
    let axis = p.frame().z().as_vec();
    if axis.cross(t.frame().z().as_vec()).length() > 64. * f64::EPSILON
        || ((t.frame().origin() - p.frame().origin()).dot(axis).abs() - rim.small.mm()).abs()
            > b.resolution().zone().mm()
    {
        return None;
    }
    let mut adjacent = sides(b, id)?;
    if !adjacent.remove(&rim.cap) {
        return None;
    }
    let [a, c]: [FaceId; 2] = adjacent.into_iter().collect::<Vec<_>>().try_into().ok()?;
    for g in [a, c] {
        let Surface::Cylinder(side) = b.face(g)?.surface() else {
            return None;
        };
        if side.radius() != rim.small
            || side.frame().z().as_vec().dot(axis).abs() > 64. * f64::EPSILON
        {
            return None;
        }
    }
    Some([a, c])
}

pub(super) fn over(
    b: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(rim) = read(b, ask) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let mut belt = BTreeSet::new();
    let mut corners = Vec::new();
    for &id in &rim.faces {
        if belt.contains(&id) {
            continue;
        }
        if let Some(pair) = horn(b, id, &rim) {
            corners.push((id, pair));
            continue;
        }
        let chain = cx
            .metered(&mut budget, |cx| scx_local::blend::identify(b, id, cx))
            .map_err(|cause| InsertError::RimRemoval {
                face: rim.cap,
                cause,
            })?;
        let scx_local::blend::Recognised::Found(chain) = chain else {
            return Ok(None);
        };
        for ((&f, supports), r) in chain
            .faces()
            .iter()
            .zip(chain.supports())
            .zip(chain.circles())
        {
            if supports.contains(&rim.cap) && *r == Some(rim.small.mm()) {
                belt.insert(f);
            }
        }
        if !belt.contains(&id) {
            return Ok(None);
        }
    }
    for (id, [a, c]) in corners {
        if belt.contains(&a) && belt.contains(&c) {
            belt.insert(id);
        }
    }
    if belt != rim.faces {
        return Ok(None);
    }
    // From here on this is the chosen construction. Never repeat
    // the request on the original body after spending its budget.
    let lost = || InsertError::RimTopology { face: rim.cap };
    let recognition = budget.used();
    let removed = cx
        .metered(&mut budget, |cx| {
            scx_local::delete_faces(b, &belt.into_iter().collect::<Vec<_>>(), cx)
        })
        .map_err(|cause| match cause {
            scx_local::LocalError::Stopped => InsertError::Stopped,
            _ => InsertError::RimRemoval {
                face: rim.cap,
                cause,
            },
        })?;
    let charge = removed
        .report
        .work
        .saturating_sub(budget.used() - recognition);
    cx.scratch.note_charged(charge);
    budget.charge(charge)?;
    let Some(cap) = one(removed.changes.faces.kept(rim.cap).into_iter()) else {
        return Err(lost());
    };
    let mut old = BTreeMap::new();
    let mut picks = Vec::new();
    for &e in &rim.lines {
        let Some(g) = one(removed.changes.edges.kept(e).into_iter()) else {
            return Err(lost());
        };
        old.insert(g, e);
        picks.push(g);
    }
    let large = BlendAsk {
        edges: picks,
        ..ask.clone()
    };
    let before = budget.used();
    let mut first = cx.metered(&mut budget, |cx| {
        super::ordinary(&removed.body, &[large], opts, cx)
    })?;
    let charge = first
        .done
        .report
        .work
        .saturating_sub(budget.used() - before);
    cx.scratch.note_charged(charge);
    budget.charge(charge)?;
    let Some(plane) =
        one(first.done.changes.faces.kept(cap).into_iter()).and_then(|f| first.done.body.face(f))
    else {
        return Err(lost());
    };
    if b.face(rim.cap)
        .is_none_or(|f| f.loops().count() != plane.loops().count())
    {
        return Err(lost());
    }
    let mut arc_for = BTreeMap::new();
    for m in &mut first.made {
        if let Some(&e) = old.get(&m.edge) {
            m.edge = e;
            if let Some(arcs) = rim.arcs.get(&e) {
                arc_for.insert(m.face, arcs);
            }
        }
    }
    let mut sources = BTreeMap::new();
    let mut edges = Vec::new();
    for u in plane.uses() {
        edges.push(u.edge().id());
        for f in u.edge().fins() {
            if let Some(arcs) = arc_for.get(&f.face) {
                sources.insert(u.edge().id(), *arcs);
            }
        }
    }
    let upper = BlendAsk {
        edges,
        size: Size::Radius(rim.small),
        section: Section::Circle,
    };
    let mut last = cx.metered(&mut budget, |cx| {
        super::ordinary(&first.done.body, &[upper], opts, cx)
    })?;
    let mut answers = BTreeMap::new();
    for m in &last.made {
        if let Some(arcs) = sources.get(&m.edge) {
            answers.insert(m.face, *arcs);
        }
    }
    first.made.retain(|m| last.done.body.face(m.face).is_some());
    first.done = removed.kind().then(first.done).then(last.done);
    first.done.report.work = first.done.report.work.saturating_add(recognition);
    for (f, src) in &mut first.done.changes.faces.created {
        if let Some(arcs) = answers.get(f) {
            let mut origins = src.as_slice().to_vec();
            origins.extend(arcs.iter().copied().map(Origin::Edge));
            *src = Origins::new(origins);
        }
    }
    for m in &mut last.made {
        if let Some(e) = answers.get(&m.face).and_then(|v| v.first()) {
            m.edge = *e;
            first.made.push(m.clone());
        }
    }
    first.fills.extend(last.fills);
    Ok(Some(first))
}
