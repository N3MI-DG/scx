// Written for solidcorex. Apache-2.0.
//! Replace a chain between two mitred rims. The eight straight runs
//! ending on the chain delimit the edit, independent of the length or
//! complexity of the rest of the profile. Use the ordinary ball roller
//! on an isolated wedge of the same two planes, then sew just its three
//! new faces into the original draft at the eight tangent points.

use super::{
    BTreeMap, BTreeSet, BlendAsk, BlendOptions, Blended, Brep, Curve, Cx, EdgeId, EdgeShape,
    FaceId, InsertError, Length, Origin, Rim, Section, Size, Surface, one,
};
use scx_brep::{
    FaceSide, VertexId,
    op::{Done, Report},
};
use scx_make::{Span, extrude};
use scx_num::{
    budget::Budget,
    extent1d::Extent1d,
    frame::{Frame, Sense},
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_planar::{Region, Segment};

struct Corner {
    // edges to remove, and the two ends of the sharp upright
    chain: BTreeSet<EdgeId>,
    ends: [Point3; 2],
    // Each run points out of the selected chain.
    runs: BTreeMap<EdgeId, VertexId>,
    // A neighbouring face closes between a unique pair of runs.
    neighbours: BTreeMap<[EdgeId; 2], FaceId>,
    rays: [Vec3; 2],
    inner: bool,
}

fn pair(a: EdgeId, b: EdgeId) -> [EdgeId; 2] {
    [a.min(b), a.max(b)]
}

fn read(b: &Brep, line: EdgeId, rims: &[Rim; 2], radius: f64) -> Option<Corner> {
    let zone = b.resolution().zone().mm();
    let sides = super::across(b, line)?;
    if sides.len() != 2
        || !sides.iter().all(|id| {
            b.face(*id)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        })
    {
        return None;
    }
    let mut chain = BTreeSet::from([line]);
    let e = b.edge(line)?;
    let mut tips = Vec::new();
    let mut cap_radius = BTreeMap::new();
    for rim in rims {
        let [arc] = rim.arcs.get(&line)?.as_slice() else {
            return None;
        };
        chain.insert(*arc);
        let remote = one(b
            .edge(*arc)?
            .ends()
            .into_iter()
            .filter(|v| !e.ends().contains(v)))?;
        cap_radius.insert(remote, rim.small.mm());
        tips.push(one(b
            .edge(*arc)?
            .ends()
            .into_iter()
            .filter(|v| e.ends().contains(v)))?);
    }
    let [a, z]: [VertexId; 2] = tips.try_into().ok()?;
    let p = b.vertex(a)?.point();
    let q = b.vertex(z)?.point();
    let axis = (q - p).normalized()?.as_vec();
    let ends = [p - axis * rims[0].small.mm(), q + axis * rims[1].small.mm()];
    for (rim, end) in rims.iter().zip(ends) {
        let Surface::Plane(plane) = b.face(rim.cap)?.surface() else {
            return None;
        };
        let n = plane.frame().z().as_vec();
        if axis.cross(n).length() > 64. * f64::EPSILON
            || (plane.frame().origin() - end).dot(n).abs() > zone
        {
            return None;
        }
    }
    let mut runs = BTreeMap::new();
    let mut borders = BTreeMap::<FaceId, Vec<EdgeId>>::new();
    let mut directions = Vec::new();
    let mut ids = BTreeSet::new();
    for id in &chain {
        ids.extend(b.edge(*id)?.ends());
    }
    if ids.len() != 4 {
        return None;
    }
    for &v in &ids {
        for g in b.vertex(v)?.edges().filter(|g| !chain.contains(&g.id())) {
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = g.shape()
            else {
                return None;
            };
            if runs.insert(g.id(), v).is_some() || g.geometry().accuracy.is_some() {
                return None;
            }
            let ray = if g.ends()[0] == v {
                g.end().point() - g.start().point()
            } else {
                g.start().point() - g.end().point()
            };
            let dir = ray.normalized()?.as_vec();
            if dir.dot(axis).abs() > 64. * f64::EPSILON {
                return None;
            }
            if v == a {
                directions.push(dir);
            }
            for fin in g.fins() {
                borders.entry(fin.face).or_default().push(g.id());
            }
        }
    }
    if runs.len() != 8 || borders.len() != 8 {
        return None;
    }
    let mut neighbours = BTreeMap::new();
    for (f, lines) in borders {
        let [i, j] = lines.as_slice() else {
            return None;
        };
        if neighbours.insert(pair(*i, *j), f).is_some() {
            return None;
        }
        let face = b.face(f)?;
        if !matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
            return None;
        }
    }
    let inner = match scx_bodyq::convex_mid(b, line, 1e-6).ok()? {
        scx_bodyq::Convexity::Convex => false,
        scx_bodyq::Convexity::Concave => true,
        _ => return None,
    };
    let mut rays: [Vec3; 2] = directions.try_into().ok()?;
    let sin = rays[0].cross(rays[1]).dot(axis);
    if sin.abs() < 1e-6 {
        return None;
    }
    if (sin < 0.) != inner {
        rays.swap(0, 1);
    }
    // Tangency on the wall is R cot(theta/2) from the corner.
    let slope = (1. + rays[0].dot(rays[1])) / sin.abs();
    // Every circular section lies inside the triangle between its
    // tangent points and the sharp corner. Enclose both ends and all
    // the tangent points before committing to the local construction.
    let mut bounds = scx_num::extent3d::Extent3d::spanning(ends[0], ends[1])?;
    for (&id, &v) in &runs {
        let length = b
            .edge(id)?
            .start()
            .point()
            .distance(b.edge(id)?.end().point());
        let reach = if v == a || v == z {
            radius
        } else {
            let small = *cap_radius.get(&v)?;
            if inner {
                radius + small
            } else {
                radius - small
            }
        };
        let travel = reach * slope;
        if travel <= zone || length <= travel + zone {
            return None;
        }
        let origin = b.vertex(v)?.point();
        let other = one(b.edge(id)?.ends().into_iter().filter(|w| *w != v))?;
        let tangent = origin + (b.vertex(other)?.point() - origin) * (travel / length);
        bounds = bounds.union(scx_num::extent3d::Extent3d::spanning(origin, tangent)?);
    }
    for f in b.faces() {
        if !neighbours.values().any(|id| *id == f.id())
            && bounds.min_distance(&f.bounding_box()?) <= zone
        {
            return None;
        }
    }
    Some(Corner {
        chain,
        ends,
        runs,
        neighbours,
        rays,
        inner,
    })
}

fn wedge(c: &Corner, radius: f64, cx: &mut Cx<'_>) -> Option<Brep> {
    let [p, q] = c.ends;
    let [x, w] = c.rays;
    let frame = Frame::new(p, q - p, x)?;
    let (a, t) = (w.dot(x), w.dot(frame.y().as_vec()));
    let scale = 8. * radius / t.abs();
    let point = |u: f64, v: f64| Point2::new((u + v * a) * scale, v * t * scale);
    let mut profile = vec![point(0., 0.), point(1., 0.)];
    if c.inner {
        profile.extend([point(1., -1.), point(-1., -1.), point(-1., 1.)]);
    } else {
        profile.push(point(1., 1.));
    }
    profile.push(point(0., 1.));
    let edges = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(edges, vec![], cx.doc.resolution()).ok()?;
    let span = Span::new(Length::from_mm(0.), Length::from_mm(p.distance(q)));
    Some(extrude(&region, &frame, span, cx).ok()?.body)
}

// Map a tangent point to its one original straight run, strictly
// inside the interval. Use that line's own parameter, including scale.
fn landing(b: &Brep, c: &Corner, p: Point3) -> Option<(EdgeId, Extent1d)> {
    let zone = b.resolution().zone().mm();
    one(c.runs.iter().filter_map(|(&id, &v)| {
        let e = b.edge(id)?;
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = e.shape()
        else {
            return None;
        };
        let u = l.direction();
        let t = (p - l.origin()).dot(u) / u.length_squared();
        if (l.origin() + u * t).distance(p) > zone
            || (t - interval.min()).min(interval.max() - t) * u.length() <= zone
        {
            return None;
        }
        let trim = if e.ends()[0] == v {
            Extent1d::new(t, interval.max())?
        } else {
            Extent1d::new(interval.min(), t)?
        };
        Some((id, trim))
    }))
}

fn sew(
    b: &Brep,
    c: &Corner,
    patch: &Brep,
    made: &mut [super::super::MadeFace],
    cx: &Cx<'_>,
) -> Option<(Brep, scx_brep::Changes)> {
    let mut d = b.edit();
    let mut vertices = BTreeMap::new();
    let mut runs = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut contacts = BTreeMap::new();
    let faces = made.iter().map(|m| m.face).collect::<BTreeSet<_>>();
    let mut old_vertices = BTreeSet::new();
    let mut used = BTreeSet::new();
    let mut shell = None;
    for &id in c.neighbours.values() {
        let f = b.face(id)?;
        let mut sides = f.record().sides;
        if f.shell(FaceSide::Front).region().is_solid() {
            sides.reverse();
        }
        if shell.replace(sides).is_some_and(|s| s != sides) {
            return None;
        }
    }
    for m in made.iter() {
        let f = patch.face(m.face)?;
        for u in f.uses() {
            let e = u.edge();
            if edges.contains_key(&e.id()) {
                continue;
            }
            let mut geom = e.geometry().clone();
            for v in &mut geom.ends {
                if let Some(&known) = vertices.get(v) {
                    *v = known;
                    continue;
                }
                let point = patch.vertex(*v)?;
                let (run, trim) = landing(b, c, point.point())?;
                if !used.insert(run) {
                    return None;
                }
                let old = *c.runs.get(&run)?;
                let new = if old_vertices.insert(old) {
                    *d.vertex_mut(old)? = point.record().clone();
                    old
                } else {
                    let id = d.add_vertex(point.record().clone()).ok()?;
                    d.derive(id, Origin::Vertex(old)).ok()?;
                    id
                };
                let g = d.edge_mut(run)?;
                let EdgeShape::Curve { interval, .. } = &mut g.shape else {
                    return None;
                };
                *interval = trim;
                *g.ends.iter_mut().find(|x| **x == old)? = new;
                vertices.insert(*v, new);
                runs.insert(new, run);
                *v = new;
            }
            let [a, z] = geom.ends;
            let edge = d.add_edge(geom).ok()?;

            edges.insert(e.id(), edge);
            if e.fins().any(|fin| !faces.contains(&fin.face)) {
                let (x, y) = (*runs.get(&a)?, *runs.get(&z)?);
                let owner = *c.neighbours.get(&pair(x, y))?;
                d.derive(edge, Origin::Face(owner)).ok()?;
                if contacts.insert(owner, (edge, x, y)).is_some() {
                    return None;
                }
            }
        }
    }
    if contacts.len() != c.neighbours.len() || used.len() != c.runs.len() {
        return None;
    }
    for (id, (edge, x, y)) in contacts {
        let f = b.face(id)?;
        let mut paths = Vec::new();
        let mut inserted = false;
        for lp in &f.record().loops {
            let mut path = Vec::new();
            for u in &lp.uses {
                if c.chain.contains(&u.edge) {
                    continue;
                }
                path.push((u.edge, u.sense));
                if u.edge == x || u.edge == y {
                    let e = b.edge(u.edge)?;
                    let end = if u.sense == Sense::Forward {
                        e.end()
                    } else {
                        e.start()
                    };
                    if Some(&end.id()) == c.runs.get(&u.edge) {
                        if inserted {
                            return None;
                        }
                        path.push((
                            edge,
                            if u.edge == x {
                                Sense::Forward
                            } else {
                                Sense::Reversed
                            },
                        ));
                        inserted = true;
                    }
                }
            }
            paths.push(path);
        }
        if !inserted {
            return None;
        }
        let loops = d.exact_loops(f.surface(), &paths, cx.doc).ok()?;
        d.edit_face(id, |r| r.loops = loops)?;
    }
    for &id in &c.chain {
        d.remove_edge(id)?;
    }
    for m in made {
        let f = patch.face(m.face)?;
        let mut r = f.record().clone();
        r.sides = shell?;
        if f.shell(FaceSide::Front).region().is_solid() {
            r.sides.reverse();
        }
        for u in r.loops.iter_mut().flat_map(|lp| &mut lp.uses) {
            u.edge = *edges.get(&u.edge)?;
        }
        m.face = d.add_face(r).ok()?;
        d.derive(m.face, Origin::Edge(m.edge)).ok()?;
    }
    d.finish(cx.doc).ok()
}

fn roll(
    b: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Blended, InsertError> {
    let before = budget.used();
    let result = cx.metered(budget, |cx| super::super::ordinary(b, asks, opts, cx))?;
    let extra = result
        .done
        .report
        .work
        .saturating_sub(budget.used() - before);
    budget.charge(extra)?;
    cx.scratch.note_charged(extra);
    Ok(result)
}

pub(super) fn over(
    b: &Brep,
    direct: &[EdgeId],
    rims: &[Rim],
    ask: &BlendAsk,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Blended>, InsertError> {
    let ([line], Ok(rims), Size::Radius(radius)) = (direct, <&[Rim; 2]>::try_from(rims), &ask.size)
    else {
        return Ok(None);
    };
    let r = radius.mm();
    if !(r.is_finite() && r > b.resolution().zone().mm()) {
        return Ok(None);
    }
    let Some(c) = read(b, *line, rims, r) else {
        return Ok(None);
    };
    // The topology has selected a route. Never retry a failed operation
    // on a larger portion of the body.
    let lost = || InsertError::RimTopology { face: rims[0].cap };
    let size = r.max(rims[0].small.mm()).max(rims[1].small.mm());
    let Some(local) = cx.metered(budget, |cx| wedge(&c, size, cx)) else {
        cx.stop.check()?;
        return Err(lost());
    };
    let zone = b.resolution().zone().mm();
    let Some(upright) = one(local.edges().filter(|e| {
        c.ends
            .iter()
            .all(|p| e.start().point().distance(*p) <= zone || e.end().point().distance(*p) <= zone)
    })) else {
        return Err(lost());
    };
    let first = roll(
        &local,
        &[BlendAsk {
            edges: vec![upright.id()],
            ..ask.clone()
        }],
        opts,
        cx,
        budget,
    )?;
    if !first.done.report.is_clean() || !first.fills.is_empty() {
        return Err(lost());
    }
    let [wall] = first.made.as_slice() else {
        return Err(lost());
    };
    let mut vertical = wall.clone();
    vertical.edge = *line;
    let support = &first.done.body;
    let Some(f) = support.face(wall.face) else {
        return Err(lost());
    };
    let Some(axis) = (c.ends[1] - c.ends[0])
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Err(lost());
    };
    let mut asks = Vec::new();
    let mut source = BTreeMap::new();
    for (rim, p) in rims.iter().zip(c.ends) {
        let near = |q: Point3| (q - p).dot(axis).abs() <= zone;
        let Some(arc) = one(f
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| near(e.start().point()) && near(e.end().point())))
        else {
            return Err(lost());
        };
        let edges = support
            .edges()
            .filter(|e| {
                e.ends().iter().any(|v| arc.ends().contains(v))
                    && near(e.start().point())
                    && near(e.end().point())
            })
            .map(scx_brep::Edge::id)
            .collect::<Vec<_>>();
        let Some(&old) = rim.arcs.get(line).and_then(|v| v.first()) else {
            return Err(lost());
        };
        source.insert(arc.id(), old);
        asks.push(BlendAsk {
            edges,
            size: Size::Radius(rim.small),
            section: Section::Circle,
        });
    }
    let last = roll(support, &asks, opts, cx, budget)?;
    if !last.done.report.is_clean() || !last.fills.is_empty() {
        return Err(lost());
    }
    let Some(id) = one(last.done.changes.faces.kept(wall.face).into_iter()) else {
        return Err(lost());
    };
    vertical.face = id;
    let mut made = vec![vertical];
    for mut m in last.made {
        if let Some(&old) = source.get(&m.edge) {
            m.edge = old;
            m.ask = 0;
            made.push(m);
        }
    }
    if made.len() != 3 {
        return Err(lost());
    }
    cx.stop.check()?;
    let Some((body, changes)) = sew(b, &c, &last.done.body, &mut made, cx) else {
        return Err(lost());
    };
    cx.stop.check()?;
    Ok(Some(Blended::new(
        Done::new(body, changes, Report::empty(budget.used())),
        made,
        Vec::new(),
    )))
}
