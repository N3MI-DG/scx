// Written for solidcorex. Apache-2.0.

//! Row `PF6404`: rounds and chamfers of a ball's rim circles that use up the straight edge
//! between them.
//!
//! A cube cut by a ball a little larger than its edges' distance (radius 14.2 on a cube of
//! half side 10) keeps a short straight piece of each cube edge between two corners of the
//! ball. The two arcs of one face's circle on either side of that piece are picked, the piece
//! itself is not. At a small size each corner's rounds end on the piece; once the circle's
//! rail on the face no longer reaches the piece's line the piece lies wholly in what the round
//! takes off, no end is left to cut the round at, and the round of the one arc runs on along
//! the circle into the next.
//!
//! **What is built.** The body less each circle's region, every circle rounded alone, all
//! taken away together (the law of the crease trim's joint request, ruling `PF2689`): two
//! rounds that meet where the edge was meet in a sharp crease, as the edge was sharp and was
//! not picked. The region is the crease trim's own ([`turned_region`]: the section between the
//! edge and its rails, turned about the circle's axis), one for each run of picked arcs. It
//! is not the pin's: its blend refuses each of these (`ContinuesInto`); its crease trim's
//! mechanism is.
//!
//! **When.** Decided up front ([`rings`]) from each circle's own reach: the rail's radius on
//! the plane against the signed distance from the axis to each wall the circle is cut by, on
//! the body's own edges. Each circle is asked apart, so an off-centre ball needs no case of
//! its own: one circle may pass an edge that the other, cut by the first one's face, still
//! reaches. No Boolean's failure chooses or changes the route, and no plan without a used-up
//! unpicked edge comes here.
//!
//! **Why the turn takes nothing it should not.** In the angles between two arcs the plane
//! face ends at the wall, at distance `d` from the axis. The whole section lies at the rail's
//! radius `m` or farther from the axis. Where `m > d`, what the turn meets there of the part
//! is the round run on past the arc's end up to the wall, which is where the round ends, and
//! at the wall's own direction it meets nothing: a run that stops at an arc not picked stops
//! there, in the air. Where `m <= d` it takes the edge. Any other face changed is refused by
//! [`strayed`].
//!
//! **Not taken here** (the plan goes on as before): a chain that is not one arc between a
//! plane square to the arc's axis and a ball, a law or a size that differs round one circle,
//! an edge between two arcs that is not one straight convex edge to a wall square to the
//! plane, and a ball whose centre is past the wall. NURBS arcs or balls are not read as
//! circles or balls.

use super::{
    BTreeMap, BTreeSet, Bend, BlendAsk, Brep, Budget, Creased, Curve, Cx, EdgeId, EdgeShape,
    FaceId, Flats, InsertError, Overflow, Plan, PlanError, Ready, RollWhy, Round, Section, Sense,
    Size, Surface, Turned, Vec3, Wall, fmath, read, section, take, tools_of, turned_region, unit,
};

/// The edge between two arcs of a circle on its plane face.
#[derive(Clone, Copy)]
enum Gap {
    /// None: the two arcs join at a vertex.
    Split,
    /// A straight convex edge to a wall square to the plane.
    Wall {
        edge: EdgeId,
        face: FaceId,
        /// The unit direction from the axis square to the wall, out of the part.
        out: Vec3,
        /// The distance from the axis to the wall along `out`.
        far: f64,
    },
}

/// An arc of a circle on its plane face, and the pick that rounds it.
#[derive(Clone, Copy)]
struct Arc1 {
    edge: EdgeId,
    /// The loop runs with the edge.
    with: bool,
    ball: FaceId,
    picked: Option<(usize, usize)>,
}

/// A circle of the part: its arcs in the plane face's loop order, `gaps[i]` between arc `i` and
/// the next.
struct Circle1 {
    plane: FaceId,
    arcs: Vec<Arc1>,
    gaps: Vec<Gap>,
    /// The section at one picked arc's start (every picked arc of the circle has the same).
    round: Round,
    /// Which arc `round` was read at.
    read_at: usize,
    /// The rail's radius on the plane.
    rail: f64,
}

/// A run of picked arcs of one circle: the round, its regions' turn, and what it may change.
struct RunOf {
    round: Round,
    walls: Vec<FaceId>,
}

/// The body less the region of every picked circle, where a picked circle's round uses up an
/// unpicked straight edge between two of its arcs (module docs); `None` where none does or the
/// plan is not of this class.
///
/// # Errors
///
/// [`InsertError::Unrolled`] with [`RollWhy::RunsInto`] where the round would run on into an
/// arc that is not picked, and the crease trim's own refusals ([`take`]);
/// [`InsertError::Crease`] where a region or a Boolean does not finish.
pub(crate) fn rings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let tol = cx.doc.resolution().approx().mm();
    // perf: one section read a circle, on every plan of ball rims with an open arc, before the
    // corners read their own; not measured
    let Some(circles) = circles(body, plan, asks, budget, cx)? else {
        return Ok(None);
    };
    if !circles
        .iter()
        .flat_map(|c| c.gaps.iter().map(|g| used_up(g, c.rail, zone)))
        .any(|x| x)
    {
        return Ok(None);
    }
    for c in &circles {
        if !alike(body, asks, c, budget, cx)? {
            return Ok(None);
        }
    }
    let mut first = None;
    for c in &circles {
        for (i, gap) in c.gaps.iter().enumerate() {
            let (Some(a), Some(b)) = (c.arcs.get(i), c.arcs.get((i + 1) % c.arcs.len())) else {
                continue;
            };
            let Some(chain) = a.picked.or(b.picked).map(|(chain, _)| chain) else {
                continue;
            };
            let Gap::Wall { edge, .. } = *gap else {
                continue;
            };
            if !used_up(gap, c.rail, zone) {
                continue;
            }
            let overflow = Overflow::UsesUp { chain, edge };
            // the round runs on into the next arc, which is not asked: refused there, never
            // rounded unasked nor stopped at a place of our own
            if let Some(x) = [a, b].into_iter().find(|x| x.picked.is_none()) {
                return Err(InsertError::Unrolled {
                    overflow: Box::new(overflow),
                    why: RollWhy::RunsInto { edge: x.edge },
                });
            }
            first = first.or(Some(overflow));
        }
    }
    let Some(overflow) = first else {
        return Ok(None);
    };
    let mut runs = Vec::new();
    for c in circles {
        budget.charge(1)?;
        let Some(of) = runs_of(c) else {
            return Ok(None);
        };
        runs.extend(of);
    }
    let mut rounds = Vec::with_capacity(runs.len());
    let mut regions = Vec::with_capacity(runs.len());
    for run in runs {
        let mut r = run.round;
        r.across = run.walls;
        let Some(t) = r.turned else {
            return Ok(None);
        };
        match turned_region(&r, &t, &[None, None], &[], None, budget, cx) {
            Ok(Ok(w)) => regions.push(w),
            Ok(Err(why)) => {
                return Err(InsertError::Unrolled {
                    overflow: Box::new(overflow),
                    why,
                });
            }
            Err(cause) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause,
                });
            }
        }
        rounds.push(r);
    }
    let tools = tools_of(&rounds, regions, Vec::new(), tol, cx)?;
    let ready = Ready {
        overflow,
        rounds,
        tools,
        cuts_of: Vec::new(),
        cliffs_of: Vec::new(),
        besides_of: Vec::new(),
        flats: Flats::default(),
        tol,
        fill: false,
        walls_of: Vec::new(),
    };
    take(body, plan, asks, ready, budget, cx).map(Some)
}

/// Whether a rail of radius `rail` on the plane leaves nothing of the gap's edge: it does not
/// reach the wall, or leaves less of the edge than the part resolves (the touch, where the
/// edge is a point). The regions give the one body on either side of the touch, so the side a
/// rounding puts it on changes nothing but which route builds it.
fn used_up(gap: &Gap, rail: f64, zone: f64) -> bool {
    match *gap {
        Gap::Split => false,
        Gap::Wall { far, .. } => {
            rail <= far || ((rail - far) * (rail + far)).max(0.0).sqrt() * 2.0 <= zone
        }
    }
}

/// The circles of `plan`'s picks (module docs), by their plane face's id; `None` where a pick
/// is not of the class.
fn circles(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Circle1>>, InsertError> {
    let mut picks: BTreeMap<EdgeId, (usize, usize)> = BTreeMap::new();
    for (chain, planned) in plan.chains().iter().enumerate() {
        let constant = asks.get(planned.ask()).is_some_and(|a| {
            !matches!(a.size, Size::Law(_)) && matches!(a.section, Section::Circle | Section::Chord)
        });
        if planned.bend() != Bend::Convex || planned.trace().is_none() || !constant {
            return Ok(None);
        }
        for l in planned.chain().links() {
            if !body.edge(l.edge()).is_some_and(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
            }) {
                return Ok(None);
            }
            picks.insert(l.edge(), (chain, planned.ask()));
        }
    }
    // read from the faces alone, before any section: every other plan leaves here at no cost.
    // A whole circle has no edge beside it to use up
    let rim = |e: EdgeId| {
        body.edge(e).is_some_and(|e| {
            let on = |sphere: bool| {
                e.fins()
                    .any(|f| match body.face(f.face).map(scx_brep::Face::surface) {
                        Some(Surface::Sphere(_)) => sphere,
                        Some(Surface::Plane(_)) => !sphere,
                        _ => false,
                    })
            };
            on(true) && on(false)
        })
    };
    let open = |e: EdgeId| body.edge(e).is_some_and(|e| e.start().id() != e.end().id());
    if !picks.keys().all(|e| rim(*e)) || !picks.keys().any(|e| open(*e)) {
        return Ok(None);
    }
    let mut out: Vec<Circle1> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let edges: Vec<EdgeId> = picks.keys().copied().collect();
    for e in edges {
        if seen.contains(&e) {
            continue;
        }
        budget.charge(1)?;
        let Some(c) = circle(body, asks, &picks, e, budget, cx)? else {
            return Ok(None);
        };
        seen.extend(c.arcs.iter().map(|a| a.edge));
        out.push(c);
    }
    out.sort_by_key(|c| c.plane);
    Ok(Some(out))
}

/// The circle picked edge `e` is an arc of, read from its plane face's loop.
fn circle(
    body: &Brep,
    asks: &[BlendAsk],
    picks: &BTreeMap<EdgeId, (usize, usize)>,
    e: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Circle1>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(&(chain, ask_at)) = picks.get(&e) else {
        return Ok(None);
    };
    let Some(ask) = asks.get(ask_at) else {
        return Ok(None);
    };
    let mut flats = Flats::default();
    let Ok(round) = section(body, chain, ask_at, ask, e, false, &mut flats, budget, cx)? else {
        return Ok(None);
    };
    let Some(t) = round.turned else {
        return Ok(None);
    };
    let is = |f: FaceId, plane: bool| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(_)) => plane,
        Some(Surface::Sphere(_)) => !plane,
        _ => false,
    };
    let Some(k) = (0..2).find(|&k| {
        round.faces.get(k).is_some_and(|f| is(*f, true))
            && round.faces.get(1 - k).is_some_and(|f| is(*f, false))
    }) else {
        return Ok(None);
    };
    let of = |v: &[Vec3; 2], i: usize| v.get(i).copied();
    let (Some(&plane), Some(&ball), Some(on_plane), Some(on_ball)) = (
        round.faces.get(k),
        round.faces.get(1 - k),
        of(&round.feet, k),
        of(&round.feet, 1 - k),
    ) else {
        return Ok(None);
    };
    let Some(x0) = unit(round.start - t.centre) else {
        return Ok(None);
    };
    let rail = t.radius + on_plane.dot(x0);
    // into the part, along the axis: the side the ball's foot is on
    let down = on_ball.dot(t.axis);
    let Some(uses) = body.face(plane).and_then(|f| {
        f.loops()
            .find(|l| l.uses().any(|u| u.record().edge == e))
            .map(|l| {
                l.uses()
                    .map(|u| (u.record().edge, u.sense() == Sense::Forward))
                    .collect::<Vec<_>>()
            })
    }) else {
        return Ok(None);
    };
    // whether an edge is an arc of this circle, against the same ball
    let on = |x: EdgeId| -> Option<FaceId> {
        let edge = body.edge(x)?;
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let z: Vec3 = c.frame().z().into();
        let same = (c.frame().origin() - t.centre).length() <= tol
            && (c.radius().mm() - t.radius).abs() <= tol
            && z.cross(t.axis).length() <= 1e-9;
        let across = edge.fins().map(|f| f.face).find(|f| *f != plane)?;
        (same && one_ball(body, ball, across, tol)).then_some(across)
    };
    // start at the arc read, so no gap runs over the list's end but the last
    let Some(at) = uses.iter().position(|(x, _)| *x == e) else {
        return Ok(None);
    };
    let mut arcs: Vec<Arc1> = Vec::new();
    let mut gaps: Vec<Gap> = Vec::new();
    // the gap standing open since the last arc
    let mut open: Option<Gap> = None;
    for &(x, with) in uses.iter().cycle().skip(at).take(uses.len()) {
        budget.charge(1)?;
        if let Some(face) = on(x) {
            if !arcs.is_empty() {
                gaps.push(open.take().unwrap_or(Gap::Split));
            }
            arcs.push(Arc1 {
                edge: x,
                with,
                ball: face,
                picked: picks.get(&x).copied(),
            });
            continue;
        }
        let gap = wall(body, plane, x, (&t, down), tol, budget, cx)?;
        let (Some(gap), None) = (gap, open) else {
            return Ok(None);
        };
        open = Some(gap);
    }
    // a whole circle is one arc and no gap
    if !t.whole {
        gaps.push(open.take().unwrap_or(Gap::Split));
    }
    // the part lies on the axis's side of every wall there; one size round the circle, and no
    // arc picked up to a vertex where the next, joined to it, is not
    let near = arcs.iter().all(|a| {
        let Some((x, y)) = body
            .edge(a.edge)
            .map(|x| (x.start().point(), x.end().point()))
        else {
            return false;
        };
        gaps.iter().all(|g| match *g {
            Gap::Split => true,
            Gap::Wall { out, far, .. } => {
                [x, y].iter().all(|p| (*p - t.centre).dot(out) <= far + tol)
            }
        })
    });
    let joined = gaps.iter().enumerate().all(|(i, g)| {
        !matches!(g, Gap::Split)
            || arcs.get(i).map(|a| a.picked.is_some())
                == arcs.get((i + 1) % arcs.len()).map(|a| a.picked.is_some())
    });
    if !(near && joined) {
        return Ok(None);
    }
    Ok(Some(Circle1 {
        plane,
        arcs,
        gaps,
        round,
        read_at: 0,
        rail,
    }))
}

/// Whether every picked arc of `c` has the one section `c` was read with, so that one round
/// goes round the circle: the feet and the ball's centre, out from the axis and along it.
fn alike(
    body: &Brep,
    asks: &[BlendAsk],
    c: &Circle1,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    for a in c.arcs.iter().filter(|a| a.edge != c.round.edge) {
        let Some((chain, k)) = a.picked else {
            continue;
        };
        let Some(ask) = asks.get(k) else {
            return Ok(false);
        };
        let Ok(o) = section(body, chain, k, ask, a.edge, false, &mut flats, budget, cx)? else {
            return Ok(false);
        };
        if !same_section(&c.round, &o, c.plane, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether rounds `a` and `b` of arcs of one circle on `plane` have one section: the feet, and
/// the ball's centre and radius, at the same distance out from the axis and height along it.
fn same_section(a: &Round, b: &Round, plane: FaceId, tol: f64) -> bool {
    let read = |r: &Round| {
        let t = r.turned?;
        let x0 = unit(r.start - t.centre)?;
        let k = r.faces.iter().position(|f| *f == plane)?;
        // the axis turned to the first round's side
        let up = a.turned?.axis;
        let at = |v: Vec3| [v.dot(x0), v.dot(up)];
        let (on, off) = (at(*r.feet.get(k)?), at(*r.feet.get(1 - k)?));
        Some((on, off, r.circle.map(|(c, rad)| (at(c), rad))))
    };
    let near = |p: [f64; 2], q: [f64; 2]| p.iter().zip(q).all(|(x, y)| (x - y).abs() <= tol);
    let (Some(a), Some(b)) = (read(a), read(b)) else {
        return false;
    };
    near(a.0, b.0)
        && near(a.1, b.1)
        && match (a.2, b.2) {
            (None, None) => true,
            (Some((c, r)), Some((d, s))) => near(c, d) && (r - s).abs() <= tol,
            _ => false,
        }
}

/// Whether the faces lie on one ball, within `tol`.
fn one_ball(body: &Brep, a: FaceId, b: FaceId, tol: f64) -> bool {
    if a == b {
        return true;
    }
    match (
        body.face(a).map(scx_brep::Face::surface),
        body.face(b).map(scx_brep::Face::surface),
    ) {
        (Some(Surface::Sphere(x)), Some(Surface::Sphere(y))) => {
            (x.frame().origin() - y.frame().origin()).length() <= tol
                && (x.radius().mm() - y.radius().mm()).abs() <= tol
        }
        _ => false,
    }
}

/// Edge `e` of `plane` as a [`Gap::Wall`] of the circle turning by `t`: a line to a plane square
/// to `plane` that goes down into the part (`down`'s sign along the axis), the axis inside.
fn wall(
    body: &Brep,
    plane: FaceId,
    e: EdgeId,
    (t, down): (&Turned, f64),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Gap>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: curve @ Curve::Line(_),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let Some(face) = edge.fins().map(|f| f.face).find(|f| *f != plane) else {
        return Ok(None);
    };
    let Some(Surface::Plane(p)) = body.face(face).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    let n: Vec3 = p.frame().z().into();
    if n.dot(t.axis).abs() > 1e-9 {
        return Ok(None);
    }
    let far = (curve.point(interval.mid()) - t.centre).dot(n);
    let (out, far) = if far < 0.0 { (-n, -far) } else { (n, far) };
    if far <= tol {
        return Ok(None);
    }
    let reading = read(body, e, interval.mid(), budget, cx.stop)
        .map_err(|cause| InsertError::Plan(PlanError::trace(0, cause)))?;
    // the wall goes down into the part from the edge, and the plane face runs in to the axis
    let goes = |f: FaceId| {
        reading
            .faces
            .iter()
            .position(|x| *x == f)
            .and_then(|k| reading.into.get(k).copied())
    };
    let (Some(a), Some(b)) = (goes(face), goes(plane)) else {
        return Ok(None);
    };
    let convex = a.dot(t.axis) * down > 0.0 && b.dot(out) < 0.0;
    Ok(convex.then_some(Gap::Wall {
        edge: e,
        face,
        out,
        far,
    }))
}

/// The runs of picked arcs of a circle, each one round: the whole circle where every arc is
/// picked, else each stretch between arcs that are not, turned from the one wall's direction
/// to the other's. `None` where a run ends at no wall.
fn runs_of(c: Circle1) -> Option<Vec<RunOf>> {
    let n = c.arcs.len();
    let read = c.arcs.get(c.read_at)?;
    let t = c.round.turned?;
    let wall = |g: &Gap| match *g {
        Gap::Wall { face, .. } => Some(face),
        Gap::Split => None,
    };
    let carried = |arcs: &[Arc1]| -> Vec<(usize, EdgeId, usize)> {
        arcs.iter()
            .filter_map(|a| a.picked.map(|(chain, ask)| (chain, a.edge, ask)))
            .collect()
    };
    if c.arcs.iter().all(|a| a.picked.is_some()) {
        let mut walls: Vec<FaceId> = c.gaps.iter().filter_map(wall).collect();
        walls.extend(c.arcs.iter().map(|a| a.ball));
        let mut round = c.round;
        round.arcs = carried(&c.arcs);
        round.turned = Some(Turned {
            sweep: std::f64::consts::TAU,
            whole: true,
            ..t
        });
        return Some(vec![RunOf { round, walls }]);
    }
    let x0 = unit(c.round.start - t.centre)?;
    let y0 = t.axis.cross(x0);
    // the wall direction of a gap, by its turn past the start of the arc read, in [0, tau)
    let turn = |g: &Gap| match *g {
        Gap::Wall { out, .. } => {
            let a = fmath::atan2(out.dot(y0), out.dot(x0));
            Some(if a < 0.0 {
                a + std::f64::consts::TAU
            } else {
                a
            })
        }
        Gap::Split => None,
    };
    let picked = |i: usize| c.arcs.get(i % n).is_some_and(|a| a.picked.is_some());
    let mut out = Vec::new();
    for first in (0..n).filter(|&i| picked(i) && !picked(i + n - 1)) {
        let len = (0..n).take_while(|k| picked(first + k)).count();
        let arcs: Vec<Arc1> = (0..len)
            .filter_map(|k| c.arcs.get((first + k) % n).copied())
            .collect();
        let gaps: Vec<Gap> = (0..=len)
            .filter_map(|k| c.gaps.get((first + n - 1 + k) % n).copied())
            .collect();
        // in the loop's order, then in the turn's
        let (a, b) = (turn(gaps.first()?)?, turn(gaps.last()?)?);
        let (from, to) = if read.with { (a, b) } else { (b, a) };
        let sweep = if to > from {
            to - from
        } else {
            to - from + std::f64::consts::TAU
        };
        let r = &c.round;
        let round = Round {
            start: t.centre + t.turn(r.start - t.centre, from),
            dir: t.turn(r.dir, from),
            feet: r.feet.map(|f| t.turn(f, from)),
            circle: r.circle.map(|(o, rad)| (t.turn(o, from), rad)),
            walls: r.walls.map(|w| {
                w.map(|w| Wall {
                    centre: t.turn(w.centre, from),
                    ..w
                })
            }),
            turned: Some(Turned {
                sweep,
                whole: false,
                ..t
            }),
            chain: arcs.first()?.picked?.0,
            edge: arcs.first()?.edge,
            ask: arcs.first()?.picked?.1,
            arcs: carried(&arcs),
            across: Vec::new(),
            blend: None,
            ends: r.ends,
            faces: r.faces,
            taper: None,
            off: r.off,
            note: r.note,
        };
        let mut walls: Vec<FaceId> = gaps.iter().filter_map(wall).collect();
        walls.extend(arcs.iter().map(|a| a.ball));
        out.push(RunOf { round, walls });
    }
    Some(out)
}
