// Written for solidcorex. Apache-2.0.
//! [`boolean_given`]: the Boolean with incidences the caller states (research 75 §2.6, row
//! BO21), each checked, the true ones used to skip their curve-surface roots.
//!
//! A caller often knows where its operands meet: a boss is sketched on a face, a pocket's
//! floor is a face of the stock moved down, two parts are mated face to face. It states that
//! as [`Fact`]s in [`Incidences`]. Each fact is a claim the Boolean's own tests decide, so it
//! is checked against them, never taken on trust:
//!
//! - [`Fact::EdgeOnFace`]: the edge lies on the face's surface, within coincidence, along its
//!   whole length. Stage 2's edge-face test reads it through
//!   [`scx_surface::curve_on_surface`]: on a plane, a closed-form bound on the edge's height
//!   above it proves it with no root isolated; where the bound does not (or the surface is
//!   curved, whose roots are as cheap as any bound), the roots are isolated as without the
//!   fact, and a fact they show false is [`BooleanRefusal::FalseFact`].
//! - [`Fact::FaceOnFace`]: the faces lie on one surface and overlap over an area. Stage 4
//!   decides it as without the fact (the pair's closed form is a few operations); a pair it
//!   does not find coincident with an overlap of some width is
//!   [`BooleanRefusal::FalseFact`]. What it saves is in stage 2: on one surface, every
//!   edge of either face lies on the other's surface, so each such edge-face test is tried
//!   by the bound first. Those edge facts are implied, not stated: one the bound does not
//!   prove is answered by the roots as without any fact, and its answer is never a refusal.
//! - [`Fact::TangentAlong`] (row AR-24): the edge lies on the face's surface, as
//!   `EdgeOnFace` (stage 2 checks it so), and `own`, a face of its own operand that it bounds,
//!   is tangent to that surface along it. Stage 4 proves, for that face pair, that the
//!   two surfaces meet only along the net's rim (`tangent_along`: a plane and a NURBS net
//!   one span across, the net's rim row and the `order` next on the plane, every other control point
//!   strictly on one side), and skips the pair: what its trace would find lies along the
//!   rim's edges, which stage 2 answers. A pair it does not prove is
//!   [`BooleanUnsupported::TangentFact`](crate::BooleanUnsupported::TangentFact), never
//!   [`BooleanRefusal::FalseFact`]: its bounds failing (a control row across the plane, a
//!   strip past the bar) find no common point off the rim, so they do not refute the fact
//!   (PF2753). It is not traced in its place.
//! - [`Fact::CrossesAlong`] (SD7): as `TangentAlong`, but `own` crosses the surface along
//!   the edge (a NURBS net whose rim row alone lies on the plane, every other row strictly on
//!   one side). Checked and used the same way, with the crossing's proof.
//!
//! - [`Fact::SameEdge`] (row `PF6388`): an edge of either operand is one edge, both on one
//!   carrier over one interval. It is judged at once, by what is stored: the carriers equal and
//!   the intervals equal, to the bit. Ends near each other do not make two trims one: a curve
//!   that passes one place twice has two intervals whose ends are within coincidence, one with
//!   a lobe the other has not. It decides what the operands' geometry leaves open: whose a touch of that edge beside its end is, where the other body's face has the end on
//!   its rim and stands off it by its own accuracy (`Given::is_end_of`). It is the one fact
//!   that may change the answer; what follows is of the others.
//!
//! **The same result.** A fact only ever replaces [`scx_surface::intersect_curve`] by
//! [`scx_surface::curve_on_surface`] for one edge and face. That gives the same answer to
//! the bit: proved, every event the roots could give is near, so the answer is the
//! overlap's clip, the very function `intersect_curve` returns then; not proved, it is
//! `intersect_curve`. Everything else runs as in [`boolean`](crate::boolean). So with true
//! facts the body and changes are [`boolean`](crate::boolean)'s; only the work charged is
//! less (the bound's one unit against two root isolations per piece), and a budget too
//! small for `boolean` may suffice here.
//!
//! **A false fact changes nothing silently.** A stated fact is false exactly when the test
//! it stands for disagrees: the roots find the edge leaving the surface, or stage 4 finds
//! no coincident overlap. Proved facts are true by the bound, so they are never the false
//! ones; every other fact is judged by the same test that answers without it. A fact on an
//! edge or face its operand does not have, on an edge with no curve, or on a third
//! operand, is false too, and so is a `SameEdge` whose stored curves or intervals differ. The
//! check of a stated edge fact whose edge and face stage 2 never pairs (their boxes apart, or
//! the face in no pair) runs the same test on its own.

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Operand, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{OnSurface, SurfaceError, curve_on_surface, read_as};

use crate::boolean::{BooleanOp, Interference, NoItems, run};
use crate::cells::Rule;
use crate::contact::{Contact, On};
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, recorded};
use crate::tangent_along::NetRead;

/// An incidence of the two operands a caller states.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Fact {
    /// Face `a` of operand 0 and face `b` of operand 1 lie on one surface, within
    /// coincidence, and overlap over an area.
    FaceOnFace {
        /// Operand 0's face.
        a: FaceId,
        /// Operand 1's face.
        b: FaceId,
    },
    /// The edge of `operand` lies on the surface of `face`, a face of the other operand,
    /// within coincidence along its whole length. The face's trim is not stated: an edge on
    /// the surface outside the face is true and meets nothing.
    EdgeOnFace {
        /// The edge's operand: 0 or 1.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
        /// The other operand's face.
        face: FaceId,
    },
    /// The edge of `operand` lies on the surface of `face`, a face of the other operand, and
    /// `own`, a face of `operand` the edge bounds, is tangent to that surface along it: the
    /// two meet nowhere else (row AR-24; a blend's rail on its support). Stage 2 checks the
    /// edge on the face as [`Fact::EdgeOnFace`]; stage 4 proves that the pair (`own`,
    /// `face`) has no branch but the edge, and does not trace it.
    TangentAlong {
        /// The edge's operand: 0 or 1.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
        /// The face of `operand` the edge bounds that is tangent to `face` along it.
        own: FaceId,
        /// The other operand's face.
        face: FaceId,
        /// The order of the contact, 1 or more: 1 for a circular section's net, 2 (3) for
        /// a G2 (G3) section's, whose rim row and the `order` next lie on the plane (row
        /// PF5204).
        order: u8,
    },
    /// The edge of `operand` lies on the surface of `face`, a face of the other operand, and
    /// `own`, a face of `operand` the edge bounds, crosses that surface along it: the two
    /// meet nowhere else (SD7; a blend region's side face standing on its support along the
    /// rail). Checked as [`Fact::TangentAlong`] is: stage 2 checks the edge on the face, and
    /// stage 4 proves that the pair (`own`, `face`) has no branch but the edge, and does not
    /// trace it.
    CrossesAlong {
        /// The edge's operand: 0 or 1.
        operand: Operand,
        /// The edge.
        edge: EdgeId,
        /// The face of `operand` the edge bounds that crosses `face` along it.
        own: FaceId,
        /// The other operand's face.
        face: FaceId,
    },
    /// Edge `a` of operand 0 and edge `b` of operand 1 are one: one carrier over one interval,
    /// both equal as stored, not near. What a caller states that built one operand along an edge
    /// of the other (row `PF6388`: a blend's fill on the seam of the face it stands on).
    SameEdge {
        /// Operand 0's edge.
        a: EdgeId,
        /// Operand 1's edge.
        b: EdgeId,
    },
}

impl fmt::Display for Fact {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::FaceOnFace { a, b } => {
                write!(f, "operand 0's {a} on operand 1's {b}")
            }
            Self::EdgeOnFace {
                operand,
                edge,
                face,
            } => write!(f, "{operand}'s {edge} on the other operand's {face}"),
            Self::TangentAlong {
                operand,
                edge,
                own,
                face,
                order,
            } => write!(
                f,
                "{operand}'s {edge} on the other operand's {face}, its {own} tangent to it there \
                 to order {order}"
            ),
            Self::CrossesAlong {
                operand,
                edge,
                own,
                face,
            } => write!(
                f,
                "{operand}'s {edge} on the other operand's {face}, its {own} crossing it there"
            ),
            Self::SameEdge { a, b } => write!(f, "operand 0's {a} one with operand 1's {b}"),
        }
    }
}

/// How a stated contact stands on its two faces alone ([`Fact::stands_alone`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Standing {
    /// Proved.
    Proved,
    /// It holds as far as a sampled distance does, which is no bound.
    Estimated,
    /// Not proved, or not a contact this reads. Nothing is refuted.
    NoProof,
}

impl Fact {
    /// Whether this [`Fact::TangentAlong`] or [`Fact::CrossesAlong`] is proved before the
    /// Boolean runs, `own` on the operand holding the edge, `other` on the other one: the
    /// proof stage 4 makes of it (`tangent_along`), on the same net read of `own` over its
    /// uv box, at the least reach the Boolean can read for the pair (the resolution's, with
    /// no accuracy). Proved here, it is proved there, whose reach is at least that. Lets a
    /// caller state a contact only where it holds, so that a contact whose proof fails is
    /// traced as with no fact instead of refused (row PF5204). A proof only: a contact that
    /// holds by a sampled distance is [`Standing::Estimated`] ([`Fact::stands_alone`]). False
    /// for any other fact, or faces that are neither a plane and a NURBS net nor a cone and a
    /// round.
    #[must_use]
    pub fn proved_alone(&self, own: &Brep, other: &Brep) -> bool {
        self.stands_alone(own, other) == Standing::Proved
    }

    /// How the contact of [`Fact::proved_alone`] stands. A round's with its cone (row PF6586)
    /// may rest on the round's net's sampled distance: a Boolean takes it, its result owing
    /// [`scx_num::cert::Owed::TangentContact`], and a caller that states it answers for that
    /// debt on what it makes of the result.
    #[must_use]
    pub fn stands_alone(&self, own: &Brep, other: &Brep) -> Standing {
        self.stands_along(own, other)
            .map_or(Standing::NoProof, |(standing, _)| standing)
    }

    /// [`Fact::stands_alone`] with the row of `own`'s surface that is the contact line, all of it;
    /// `None` where the contact is not proved.
    fn stands_along(&self, own: &Brep, other: &Brep) -> Option<(Standing, Row)> {
        let (own_face, face, contact) = match *self {
            Self::TangentAlong {
                own: o,
                face,
                order,
                ..
            } => (o, face, crate::tangent_along::Contact::Tangent { order }),
            Self::CrossesAlong { own: o, face, .. } => {
                (o, face, crate::tangent_along::Contact::Crossing)
            }
            Self::FaceOnFace { .. } | Self::EdgeOnFace { .. } | Self::SameEdge { .. } => {
                return None;
            }
        };
        let (net, plane) = (own.face(own_face)?, other.face(face)?);
        let res = own.resolution();
        let reach = scx_num::tol::coincidence_reach_3d(
            res,
            scx_num::units::Accuracy::ZERO,
            scx_num::units::Accuracy::ZERO,
            0.0,
        )
        .mm();
        let uv = net.uv_box()?;
        if let (scx_surface::Surface::Cone(cone), &Self::TangentAlong { order: 1, .. }) =
            (plane.surface(), self)
        {
            let standing = match crate::tangent_ball::meets_along(cone, net.surface(), reach) {
                crate::tangent_ball::Contact::Proved => Standing::Proved,
                crate::tangent_ball::Contact::Estimated => Standing::Estimated,
                crate::tangent_ball::Contact::NoProof => return None,
            };
            let high = crate::tangent_ball::rail_is_high(cone, net.surface(), &uv, reach)?;
            return Some((standing, (ParamAxis::V, high)));
        }
        let plane_uv = plane.uv_box()?;
        let (read, gap) = read_as(net.surface(), &uv, res.zone().mm());
        let read = NetRead::of(net.surface(), &uv, (&read, gap))?;
        let (axis, high, _) =
            crate::tangent_along::rim_met(plane.surface(), &plane_uv, &read, reach, contact)?;
        Some((Standing::Proved, (axis, high)))
    }
}

/// An end row of a face's surface: where the parameter is at its least (`false`) or greatest.
type Row = (ParamAxis, bool);

/// The facts a caller states for [`boolean_given`], each once, in order.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Incidences(Vec<Fact>);

impl Incidences {
    /// No facts: [`boolean_given`] is then [`boolean`](crate::boolean).
    pub const NONE: Self = Self(Vec::new());

    /// The facts, sorted, each once.
    #[must_use]
    pub fn facts(&self) -> &[Fact] {
        &self.0
    }
}

impl FromIterator<Fact> for Incidences {
    fn from_iter<I: IntoIterator<Item = Fact>>(iter: I) -> Self {
        let mut facts: Vec<Fact> = iter.into_iter().collect();
        facts.sort_unstable();
        facts.dedup();
        Self(facts)
    }
}

/// The Boolean `op` of `a` and `b` as [`boolean`](crate::boolean), with `facts` stated.
///
/// True facts about faces ([`Fact::FaceOnFace`], [`Fact::EdgeOnFace`], [`Fact::TangentAlong`],
/// [`Fact::CrossesAlong`]) leave the body and changes as they are without them, in less work.
/// A true [`Fact::SameEdge`] saves no work and can change the answer: a touch of the edge on a
/// face of the other operand, beside the end the two share, is read as that end's and not as a
/// place of its own. The Boolean can then build where [`boolean`](crate::boolean) refuses, or
/// build a body without the vertex the touch would make.
///
/// See the [module](self) for how each fact is checked and used.
///
/// # Errors
///
/// [`BooleanRefusal::FalseFact`] for the first fact (in their order) found false: an edge
/// the roots find leaving the face's surface, a face pair stage 4 does not find coincident
/// over an area, two edges stated one whose stored curves or intervals differ, or a fact
/// naming an entity its operand does not have. Otherwise as [`boolean`](crate::boolean). A
/// stated edge-on-face fact stage 2 does not test is checked on its own by the same test, which
/// reads NURBS edges and faces; one it cannot decide is [`BooleanUnsupported::Nurbs`], and a
/// stated contact stage 4 does not prove [`BooleanUnsupported::TangentFact`].
pub fn boolean_given(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    run(a, b, &Rule::of(op), facts, cx)
}

/// How a stage-2 edge-face test is to be read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Lies {
    /// The caller stated it: a refusal when the edge leaves.
    Stated(Fact),
    /// A stated face pair implies it: the roots' answer when the bound does not prove it.
    Implied,
}

/// The facts read against the operands: which edge-face tests try the bound first, and
/// what is left to judge after stages 2 and 4.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Given {
    /// The edge-face tests a fact covers, by the edge's side, edge and face.
    edges: BTreeMap<(Side, EdgeId, FaceId), Lies>,
    /// The stated face pairs, `a`'s face then `b`'s, with their facts.
    faces: Vec<(FaceId, FaceId, Fact)>,
    /// The face pairs a stated tangent contact covers, `a`'s face then `b`'s, the side of the
    /// edge, with their facts.
    tangent: Vec<TangentPair>,
    /// The edges stated one, `a`'s then `b`'s, each pair found so.
    same: Vec<[EdgeId; 2]>,
}

/// A face pair a stated [`Fact::TangentAlong`] covers: `a`'s face, `b`'s face, the side whose
/// face bounds the edge (the net's), and the fact.
pub(crate) type TangentPair = (FaceId, FaceId, Side, Fact);

impl Given {
    /// No facts.
    pub(crate) const NONE: Self = Self {
        edges: BTreeMap::new(),
        faces: Vec::new(),
        tangent: Vec::new(),
        same: Vec::new(),
    };

    /// `facts` read against `ops`.
    ///
    /// # Errors
    ///
    /// [`BooleanRefusal::FalseFact`] for a fact naming an entity its operand does not have, and
    /// for a [`Fact::SameEdge`] whose edges are not one.
    pub(crate) fn of(ops: Operands<'_>, facts: &Incidences) -> Result<Self, BooleanError> {
        let mut given = Self::NONE;
        // Implied first, so a stated fact on the same test replaces its entry.
        for &fact in facts.facts() {
            if let Fact::FaceOnFace { a, b } = fact {
                let (Some(fa), Some(fb)) = (ops.a.face(a), ops.b.face(b)) else {
                    return Err(false_fact(fact));
                };
                for (side, face, other) in [(Side::A, fa, b), (Side::B, fb, a)] {
                    for u in face.uses() {
                        given
                            .edges
                            .insert((side, u.edge().id(), other), Lies::Implied);
                    }
                }
                given.faces.push((a, b, fact));
            }
        }
        for &fact in facts.facts() {
            if let Fact::SameEdge { a, b } = fact {
                if !one_edge(ops, a, b) {
                    return Err(false_fact(fact));
                }
                given.same.push([a, b]);
            }
            if let Fact::EdgeOnFace {
                operand,
                edge,
                face,
            }
            | Fact::TangentAlong {
                operand,
                edge,
                face,
                ..
            }
            | Fact::CrossesAlong {
                operand,
                edge,
                face,
                ..
            } = fact
            {
                let side = Side::BOTH
                    .into_iter()
                    .find(|s| s.operand() == operand)
                    .ok_or_else(|| false_fact(fact))?;
                if ops.of(side).edge(edge).is_none() || ops.of(side.other()).face(face).is_none() {
                    return Err(false_fact(fact));
                }
                given.edges.insert((side, edge, face), Lies::Stated(fact));
                if let Fact::TangentAlong { own, .. } | Fact::CrossesAlong { own, .. } = fact {
                    // `own` must be a face of the edge's operand that the edge bounds.
                    let bounds = ops
                        .of(side)
                        .face(own)
                        .is_some_and(|f| f.uses().any(|u| u.edge().id() == edge));
                    if !bounds {
                        return Err(false_fact(fact));
                    }
                    given.tangent.push(match side {
                        Side::A => (own, face, side, fact),
                        Side::B => (face, own, side, fact),
                    });
                }
            }
        }
        Ok(given)
    }

    /// Whether any two edges are stated one ([`Fact::SameEdge`]).
    pub(crate) const fn states_edges(&self) -> bool {
        !self.same.is_empty()
    }

    /// Whether a touch of `side`'s edge `g` on the other side's face `f` can only be `g`'s end
    /// `v` (row `PF6388`): `g` is stated one with an edge `e` of `f`'s own body that does not
    /// bound `f`, whose end `u` at `v` is a vertex of `f`'s boundary held with `v` in
    /// `contacts`, and whose other end is not on `f`'s boundary.
    ///
    /// A body's face and an edge that does not bound it meet at the vertices they share and
    /// nowhere else, so `e`, and `g`, which is `e`, meets `f` at `u` alone. Where `f` stands
    /// off its rim by its accuracy, its surface can touch `e` again beside `u`; that is the
    /// same meeting. With both ends on `f`'s boundary nothing says which end's it is, and the
    /// touch is kept; so is one past a stretch of `g` that leaves `f` (the caller proves the
    /// whole piece back to `v` near).
    pub(crate) fn is_end_of(
        &self,
        ops: Operands<'_>,
        contacts: &[Contact],
        (side, g, v): (Side, EdgeId, VertexId),
        f: FaceId,
    ) -> bool {
        let other = side.other();
        let (Some(edge), Some(face)) = (ops.of(side).edge(g), ops.of(other).face(f)) else {
            return false;
        };
        let [first, last] = edge.ends();
        if first == last {
            return false;
        }
        let rim: BTreeSet<VertexId> = face.uses().flat_map(|u| u.edge().ends()).collect();
        self.same.iter().any(|&[a, b]| {
            let (mine, own) = match side {
                Side::A => (a, b),
                Side::B => (b, a),
            };
            let Some(e) = ops.of(other).edge(own).filter(|_| mine == g) else {
                return false;
            };
            // one interval on one carrier: the ends answer in order
            let [p, q] = e.ends();
            let (u, far) = if v == first { (p, q) } else { (q, p) };
            !e.fins().any(|fin| fin.face == f)
                && rim.contains(&u)
                && !rim.contains(&far)
                && contacts.iter().any(|k| {
                    let [ka, kb] = k.members;
                    let (km, ko) = match side {
                        Side::A => (ka, kb),
                        Side::B => (kb, ka),
                    };
                    matches!((km.on, ko.on), (On::Vertex(x), On::Vertex(y)) if x == v && y == u)
                })
        })
    }

    /// The face pairs the stated tangent contacts cover, for stage 4.
    pub(crate) fn tangent_pairs(&self) -> Vec<TangentPair> {
        self.tangent.clone()
    }

    /// The rails of the stated [`Fact::TangentAlong`]s that lie on their support, a plane or a
    /// cone (row PF6586), each proved here on its own ([`lies_on`]): a fact is not taken on
    /// trust, and a rail off its support may be seen as a point along [`Rail::view`]. A stated
    /// edge off its support is left to stage 2's own test of the fact, which refuses it. Only
    /// those of a face and support that are together all the face holds of its contact line
    /// ([`covering`]): facts may be stated of a part of it, and those pairs are read as any other.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, and any error of the test but an input it does not support,
    /// whose rail is left out.
    // perf: one edge-surface test per stated tangent contact, which stage 2 makes again over
    // the face's box, and one contact proof, which stage 4 makes again.
    pub(crate) fn rails(
        &self,
        ops: Operands<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Rails, BooleanError> {
        let mut rails = Vec::new();
        let mut rows: Vec<Row> = Vec::new();
        for &(_, _, of, fact) in &self.tangent {
            let Fact::TangentAlong {
                edge,
                own,
                face: support,
                ..
            } = fact
            else {
                continue;
            };
            let view = match ops
                .of(of.other())
                .face(support)
                .map(scx_brep::Face::surface)
            {
                Some(scx_surface::Surface::Plane(p)) => *p.frame().z(),
                Some(scx_surface::Surface::Cone(c)) => *c.frame().z(),
                _ => continue,
            };
            match lies_on(ops, of, edge, support, budget, stop) {
                Ok(true) => {
                    if let Some((_, row)) = fact.stands_along(ops.of(of), ops.of(of.other())) {
                        rows.push(row);
                        rails.push(Rail {
                            side: of,
                            edge,
                            own,
                            support,
                            view,
                        });
                    }
                }
                Ok(false) | Err(BooleanError::Unsupported(_)) => {}
                Err(e) => return Err(e),
            }
        }
        let whole: Vec<Rail> = rails
            .iter()
            .zip(&rows)
            .filter(|(r, row)| {
                let of = |x: &&Rail| (x.side, x.own, x.support) == (r.side, r.own, r.support);
                let edges: Vec<EdgeId> = rails.iter().filter(of).map(|x| x.edge).collect();
                ops.of(r.side)
                    .face(r.own)
                    .is_some_and(|f| covering(f, **row, &edges).contains(&r.edge))
            })
            .map(|(r, _)| *r)
            .collect();
        Ok(Rails(whole))
    }

    /// How the test of `edge` of `side` against `face` is to be read, if a fact covers it.
    pub(crate) fn edge(&self, side: Side, edge: EdgeId, face: FaceId) -> Option<Lies> {
        self.edges.get(&(side, edge, face)).copied()
    }

    /// The stated edge facts stage 2 left unjudged: those with no span, which it either
    /// never tested or found on the surface outside the face. Each is tested on its own.
    ///
    /// # Errors
    ///
    /// [`BooleanRefusal::FalseFact`] for one the edge leaves; as stage 2's edge-face test.
    pub(crate) fn judge_edges(
        &self,
        ops: Operands<'_>,
        found: &Interference,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        for (&(side, edge, face), lies) in &self.edges {
            let Lies::Stated(fact) = *lies else {
                continue;
            };
            let spanned = found
                .spans
                .iter()
                .any(|s| (s.side, s.edge, s.face) == (side, edge, face));
            if !spanned && !lies_on(ops, side, edge, face, budget, stop)? {
                return Err(false_fact(fact));
            }
        }
        Ok(())
    }

    /// The stated face pairs against stage 4's coincident pairs.
    ///
    /// # Errors
    ///
    /// [`BooleanRefusal::FalseFact`] for a pair stage 4 did not find coincident over an
    /// area.
    pub(crate) fn judge_faces(&self, ff: &FaceFace) -> Result<(), BooleanError> {
        for &(a, b, fact) in &self.faces {
            if !ff.coincident.iter().any(|c| c.faces == [a, b]) {
                return Err(false_fact(fact));
            }
        }
        Ok(())
    }
}

/// Whether operand 0's edge `a` and operand 1's edge `b` are one ([`Fact::SameEdge`]): the
/// stored curves equal and the stored intervals equal. No allowance: [`Given::is_end_of`] carries
/// what is known of the one edge over to the other, over all of it.
fn one_edge(ops: Operands<'_>, a: EdgeId, b: EdgeId) -> bool {
    let (Some(ea), Some(eb)) = (ops.a.edge(a), ops.b.edge(b)) else {
        return false;
    };
    matches!(
        (ea.shape(), eb.shape()),
        (
            EdgeShape::Curve { curve: ca, interval: ia },
            EdgeShape::Curve { curve: cb, interval: ib },
        ) if ia == ib && ca == cb
    )
}

/// The edges of `rails`, stated of `face`, that are together all it holds of `row`, the end row of
/// its surface that is its contact line, but for ends of its other edges: a contact along that
/// line is then along these or at a vertex, whose own tests answer. None where that is not proved.
///
/// The contact's own proof names the row ([`Fact::stands_along`]): the ball's foot on a cone, the
/// net's rim on a plane. As an end of the face's uv box, a point of the face on it is on the
/// face's boundary. Each use keeps to the row all along, and then its edge must be stated, or is
/// proved off it but at its own ends, its parameter across moving strictly away from the row over
/// the piece next to an end, and nowhere on it past that, by halving in intervals. A stated edge
/// of the second kind is no part of the contact line, and is not answered: where a round is cut
/// square across its rail, the section leaves the rail along the support, and for a stretch of
/// `sqrt(2 r d)` (`r` the round's radius, `d` the pair's reach) lies on it too. Not proved for a
/// rail in a row's part only, a seam used twice, or a use that is a point.
fn covering(face: scx_brep::Face<'_>, (across, high): Row, rails: &[EdgeId]) -> Vec<EdgeId> {
    let Some(b) = face.uv_box() else {
        return Vec::new();
    };
    let (axis, lo, hi) = match across {
        ParamAxis::U => (0, b.x_min(), b.x_max()),
        ParamAxis::V => (1, b.y_min(), b.y_max()),
    };
    let row = if high { hi } else { lo };
    // the rounding and the fit of a uv curve: a millionth of the way across
    let near = 1e-6 * (hi - lo);
    let on = Ivl::new(row - near, row + near);
    let mut along = Vec::new();
    let whole = near > 0.0
        && face.uses().all(|u| {
            let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                return false;
            };
            let edge = u.edge().id();
            if rails.contains(&edge) && keeps(curve, *interval, axis, on, 0) {
                along.push(edge);
                return true;
            }
            leaves(curve, *interval, axis, on)
        });
    if whole { along } else { Vec::new() }
}

/// How often a uv curve's range is halved before it counts as not proved ([`covering`]).
const HALVINGS: u32 = 12;

/// How often the piece next to an end is halved until the curve is seen to leave the row there
/// ([`leaves`]). The enclosure of its change narrows with the piece, but from the width of the
/// curve's last span down, which may be a small part of a traced section: at a round of 18 on the
/// cone of row PF6586 it takes 14. Each step costs a few evaluations.
const END_HALVINGS: u32 = 30;

/// The coordinate `axis` of `c` over `t` and its change there, enclosed.
fn coordinate(c: &Curve2, t: Extent1d, axis: usize) -> (Ivl, Ivl) {
    let jet = c.jet_over::<Ivl, 1>(Ivl::new(t.min(), t.max()), Approach::Above);
    if axis == 0 {
        (jet.point.x, jet.d[0].x)
    } else {
        (jet.point.y, jet.d[0].y)
    }
}

/// The two halves of `t`.
fn halves(t: Extent1d) -> [Option<Extent1d>; 2] {
    let m = t.mid();
    [Extent1d::new(t.min(), m), Extent1d::new(m, t.max())]
}

/// Whether the coordinate `axis` of `c` stays in `on` all over `t`.
fn keeps(c: &Curve2, t: Extent1d, axis: usize, on: Ivl, depth: u32) -> bool {
    let (x, _) = coordinate(c, t, axis);
    (x.lo >= on.lo && x.hi <= on.hi)
        || (depth < HALVINGS
            && halves(t)
                .into_iter()
                .all(|h| h.is_some_and(|h| keeps(c, h, axis, on, depth + 1))))
}

/// Whether the coordinate `axis` of `c` is outside `on` all over `t`.
fn misses(c: &Curve2, t: Extent1d, axis: usize, on: Ivl, depth: u32) -> bool {
    let (x, _) = coordinate(c, t, axis);
    x.lo > on.hi
        || x.hi < on.lo
        || (depth < HALVINGS
            && halves(t)
                .into_iter()
                .all(|h| h.is_some_and(|h| misses(c, h, axis, on, depth + 1))))
}

/// Whether the coordinate `axis` of `c` is outside `on` all over `t` but next to an end of `t`,
/// which it leaves strictly one way.
fn leaves(c: &Curve2, t: Extent1d, axis: usize, on: Ivl) -> bool {
    let [Some(a), Some(b)] = halves(t) else {
        return false;
    };
    // `half` with its end at `t`'s own end, `first` where that is its start
    let from_end = |mut half: Extent1d, first: bool| {
        for _ in 0..END_HALVINGS {
            if misses(c, half, axis, on, HALVINGS - 4) {
                return true;
            }
            let [Some(x), Some(y)] = halves(half) else {
                return false;
            };
            let (near, far) = if first { (x, y) } else { (y, x) };
            let (_, d) = coordinate(c, near, axis);
            let one_way = d.lo > 0.0 || d.hi < 0.0;
            if !misses(c, far, axis, on, HALVINGS - 4) {
                return false;
            }
            if one_way {
                return true;
            }
            half = near;
        }
        false
    };
    from_end(a, true) && from_end(b, false)
}

/// The rail of a stated tangent contact, proved on its support ([`Given::rails`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rail {
    /// The side of the edge and of the face it bounds.
    pub(crate) side: Side,
    /// The rail.
    pub(crate) edge: EdgeId,
    /// The face tangent to the support along the rail.
    pub(crate) own: FaceId,
    /// The other side's face.
    pub(crate) support: FaceId,
    /// A direction the support is seen one to one along: a plane's normal, a cone's axis (one
    /// nappe, as the fact's proof holds the rail to one, `tangent_ball`).
    pub(crate) view: Vec3,
}

/// The rails of an operation's stated tangent contacts ([`Given::rails`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Rails(Vec<Rail>);

impl Rails {
    /// The rails stated and proved of `face` of the other operand with a support that `edge` of
    /// `side` bounds, and so lies on: `face` meets that support nowhere but along its contact
    /// line, all it holds of which these are ([`covering`]). All of one support, the first stated. Empty where no
    /// contact says so.
    pub(crate) fn of(
        &self,
        ops: Operands<'_>,
        side: Side,
        edge: EdgeId,
        face: FaceId,
    ) -> Vec<Rail> {
        let bounds = |support: FaceId| {
            ops.of(side)
                .face(support)
                .is_some_and(|f| f.uses().any(|u| u.edge().id() == edge))
        };
        let stated = || self.0.iter().filter(|r| r.side != side && r.own == face);
        let Some(support) = stated().map(|r| r.support).find(|s| bounds(*s)) else {
            return Vec::new();
        };
        stated().filter(|r| r.support == support).copied().collect()
    }
}

/// The refusal of `fact`.
pub(crate) const fn false_fact(fact: Fact) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::FalseFact { fact })
}

/// The error of stage 2's edge-face test for edge `e` of `side` (curve `curve`) against face
/// `f` of the other side.
pub(crate) fn of_edge_face(
    x: SurfaceError,
    side: Side,
    e: EdgeId,
    curve: &Curve,
    f: FaceId,
) -> BooleanError {
    match (x, curve) {
        // The NURBS one named: the edge when its curve is, else the face.
        (SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. }, Curve::Nurbs(_)) => {
            BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                operand: side.operand(),
                at: scx_brep::Entity::Edge(e),
                site: crate::error::NurbsSite::EdgeSurface,
            })
        }
        (x, _) => BooleanError::of_surface(
            x,
            side.other().operand(),
            f,
            crate::error::NurbsSite::EdgeSurface,
        ),
    }
}

/// Whether edge `e` of `side` lies on the surface of face `f` of the other side, by the
/// edge-face test's own reading: within the coincidence of the edge and the face, the
/// bound first and then the roots. An edge with no curve lies on no surface.
fn lies_on(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(ed), Some(fc)) = (ops.of(side).edge(e), ops.of(side.other()).face(f)) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(false);
    };
    let Some(uv_box) = fc.uv_box() else {
        return Err(BooleanError::Defect(crate::error::BooleanDefect::NoUvBox {
            operand: side.other().operand(),
            face: f,
        }));
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), fc.accuracy());
    // A procedural face is read through its net, the reach widened by its bound (BO32).
    let (surface, gap) = read_as(fc.surface(), &uv_box, ops.a.resolution().zone().mm());
    let res = Resolution::new(Length::from_mm(reach + gap)).unwrap_or_else(|| ops.a.resolution());
    let on = curve_on_surface(curve, interval, &surface, &uv_box, res, budget, stop)
        .map_err(|x| of_edge_face(x, side, e, curve, f))?;
    Ok(!matches!(on, OnSurface::Leaves(_)))
}

impl scx_brep::Located for Fact {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::FaceOnFace { a, b } => [a.loci(), b.loci()].concat(),
            Self::EdgeOnFace { edge, face, .. } => [edge.loci(), face.loci()].concat(),
            Self::TangentAlong {
                edge, own, face, ..
            }
            | Self::CrossesAlong {
                edge, own, face, ..
            } => [edge.loci(), own.loci(), face.loci()].concat(),
            Self::SameEdge { a, b } => [a.loci(), b.loci()].concat(),
        }
    }
}
