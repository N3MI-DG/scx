// Written for solidcorex. Apache-2.0.
//! Faces of the two operands that are one face (row PF4180): stage 4 reads a pair through
//! them.
//!
//! A face `g` of `a` and a face `h` of `b` are one face when their surfaces are one surface on
//! one uv within the pair's coincidence ([`uv_twin_gap`]: one record, or one path sweep under
//! two placements, as a body mirrored and mirrored back gives) and their boundaries are the
//! same curves in that uv: their uv boxes are equal and their loops hold the same uses (the
//! same pcurve over the same interval, run the same way), in any order. The two then hold the
//! same points within the coincidence.
//!
//! A pair `(f, h)` with `h` one face with `g`, and `g` not `f`, is the pair `(f, g)` of `a`'s
//! own faces carried within the coincidence: two faces of a body that passes its check meet
//! only along the edges and vertices they share, which stage 2 holds (its spans and
//! contacts), as for the operand's own faces (`Inherited`, research 101). Stage 4 has
//! nothing more to find there, so the pair is not read; likewise with the operands' roles
//! swapped. The pair `(g, h)` itself is read as before: the closed forms find the two one
//! surface ([`scx_ssi::analytic`]'s twin walls).
//!
//! Without this the general intersector reads every such pair: two copies of the
//! double-helical gear's 722 faces have thousands, each a tangent valley along a shared edge
//! of the tooth's spline flanks (0.02 to 2 s a pair).

use std::collections::BTreeMap;

use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_surface::uv_twin_gap;

use crate::geom::Operands;

/// The faces of `a` and `b` that are one face (module docs), each way.
#[derive(Debug, Default)]
pub(crate) struct TwinFaces {
    of_a: BTreeMap<FaceId, FaceId>,
    of_b: BTreeMap<FaceId, FaceId>,
}

impl TwinFaces {
    /// The twins among `pairs` (stage 1's face pairs: one face's twin has a box meeting it).
    // perf: a uv box and loop count comparison per pair; the uses and the surfaces only where
    // those agree.
    pub(crate) fn of(ops: Operands<'_>, pairs: &[(FaceId, FaceId)]) -> Self {
        let mut out = Self::default();
        for &(fa, fb) in pairs {
            if let (Some(g), Some(h)) = (ops.a.face(fa), ops.b.face(fb))
                && one_face(ops, g, h)
            {
                out.of_a.insert(fa, fb);
                out.of_b.insert(fb, fa);
            }
        }
        out
    }

    /// Whether the pair `(fa, fb)` stands for a pair of one operand's own two faces: one of
    /// them is one face with a face of the other operand that is not the other of the pair.
    pub(crate) fn stand_in(&self, fa: FaceId, fb: FaceId) -> bool {
        self.of_a.get(&fa).is_some_and(|&h| h != fb) || self.of_b.get(&fb).is_some_and(|&g| g != fa)
    }
}

/// Whether `g` of `a` and `h` of `b` are one face (module docs).
fn one_face(ops: Operands<'_>, g: Face<'_>, h: Face<'_>) -> bool {
    if g.uv_box().is_none() || g.uv_box() != h.uv_box() || g.loops().len() != h.loops().len() {
        return false;
    }
    let mut left: Vec<_> = h.uses().collect();
    for u in g.uses() {
        let Some(i) = left
            .iter()
            .position(|w| w.sense() == u.sense() && w.geom() == u.geom())
        else {
            return false;
        };
        left.swap_remove(i);
    }
    if !left.is_empty() {
        return false;
    }
    let reach = ops.coincidence(g.accuracy(), h.accuracy());
    uv_twin_gap(g.surface(), h.surface(), || g.bounding_box()).is_some_and(|gap| gap <= reach)
}

/// Whether `a` and `b` are one body: every face of each is one face (module docs) with a
/// face of the other, the two with material on the same sides, and neither has a wire or a
/// lone vertex. Their boundaries are then one point set within the coincidence, bounding
/// the same material, so `b` is `a` as a Boolean reads it: a copy of `a` moved over itself
/// (row PF4180: a double helical gear mirrored across its middle). Faces are matched by their
/// uv box and loop and use counts first; a body with another count of any entity is not
/// compared.
// perf: the entity counts; only where they agree, a uv box key per face and a face
// comparison per candidate.
pub(crate) fn congruent(ops: Operands<'_>) -> bool {
    let (a, b) = (ops.a, ops.b);
    let counts = |x: &Brep| {
        (
            x.faces().len(),
            x.edges().len(),
            x.vertices().count(),
            x.shells().len(),
            x.regions().count(),
        )
    };
    if counts(a) != counts(b) || [a, b].iter().any(|x| has_loose(x)) {
        return false;
    }
    let key = |f: Face<'_>| {
        f.uv_box().map(|u| {
            let (lo, hi) = (u.min(), u.max());
            (
                [lo.x, lo.y, hi.x, hi.y].map(f64::to_bits),
                f.loops().len(),
                f.uses().count(),
            )
        })
    };
    let mut open: BTreeMap<_, Vec<Face<'_>>> = BTreeMap::new();
    for h in b.faces() {
        let Some(k) = key(h) else { return false };
        open.entry(k).or_default().push(h);
    }
    for g in a.faces() {
        let Some(left) = key(g).and_then(|k| open.get_mut(&k)) else {
            return false;
        };
        let Some(i) = left
            .iter()
            .position(|&h| same_material(g, h) && one_face(ops, g, h))
        else {
            return false;
        };
        left.swap_remove(i);
    }
    true
}

/// Whether `body` has a wire edge or a lone vertex.
fn has_loose(body: &Brep) -> bool {
    body.shells()
        .any(|s| s.wires().len() > 0 || s.lone_vertices().len() > 0)
}

/// Whether `g` and `h` have material on the same sides.
fn same_material(g: Face<'_>, h: Face<'_>) -> bool {
    [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .all(|s| g.shell(s).region().is_solid() == h.shell(s).region().is_solid())
}
