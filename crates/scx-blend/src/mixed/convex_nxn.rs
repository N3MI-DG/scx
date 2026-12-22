// Written for solidcorex. Apache-2.0.
//! The convex N x N corner of three blends (row `PF2442`): three blends of one convexity at a
//! vertex `V` with every edge there blended, a chord or a chamfer among ball rounds, each
//! along a line between planes ([`CornerRoute::ConvexNxN`](crate::corner::CornerRoute::ConvexNxN)).
//! The pin names a corner of one convexity, convex or concave, `FilletCornerKind::ConvexNByN`;
//! with a chord among the rounds no ball takes it (`classify_ball` finds none) and nothing
//! sets it back, so it is the pin's blending corner
//! (`fillet_corner::topology::make_convex_nxn_corner_topology`) and its default patch
//! (`FilletCorner::create_corner_patch_default_with`).
//!
//! **The topology (the pin's).** Each two blends share a face, and their rails on it cross
//! (the pin's `RailXRail` vertex): three points, each a closed-form crossing of two lines in a
//! plane ([`super::concave_nxn::crossing`]). Each blend is trimmed to its two crossings and
//! ends on its cross-section rib between them (the pin's `CrossSection` edge): on a cylinder
//! round the image of the straight line between the rib's ends on its rational Bezier patch
//! (as the 3x2 corner's ribs, [`super::three_two`]), on a chamfer's or a chord's plane the
//! straight line.
//!
//! **The face.** The pin's three-sided Coons patch: the degenerate vertex is the crossing
//! whose two ribs are most nearly of one length (the pin's choice for a three-edge corner of
//! this kind; a tie goes to the first in the corner's order, which may differ from the
//! pin's), the patch's point side there, the opposite rib its `v = 0` side and the other two
//! its `u` sides. Its fill is [`super::concave_nxn::pin_fill`] (`corner_blend_4`'s Coons
//! patch of the pin's tangent fields) refined to the sides' tangent planes as the pin's
//! WR-547 ([`super::tangent_sides`]), as the 3x2 corner's. The patch meets the blends
//! tangent only to the fields' fit, so its ribs are Sampled ([`Owed::MixedCorner`]).
//!
//! **Against the setback fill.** Before this row the corner went to the setback vertex blend
//! (a chord among rounds, `SetbackWhy::Section`), which sets each blend back from `V` by its
//! default setback and fills the larger hole. On the L-step's inner corner (two rounds 0.5
//! and a chamfer 0.3 meeting square) that fill added 0.0593 mm^3 more than the pin, more
//! than any surface through the three crossings can add above the union of the three blends
//! run on to the walls (0.0355 at most, to the plane through the crossings); the pin's patch
//! adds 0.0047 above that union (docs/88 blend-rails-11 slice 1).

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Neighbour, PatchError, PatchSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::ExactRound;
use scx_surface::certificate::SpanBound;
use scx_surface::{Surface, pcurve_of};

use super::algebra::{self, Crv, MixedStep};
use super::concave_nxn::{FIELD_PIECES, FieldFit, FillBlend, crossing, pin_fill};
use super::flat_gap::hull_gap;
use super::round::{round_patch, to_curve, u_of};
use super::tangent_sides::tangent_to_sides;
use super::three_two::{oriented, rib_on_patch};
use super::{MixedError, Solved, run_faces, trim_to};
use crate::corner::{
    At, BlendOptions, CornerError, CornerEvent, CornerFace, CornerRoute, EdgeSetback, SetbackError,
    SetbackWhy, SidesFrom, bend_of, classify, closed_setbacks, crossing_stations, ends_at, face_at,
    line_away, rail_lines, setbacks, span_room, unasked_least,
};
use crate::fill::{CornerFill, FillError};
use crate::law_hole::{hole_fill, point_spring};
use crate::plan::Bend;
use crate::setback::{
    HoleError, HoleSection, SectionForm, SetbackHole, SpringForm, loop_of, loop_order, section,
};
use crate::{BlendAsk, BlendFace, Corner, FaceEnd, Plan, Rib};

/// The step of the convex N x N corner that refuses ([`MixedError::ConvexNxN`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConvexNxNStep {
    /// The plan has no corner of three blended edges and no other at the vertex.
    NotThree {
        /// The vertex.
        vertex: VertexId,
    },
    /// A pair of the blends shares no single face, or a blend's face ends at the vertex are
    /// not one each.
    Faces,
    /// Two blends' rails do not cross on their shared face inside both runs.
    Crossing {
        /// The face.
        face: FaceId,
    },
    /// A blend is neither a cylinder round nor a plane chord or chamfer.
    Section {
        /// The blend's edge.
        edge: EdgeId,
    },
    /// Two of the corner's points coincide.
    NoRoom,
    /// The patch's algebra refuses.
    Patch {
        /// The algebra's step.
        step: MixedStep,
    },
}

impl ConvexNxNStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThree { .. } => "convex_nxn_not_three",
            Self::Faces => "convex_nxn_faces",
            Self::Crossing { .. } => "convex_nxn_crossing",
            Self::Section { .. } => "convex_nxn_section",
            Self::NoRoom => "convex_nxn_no_room",
            Self::Patch { .. } => "convex_nxn_patch",
        }
    }
}

const fn refuse(step: ConvexNxNStep) -> CornerError {
    CornerError::Mixed(MixedError::ConvexNxN { step })
}

const fn patch(step: MixedStep) -> CornerError {
    refuse(ConvexNxNStep::Patch { step })
}

/// Solves the convex N x N corner at `v` (module docs).
///
/// Work: three crossings of two lines; three ribs, each a cylinder's rational Bezier patch and
/// one line image or a line; one Coons patch of three tangent fields fitted in four Hermite
/// pieces each and its refinement to the sides' tangent planes; six rail trims; three ribs'
/// pcurves on their blends and on the patch.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ConvexNxN`] naming the step, or a round's patch
/// refused; [`CornerError::Faces`] where the blends' face ends are not the corner's three;
/// [`CornerError::Trim`] where a rail does not reach its new end; [`CornerError::Pcurve`] for
/// a pcurve.
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    tolerance: Length,
    res: Resolution,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let not_three = refuse(ConvexNxNStep::NotThree { vertex: v });
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == v)
        .ok_or(not_three)?;
    let (&[e0, e1, e2], []) = (c.blended(), c.others()) else {
        return Err(not_three);
    };
    let edges = [e0, e1, e2];
    let vp = body.vertex(v).ok_or(not_three)?.point();
    let faces = [
        run_faces(plan, e0).map_err(CornerError::Mixed)?,
        run_faces(plan, e1).map_err(CornerError::Mixed)?,
        run_faces(plan, e2).map_err(CornerError::Mixed)?,
    ];

    // each blend's face end at the corner
    let at = ends_at(all, v);
    let mut found: [Option<At>; 3] = [None; 3];
    for &x in &at {
        let edge = face_at(all, x)?.edge;
        if let Some(k) = edges.iter().position(|&e| e == edge)
            && let Some(slot) = found.get_mut(k)
        {
            if slot.is_some() {
                return Err(CornerError::Faces);
            }
            *slot = Some(x);
        }
    }
    let ([Some(x0), Some(x1), Some(x2)], 3) = (found, at.len()) else {
        return Err(CornerError::Faces);
    };
    let xs = [x0, x1, x2];
    let x_of = |i: usize| xs.get(i).copied().ok_or(CornerError::Faces);
    let edge_of = |i: usize| edges.get(i).copied().ok_or(CornerError::Faces);
    let rail = |all: &mut [Vec<BlendFace>], i: usize, f: FaceId| {
        face_at(all, x_of(i)?)?
            .rails
            .iter()
            .find(|r| r.face == f)
            .map(|r| (r.curve.clone(), r.over))
            .ok_or(CornerError::Faces)
    };
    // each pair's one shared face
    let shared = |i: usize, j: usize| {
        let (Some(fi), Some(fj)) = (faces.get(i), faces.get(j)) else {
            return Err(CornerError::Faces);
        };
        let common: Vec<FaceId> = fi.iter().copied().filter(|f| fj.contains(f)).collect();
        match common.as_slice() {
            &[f] => Ok(f),
            _ => Err(refuse(ConvexNxNStep::Faces)),
        }
    };
    // the crossing of blends i and j on their shared face (the pin's RailXRail vertex)
    let meet = |all: &mut [Vec<BlendFace>], i: usize, j: usize| {
        let f = shared(i, j)?;
        let (ri, rj) = (rail(all, i, f)?, rail(all, j, f)?);
        crossing(&ri, &rj, vp, tol)
            .map(|p| (f, p))
            .ok_or_else(|| refuse(ConvexNxNStep::Crossing { face: f }))
    };
    // the corner's vertices in its order: vertex m between blends m - 1 and m
    let pairs = [(2, 0), (0, 1), (1, 2)];
    let mut points = [(faces[0][0], vp); 3];
    for (slot, &(i, j)) in points.iter_mut().zip(&pairs) {
        *slot = meet(all, i, j)?;
    }
    for (i, (_, p)) in points.iter().enumerate() {
        if points
            .iter()
            .skip(i + 1)
            .any(|(_, q)| p.distance(*q) <= tol)
        {
            return Err(refuse(ConvexNxNStep::NoRoom));
        }
    }

    // the degenerate vertex: the one whose two ribs are most nearly of one length, the first
    // on a tie (the pin's `create_corner_patch_default_with`, three edges): vertex m's ribs run
    // to vertices m - 1 and m + 1
    let p_of = |m: usize| points.get(m % 3).map(|x| x.1).ok_or(CornerError::Faces);
    let mut d = 0;
    let mut least = f64::INFINITY;
    for m in 0..3 {
        let here = p_of(m)?;
        let diff = (here.distance(p_of(m + 2)?) - here.distance(p_of(m + 1)?)).abs();
        if diff < least {
            least = diff;
            d = m;
        }
    }
    // D between blends a and b; o the opposite blend, from P (shared with a) to Q (with b)
    let (a, b) = pairs.get(d).copied().ok_or(CornerError::Faces)?;
    let o = 3 - a - b;
    let pt = |i: usize, j: usize| -> Result<(FaceId, Point3), CornerError> {
        let m = pairs
            .iter()
            .position(|&(x, y)| (x == i && y == j) || (x == j && y == i))
            .ok_or(CornerError::Faces)?;
        points.get(m).copied().ok_or(CornerError::Faces)
    };
    let (dd, pp, qq) = (pt(a, b)?, pt(o, a)?, pt(o, b)?);

    // each rib from its first end to its second: a cylinder round's line image on its patch, a
    // chord's or a chamfer's line
    let rib = |all: &mut [Vec<BlendFace>], i: usize, from: Point3, to: Point3| {
        let e = edge_of(i)?;
        let f = face_at(all, x_of(i)?)?;
        let c = match &f.exact {
            Some(ExactRound::Plane(_)) => Crv {
                brk: vec![0.0, 1.0],
                seg: vec![vec![algebra::point(from, 1.0), algebra::point(to, 1.0)]],
            },
            Some(ExactRound::Cylinder(_)) => {
                let srf = round_patch(plan, e, from, to).map_err(CornerError::Mixed)?;
                let u = |p: Point3| u_of(plan, e, &srf, p).map_err(CornerError::Mixed);
                let (u0, u1) = (u(from)?, u(to)?);
                let mut run = 0.0_f64;
                for r in &f.rails {
                    run = run.max(
                        (u(r.curve.point(r.over.max()))? - u(r.curve.point(r.over.min()))?).abs(),
                    );
                }
                rib_on_patch(&srf, [u0, u1], run, e)?
            }
            _ => return Err(refuse(ConvexNxNStep::Section { edge: e })),
        };
        let c =
            oriented(Some(c), from).ok_or_else(|| refuse(ConvexNxNStep::Section { edge: e }))?;
        Ok::<_, CornerError>((c, f.surface.clone()))
    };
    let (side_o, surf_o) = rib(all, o, pp.1, qq.1)?;
    let (side_a, surf_a) = rib(all, a, pp.1, dd.1)?;
    let (side_b, surf_b) = rib(all, b, qq.1, dd.1)?;
    let side_d = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(dd.1, 1.0), algebra::point(dd.1, 1.0)]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(refuse(ConvexNxNStep::NoRoom))?;
    let as_curve = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(CornerError::Mixed)?,
        )))
    };
    let (curve_o, curve_a, curve_b) = (as_curve(&side_o)?, as_curve(&side_a)?, as_curve(&side_b)?);
    let on_blend = |c: &Curve, s: &Surface| pcurve_of(c, s, unit, res).map_err(CornerError::Pcurve);
    let (pc_o, pc_a, pc_b) = (
        on_blend(&curve_o, &surf_o)?,
        on_blend(&curve_a, &surf_a)?,
        on_blend(&curve_b, &surf_b)?,
    );
    // the sides: o's rib P to Q (v = 0), the point D (v = 1), a's rib P to D (u = 0), b's rib Q
    // to D (u = 1)
    let on = [
        Some((Arc::new(surf_o.clone()), pc_o.clone())),
        None,
        Some((Arc::new(surf_a.clone()), pc_a.clone())),
        Some((Arc::new(surf_b.clone()), pc_b.clone())),
    ];
    let srf = pin_fill(
        [&side_o, &side_d, &side_a, &side_b],
        on.clone(),
        FieldFit::Even(FIELD_PIECES),
        FillBlend::Homogeneous,
    )
    .map_err(patch)?;
    // refined and its side rows projected into the sides' tangent planes, as the pin's WR-547
    let face = Surface::Nurbs(Arc::new(tangent_to_sides(&srf, &on).map_err(patch)?));
    // tangent to the blends only to the fields' fit: the ribs are Sampled
    let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
    let fitted = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let iso = |s: [f64; 2], e: [f64; 2]| -> Result<Curve2, CornerError> {
        Line2::new(Point2::new(s[0], s[1]), Vec2::new(e[0] - s[0], e[1] - s[1]))
            .map(Curve2::Line)
            .map_err(|_| refuse(ConvexNxNStep::NoRoom))
    };

    // each blend trimmed to its two crossings and ended on its rib
    let ends = |i: usize| -> [(FaceId, Point3); 2] {
        if i == o {
            [pp, qq]
        } else if i == a {
            [pp, dd]
        } else {
            [qq, dd]
        }
    };
    let mut ribs = Vec::with_capacity(3);
    for (slot, (i, curve, pc, uv)) in [
        (o, curve_o, pc_o, iso([0.0, 0.0], [1.0, 0.0])?),
        (a, curve_a, pc_a, iso([0.0, 0.0], [0.0, 1.0])?),
        (b, curve_b, pc_b, iso([1.0, 0.0], [1.0, 1.0])?),
    ]
    .into_iter()
    .enumerate()
    {
        let x = x_of(i)?;
        let f = face_at(all, x)?;
        let (s, edge) = (f.surface.clone(), f.edge);
        for r in &mut f.rails {
            let p = ends(i)
                .into_iter()
                .find(|(face, _)| *face == r.face)
                .map(|(_, p)| p)
                .ok_or(CornerError::Faces)?;
            trim_to(body, &s, r, x.2, p, res, tol, edge)?;
        }
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend: pc,
                    on_face: None,
                    sampled: Some(fitted.clone()),
                    grown: None,
                    stands: None,
                    standoff: None,
                    corner: None,
                },
            };
        }
        ribs.push((slot, uv));
    }
    Ok(Solved {
        faces: vec![CornerFace {
            vertex: v,
            surface: face,
            ribs,
            like: x_of(o)?,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: true,
        }],
        points: vec![(dd.1, vec![dd.0]), (pp.1, vec![pp.0]), (qq.1, vec![qq.0])],
    })
}

impl scx_brep::Located for ConvexNxNStep {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotThree { vertex } => vertex.loci(),
            Self::Crossing { face } => face.loci(),
            Self::Section { edge } => edge.loci(),
            Self::Faces | Self::NoRoom | Self::Patch { .. } => Vec::new(),
        }
    }
}

/// Whether the convex N x N corner `corner` takes the pin's n-sided patch: more than four
/// sides. The pin's default corner patch (`create_corner_patch_default_with`, then
/// `BSplineSurface::create_corner_blend`) is three-sided for three edges ([`corner`]), a
/// Coons patch for four and `corner_blend_n`'s n-sided patch for more ([`fill`]).
pub(crate) fn n_sided(corner: &Corner) -> bool {
    corner.blended().len() > 4
}

/// The hole of the convex N x N corner `corner` of more than four ball rounds between planes
/// (row `PF5933`, [`crate::corner::mixed_convex_nxn`]), as the pin's regular topology makes it
/// (`make_convex_nxn_corner_topology` without a setback): on each face the rails of the two
/// rounds beside it cross (its `RailXRail` vertex), and each round ends on its cross-section
/// rib between its two crossings. Where both crossings of every round lie at one distance
/// along its edge, that rib is the round's section there, the arc of its ball, and the corner
/// is the setback hole of every round set back to its least ([`crate::corner::setbacks`]),
/// each spring a point ([`SpringForm::Point`]): the hole the fill machinery of the vertex
/// blend (row `BL14d`) takes. The pin's rib between crossings at different distances (drafted
/// faces) is no section; that hole is refused ([`HoleError::RibOffSection`]).
///
/// Work: the corner's closed-form setbacks; one arc per round.
///
/// # Errors
///
/// [`HoleError::Setback`] as [`crate::corner::setbacks`]; [`HoleError::NoLoop`] where the
/// faces close in no one loop; [`HoleError::RibOffSection`] as above;
/// [`HoleError::NoCentre`] for a section with no ball.
pub(crate) fn hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    let bad_loop = HoleError::NoLoop { vertex: v };
    let tol = body.resolution().approx().mm();
    let at = body.vertex(v).ok_or(bad_loop)?.point();
    let mut sets: Vec<(EdgeSetback, Vec3)> = Vec::with_capacity(corner.blended().len());
    for s in closed_setbacks(body, plan, asks, corner, opts)? {
        let (a, _) = line_away(body, s.edge, v).ok_or(HoleError::NoCentre { edge: s.edge })?;
        // each rail is a line along the edge: its end at the least, where it meets the rail
        // beside it on one of its faces
        let back = a * (s.chosen.mm() - s.least.mm());
        let [p, q] = s.section;
        sets.push((
            EdgeSetback {
                chosen: s.least,
                section: [p - back, q - back],
                ..s
            },
            a,
        ));
    }
    let plain: Vec<EdgeSetback> = sets.iter().map(|x| x.0).collect();
    let order = loop_order(v, &plain)?;
    let end_on = |s: &EdgeSetback, f: FaceId| {
        s.faces
            .iter()
            .zip(s.section)
            .find_map(|(x, p)| (*x == f).then_some(p))
            .ok_or(bad_loop)
    };
    let n = order.len();
    let mut out = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(n),
        sections: Vec::with_capacity(n),
        springs: Vec::with_capacity(n),
    };
    for k in 0..n {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let (si, ai) = *sets.get(i).ok_or(bad_loop)?;
        let (sj, _) = *sets.get(j).ok_or(bad_loop)?;
        let (p_prev, p) = (end_on(&si, prev_face)?, end_on(&sj, next_face)?);
        let mine = end_on(&si, next_face)?;
        // both rounds' rails end at their crossing on the face: the pin's RailXRail vertex
        if mine.distance(p) > tol || mine.distance(p).is_nan() {
            return Err(HoleError::RibOffSection { edge: si.edge });
        }
        let foot = at + ai * si.chosen.mm();
        out.sections.push(section(
            si.edge,
            ai,
            foot,
            [p_prev, mine],
            [prev_face, next_face],
        )?);
        out.springs
            .push(point_spring(next_face, [si.edge, sj.edge], mine)?);
        out.setbacks.push(si);
    }
    Ok(out)
}

/// How the convex N x N corner of more than four rounds ends its rounds, chosen once for the
/// whole corner from its rails' crossings before anything is built (rows `PF5933`, `PF5994`;
/// t2 1221zzRT).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ends {
    /// Every round's two crossings lie at one station along its edge, the corner not the
    /// crossing class: each round ends at them, on its section ([`hole`], row `PF5933`).
    AtCrossings,
    /// The crossing of two continuing convex ridges ([`crossing_class`]), its rounds' crossings
    /// apart or not: every round is set back past both its crossings ([`crossing_hole`], row
    /// `PF5994`). Two ridges crossing square have every round's two crossings at one station;
    /// ended there, the patch is 0.06 to 0.10 rad off its rounds (`two_rotated_boxes` at r 1).
    PastCrossings,
}

/// The corner's [`Ends`]: on each round the stations of its two crossings, from the vertex's
/// foot on its line ([`crate::corner::crossing_stations`], the foot its sections stand on, row
/// `PF5999`), compared at the body's accuracy, the hole's coincidence. Every round's two
/// within it: [`Ends::AtCrossings`]. One round's resolved apart: [`HoleError::RibOffSection`]
/// (the drafted corners of row `PF6121` are not this route's). The crossing class is
/// [`Ends::PastCrossings`] either way. Work: two 2 x 2 solves a round.
///
/// # Errors
///
/// [`HoleError::Setback`] where a crossing has no closed form; [`HoleError::Unresolved`]
/// where a station is not finite; [`HoleError::RibOffSection`] as above.
fn ends(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Result<Ends, HoleError> {
    let v = corner.vertex();
    let tol = body.resolution().approx().mm();
    let mut apart = None;
    for &e in corner.blended() {
        let (_, [s0, s1]) = crossing_stations(body, plan, asks, corner, e)?;
        if !(s0.is_finite() && s1.is_finite()) {
            return Err(HoleError::Unresolved { vertex: v });
        }
        if (s0 - s1).abs() > tol && apart.is_none() {
            apart = Some(e);
        }
    }
    if crossing_class(body, plan, corner) {
        return Ok(Ends::PastCrossings);
    }
    match apart {
        None => Ok(Ends::AtCrossings),
        Some(edge) => Err(HoleError::RibOffSection { edge }),
    }
}

/// Whether `corner` (already the convex N x N corner of more than four ball rounds along
/// lines between planes, no face's corner concave: [`crate::corner::mixed_convex_nxn`]) is
/// the crossing of two continuing convex ridges (row `PF5994`): eight rounds, in the faces'
/// loop about the vertex convex and concave in turn, each convex round's edge running on
/// straight through the vertex as the convex round opposite it (the two ridges' halves),
/// the four concave rounds along the edges where the ridges' faces meet. Work: the loop and
/// four dot products.
fn crossing_class(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let v = corner.vertex();
    let blended = corner.blended();
    if blended.len() != 8 {
        return false;
    }
    let mut faces = Vec::with_capacity(blended.len());
    for &e in blended {
        let Some(edge) = body.edge(e) else {
            return false;
        };
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[a, b] = fins.as_slice() else {
            return false;
        };
        faces.push([a, b]);
    }
    let Ok(order) = loop_of(v, &faces) else {
        return false;
    };
    let edge_at = |k: usize| order.get(k % 8).and_then(|&(i, _)| blended.get(i).copied());
    let mut dirs = Vec::with_capacity(8);
    let mut convex = Vec::with_capacity(8);
    for k in 0..8 {
        let Some(e) = edge_at(k) else {
            return false;
        };
        let (Some((a, _)), Some(bend)) = (line_away(body, e, v), bend_of(plan, e)) else {
            return false;
        };
        dirs.push(a);
        convex.push(bend == Bend::Convex);
    }
    let first = convex.first().copied().unwrap_or(false);
    convex
        .iter()
        .enumerate()
        .all(|(k, &c)| c == (first == (k % 2 == 0)))
        && (0..8).filter(|k| convex.get(*k) == Some(&true)).all(|k| {
            match (dirs.get(k), dirs.get((k + 4) % 8)) {
                (Some(&a), Some(&b)) => (a + b).length() <= PARALLEL_ANGLE_RAD,
                _ => false,
            }
        })
}

/// Whether `corner` is set back by this route, past its rails' crossings: the crossing class
/// ([`crossing_class`]) where the corner is routed here, or will be once its faces, planes
/// written as NURBS surfaces, are put on their planes ([`crate::flat::flattens`]). So a
/// setback asked there is one this corner takes ([`crate::corner::mixed_setback`], row
/// `PF5803`). Work: the corner's route and its class.
pub(crate) fn sets_back(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let here = match classify(body, plan, asks, corner, opts) {
        CornerRoute::ConvexNxN => n_sided(corner),
        CornerRoute::ViaSetback {
            event: CornerEvent::Mixed,
            why: SetbackWhy::NotPlanar,
            ..
        } => true,
        _ => false,
    };
    here && crossing_class(body, plan, corner)
}

/// The hole of the crossing class (row `PF5994`, [`Ends::PastCrossings`]): the setback hole
/// ([`crate::setback::setback_hole`]), every round set back to its default or the setback
/// asked, past both its crossings (its least is the farther, [`setbacks`]), its section the
/// arc of its ball about the centre found from the vertex's foot on its line (row `PF5999`),
/// and on each face the parabola spring between the two rails' ends, its reaches to the
/// rails' crossing positive ([`crate::setback::spring`], [`HoleError::Pinched`] else). Then
/// checked as a whole, as the hole's own rules do not: each edge's two final end claims
/// together ([`end_claims`]); each spring on its face's side of both edges at the vertex
/// ([`HoleError::SpringSide`]); each clear of the face's other edges and their rounds' rails,
/// and of the other set-back corners' springs on its face ([`HoleError::SpringClearance`]).
///
/// Work: the setback hole; per face its edges and the springs of the set-back corners at its
/// other vertices, a unit each and one for each corner of the plan looked through.
///
/// # Errors
///
/// [`FillError::Hole`] with [`crate::setback::setback_hole`]'s, with [`HoleError::Setback`]
/// ([`crate::corner::SetbackError::TooLong`]) where the claims at an edge's ends overlap, and
/// with [`HoleError::SpringSide`] or [`HoleError::SpringClearance`]; [`FillError::Patch`]
/// where `stop` is set or the budget runs out.
fn crossing_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackHole, FillError> {
    let v = corner.vertex();
    let hole = match crate::setback::setback_hole(body, plan, asks, corner, opts) {
        Err(HoleError::Setback(SetbackError::TooLong { edge, largest }))
            if opts.asked(edge, v).is_some() =>
        {
            let largest = asked_room(body, plan, asks, opts, v, edge, largest, budget, stop)?;
            return Err(HoleError::Setback(SetbackError::TooLong { edge, largest }).into());
        }
        hole => hole?,
    };
    end_claims(body, plan, asks, opts, &hole, budget, stop)?;
    let at = body
        .vertex(v)
        .ok_or(HoleError::NoLoop { vertex: v })?
        .point();
    for spring in &hole.springs {
        let face = spring.faces[0];
        let SpringForm::Parabola { crossing: x } = spring.form else {
            return Err(HoleError::SpringSide { face }.into());
        };
        let (Some((a, _)), Some((b, _))) = (
            line_away(body, spring.from, v),
            line_away(body, spring.to, v),
        ) else {
            return Err(HoleError::SpringSide { face }.into());
        };
        let [p, q] = spring.ends;
        let tri = [p, x, q];
        if !tri.iter().all(|&y| inside_corner(at, a, b, y)) {
            return Err(HoleError::SpringSide { face }.into());
        }
        clear_on_face(
            body,
            plan,
            asks,
            opts,
            [spring.from, spring.to],
            face,
            tri,
            v,
            budget,
            stop,
        )?;
    }
    Ok(hole)
}

/// Whether `y` lies strictly inside the plane corner at `at` between the unit directions `a`
/// and `b` (less than a half turn apart): `y - at = s a + t b` (in their plane) with `s`, `t`
/// both positive.
fn inside_corner(at: Point3, a: Vec3, b: Vec3, y: Point3) -> bool {
    let d = y - at;
    let c = a.dot(b);
    let det = 1.0 - c * c;
    if det.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return false;
    }
    let s = (d.dot(a) - c * d.dot(b)) / det;
    let t = (d.dot(b) - c * d.dot(a)) / det;
    s > 0.0 && t > 0.0
}

/// Each round of `hole`'s setback at its vertex and the claim at its edge's far end held
/// together (t2 1221zzRT): [`crate::corner::room`] reserves the far corner's least only, where
/// a far corner that is set back too ([`far_setback`]) claims its own setback. Both must fit
/// on the edge short of its margin ([`crate::corner::span_room`]).
///
/// # Errors
///
/// [`HoleError::Setback`] with [`crate::corner::SetbackError::TooLong`] naming the edge and
/// the largest setback the far claim leaves, or [`far_setback`]'s; [`FillError::Patch`] where
/// `stop` is set or the budget runs out.
fn end_claims(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    hole: &SetbackHole,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FillError> {
    let v = hole.vertex;
    for s in &hole.setbacks {
        let Some(edge) = body.edge(s.edge) else {
            return Err(HoleError::NoCentre { edge: s.edge }.into());
        };
        let [a, b] = edge.ends();
        let far = if a == v { b } else { a };
        if far == v {
            continue;
        }
        let Some(c) = set_back_at(body, plan, asks, opts, far, budget, stop)? else {
            continue;
        };
        let theirs = setbacks(body, plan, asks, c, opts, budget, stop)
            .map_err(HoleError::Setback)?
            .into_iter()
            .find(|x| x.edge == s.edge)
            .ok_or(HoleError::NoCentre { edge: s.edge })?
            .chosen
            .mm();
        let span = span_room(body, s.edge).map_err(HoleError::Setback)?;
        let taken = s.chosen.mm() + theirs;
        if taken.is_nan() || span.is_nan() || taken > span {
            return Err(HoleError::Setback(SetbackError::TooLong {
                edge: s.edge,
                largest: Length::from_mm(span - theirs),
            })
            .into());
        }
    }
    Ok(())
}

/// The largest setback that may be asked along `e` at `v`: `largest`, what the far corner's
/// rails leave, less the quarter of the radius an unasked setback there keeps past them, so
/// that the size a refusal names is one both ends hold.
///
/// # Errors
///
/// [`set_back_at`]'s; [`HoleError::Setback`] where the far end has no closed form.
#[allow(clippy::too_many_arguments)]
fn asked_room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    v: VertexId,
    e: EdgeId,
    largest: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Length, FillError> {
    let Some([a, b]) = body.edge(e).map(scx_brep::Edge::ends) else {
        return Ok(largest);
    };
    let far = if a == v { b } else { a };
    if far == v || opts.asked(e, far).is_some() {
        return Ok(largest);
    }
    let Some(c) = set_back_at(body, plan, asks, opts, far, budget, stop)? else {
        return Ok(largest);
    };
    let theirs = unasked_least(body, plan, asks, c, e).map_err(HoleError::Setback)?;
    let span = span_room(body, e).map_err(HoleError::Setback)?;
    Ok(Length::from_mm(largest.mm().min(span - theirs)))
}

/// Charges `work` units of the checks' scans and polls `stop`.
///
/// # Errors
///
/// [`FillError::Patch`] with [`PatchError::Stopped`] or [`PatchError::Exhausted`].
fn step(work: usize, budget: &mut Budget, stop: &Stop) -> Result<(), FillError> {
    stop.check().map_err(|_| PatchError::Stopped)?;
    budget.charge(work as u64).map_err(PatchError::Exhausted)?;
    Ok(())
}

/// The corner of `plan` at `w` where it is set back: by a setback fill
/// ([`CornerRoute::ViaSetback`]) or by this route past the crossings
/// ([`Ends::PastCrossings`]); `None` for any other corner, or none. Work: a unit for each
/// corner of the plan.
///
/// # Errors
///
/// [`ends`]'s, where the corner there does not build either; [`FillError::Patch`] where
/// `stop` is set or the budget runs out.
fn set_back_at<'p>(
    body: &Brep,
    plan: &'p Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    w: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<&'p Corner>, FillError> {
    step(plan.corners().len(), budget, stop)?;
    let Some(c) = plan.corners().iter().find(|c| c.vertex() == w) else {
        return Ok(None);
    };
    let set_back = match classify(body, plan, asks, c, opts) {
        CornerRoute::ViaSetback { .. } => true,
        CornerRoute::ConvexNxN => n_sided(c) && ends(body, plan, asks, c)? == Ends::PastCrossings,
        _ => false,
    };
    Ok(set_back.then_some(c))
}

/// Spring triangle `tri` (its ends and its rails' crossing, which hold it) at vertex `v` on
/// plane `face`, between the rounds along `own`, clear of what else is on the face (t2
/// 1221zzRT): of each of the face's edges but `own` by more than its round's rail reach there
/// (zero for a sharp edge), and of the springs of the set-back corners ([`set_back_at`]) at
/// the face's other vertices. Each spring is held by the hull of all its controls, and a
/// contact is decided exactly ([`hull_gap`], t2 1221zzTZ); clear is by more than the body's
/// accuracy, under which the points themselves are not told apart.
///
/// # Errors
///
/// [`HoleError::SpringClearance`] naming the face, where it is not clear or that is not
/// decided; the other corners' own where their springs have no closed form;
/// [`FillError::Patch`] where `stop` is set or the budget runs out.
#[allow(clippy::too_many_arguments)]
fn clear_on_face(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    own: [EdgeId; 2],
    face: FaceId,
    tri: [Point3; 3],
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FillError> {
    let blocked = HoleError::SpringClearance { face };
    let f = body.face(face).ok_or(blocked)?;
    let Surface::Plane(plane) = f.surface() else {
        return Err(blocked.into());
    };
    let n = Vec3::from(plane.normal(Point2::new(0.0, 0.0)));
    let apart = body.resolution().approx().mm();
    let clear = |held: &[Point3], reach: f64| match hull_gap(&tri, held, n) {
        Some(gap) if gap > reach + apart => Ok(()),
        _ => Err(blocked),
    };
    let mut others: Vec<VertexId> = Vec::new();
    for u in f.uses() {
        step(1, budget, stop)?;
        let edge = u.edge();
        if own.contains(&edge.id()) {
            continue;
        }
        let [a, b] = edge.ends();
        let (Some(pa), Some(pb)) = (body.vertex(a), body.vertex(b)) else {
            return Err(blocked.into());
        };
        let (pa, pb) = (pa.point(), pb.point());
        if line_away(body, edge.id(), a).is_none() {
            return Err(blocked.into());
        }
        let reach = if crate::corner::planned_of(plan, edge.id()).is_some() {
            let mut most = 0.0_f64;
            for end in [a, b] {
                for (fc, [alpha, beta], _) in
                    rail_lines(body, plan, asks, edge.id(), end).map_err(HoleError::Setback)?
                {
                    if fc == face {
                        let len = (pb - pa).length();
                        most = most.max(alpha.abs()).max((alpha + beta * len).abs());
                    }
                }
            }
            most
        } else {
            0.0
        };
        clear(&[pa, pb], reach)?;
    }
    // a vertex off the two rounds, or at their far ends
    for u in f.uses() {
        for w in u.edge().ends() {
            step(others.len() + 1, budget, stop)?;
            if w != v && !others.contains(&w) {
                others.push(w);
            }
        }
    }
    for w in others {
        let Some(c) = set_back_at(body, plan, asks, opts, w, budget, stop)? else {
            continue;
        };
        // the springs are the same for a round of a Gn section (`smooth`)
        let theirs = crate::setback::hole(body, plan, asks, c, opts, true)?;
        for s in theirs.springs.iter().filter(|s| s.faces.contains(&face)) {
            let mut held = s.controls();
            step(held.len(), budget, stop)?;
            if s.weights()
                .is_some_and(|w| !w.iter().all(|&w| w.is_finite() && w > 0.0))
            {
                return Err(blocked.into());
            }
            // across a sharp edge each half lies on its own face
            if let (SpringForm::Crease { .. }, [from, to]) = (s.form, s.faces)
                && from != to
            {
                held = if from == face {
                    held.into_iter().take(3).collect()
                } else {
                    held.into_iter().skip(2).collect()
                };
            }
            clear(&held, 0.0)?;
        }
    }
    Ok(())
}

/// The convex N x N corner of more than four rounds filled: the pin's n-sided patch
/// ([`hole_fill`]) over the hole its [`Ends`] choose, once for the whole corner. At the
/// crossings, the rounds' sections there ([`hole`], row `PF5933`); past them, the crossing
/// class's setback hole ([`crossing_hole`], row `PF5994`): eight arcs and eight parabola
/// springs, sixteen sides, straight to the metered tangent fill (the setback fill's graph
/// route needs a certificate axis of one sign the mixed corner has not,
/// `planar_fill/certify.rs`). Each section is its arc as one rational quadratic span over
/// `[0, 1]`, exactly the circle's points, beside its round's cylinder read as a cone of slope
/// zero (the arc's centre, the circle's axis, the radius from the centre to the arc's start):
/// the patch is then made tangent to it along the whole arc (`on_curved`), where the cylinder
/// neighbour holds it along the axis only and leaves the outer joins 0.75 degrees off at r 3
/// (t2 1220zzLK); each spring beside its face's plane. The patch must be proved G1 along every
/// side, inner and outer; past the crossings also each side's edges within the resolution
/// of its curve, and the patch one-to-one over one axis ([`over_one_axis`]): regular, unfolded
/// and free of self-contact, which G1 alone does not show.
///
/// # Errors
///
/// [`FillError::Hole`] as [`ends`], [`hole`] and [`crossing_hole`]; [`FillError::Patch`] as
/// [`scx_make::n_sided_tangent`]; [`FillError::ConvexNxNNotG1`] where a side is not proved
/// tangent to its round, or the patch's faces to each other, within [`scx_make::G1_ANGLE`];
/// [`FillError::ConvexNxNNotOneToOne`] past the crossings where a side is not bounded within
/// the resolution or the patch is not proved one-to-one over its axis.
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    let past = ends(body, plan, asks, corner)? == Ends::PastCrossings;
    let hole = if past {
        crossing_hole(body, plan, asks, corner, opts, budget, stop)?
    } else {
        hole(body, plan, asks, corner, opts)?
    };
    let side = |s: &HoleSection| {
        let no_ball = || FillError::Hole(HoleError::NoCentre { edge: s.edge });
        let (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) = (s.form, &s.curve) else {
            return Err(FillError::Hole(HoleError::NotCircle { edge: s.edge }));
        };
        let [p, q] = s.ends;
        let one_span = crate::law_coons::arc_crv(centre, p, q)
            .ok()
            .and_then(|c| to_curve(&c).ok())
            .ok_or_else(no_ball)?;
        Ok((
            PatchSide::new(
                Curve::Nurbs(Arc::new(one_span)),
                Extent1d::new(0.0, 1.0).ok_or_else(no_ball)?,
            ),
            Neighbour::Cone {
                origin: centre,
                axis: circle.frame().z().as_vec(),
                radius: p.distance(centre),
                slope: 0.0,
            },
        ))
    };
    let (fill, g1) = hole_fill(body, hole, side, budget, stop)?;
    let vertex = corner.vertex();
    if !g1 {
        return Err(FillError::ConvexNxNNotG1 { vertex });
    }
    if past {
        let zone = body.resolution().zone().mm();
        let bounded = fill
            .sides
            .iter()
            .all(|b| matches!(b, SpanBound::Bounded(d) if d.mm() <= zone));
        if !bounded || !over_one_axis(body, &fill, budget, stop)? {
            return Err(FillError::ConvexNxNNotOneToOne { vertex });
        }
    }
    Ok(fill)
}

/// Whether `fill`'s patch is proved one-to-one over one axis `d`, the sum of the outward
/// normals of the hole's faces (row `PF5994`): every face's normal proved within a quarter
/// turn of `d` (or every one of `-d`; [`face_way`]), so each face is regular and none folds;
/// and the patch's boundary, seen along `d`, winding once about the vertex with every control
/// point of it (all weights positive) turning one way about it, so that each half side, held
/// by its control polygon, turns one way too (variation diminishing) and the boundary is
/// simple. The boundary read is the patch's own, its faces' outer rows of control points, not
/// the arcs and parabolas it was made to follow within the resolution (t2 1221zzTZ): what the
/// fit moved is counted. A patch whose faces each face one way along `d`, joined along inner
/// sides they share, maps to the plane square to `d` without a fold, once about its boundary:
/// it is one sheet over that plane, with no self-contact.
///
/// Work: one proved normal cone search per face; the boundary's control points, a unit each.
///
/// # Errors
///
/// [`face_way`]'s; [`FillError::Patch`] where `stop` is set or the budget runs out.
fn over_one_axis(
    body: &Brep,
    fill: &CornerFill,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, FillError> {
    let hole = &fill.hole;
    let mut d = Vec3::new(0.0, 0.0, 0.0);
    for s in &hole.springs {
        let Some(Surface::Plane(p)) = body.face(s.faces[0]).map(|f| f.surface().clone()) else {
            return Ok(false);
        };
        d += Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    }
    let Some(d) = d.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return Ok(false);
    };
    // every face of the patch within a quarter turn of d, all one way
    let mut way = None;
    for &f in &fill.faces {
        let Some(face) = fill.sheet.face(f) else {
            return Ok(false);
        };
        let Some(uv) = face.uv_box() else {
            return Ok(false);
        };
        let Some(here) = face_way(face.surface(), uv, d, budget, stop)? else {
            return Ok(false);
        };
        if way.is_some_and(|w| w != here) {
            return Ok(false);
        }
        way = Some(here);
    }
    // the boundary's control points seen along d, turning one way once about the vertex
    let v = hole.vertex;
    let zone = body.resolution().zone().mm();
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    // the patch's own boundary: each face's row at its least v, then its column at its
    // greatest u, the halves of two sides of the hole as the patch was made (`n_sided_tangent`)
    let mut points: Vec<Point3> = Vec::new();
    // each half's first control point's index in `points`
    let mut starts: Vec<usize> = Vec::with_capacity(2 * fill.faces.len());
    // where the half before ends
    let mut last: Option<Point3> = None;
    let mut first: Option<Point3> = None;
    for &f in &fill.faces {
        let Some(Surface::Nurbs(net)) = fill.sheet.face(f).map(scx_brep::Face::surface) else {
            return Ok(false);
        };
        let over = net.domain();
        for (axis, t) in [(ParamAxis::V, over.y_min()), (ParamAxis::U, over.x_max())] {
            let Ok(half) = net.iso(axis, t) else {
                return Ok(false);
            };
            step(half.points().len(), budget, stop)?;
            if half
                .weights()
                .is_some_and(|w| !w.iter().all(|&w| w.is_finite() && w > 0.0))
            {
                return Ok(false);
            }
            let (Some(&from), Some(&to)) = (half.points().first(), half.points().last()) else {
                return Ok(false);
            };
            let (from, to) = (Point3::from_array(from), Point3::from_array(to));
            if last.is_some_and(|p| p.distance(from) > zone) {
                return Ok(false);
            }
            first = first.or(Some(from));
            last = Some(to);
            starts.push(points.len());
            points.extend(
                half.points()
                    .iter()
                    .take(half.points().len().saturating_sub(1))
                    .map(|&x| Point3::from_array(x)),
            );
        }
    }
    if !matches!((first, last), (Some(a), Some(b)) if a.distance(b) <= zone) {
        return Ok(false);
    }
    let flat = |p: Point3| {
        let r = p - at;
        r - d * r.dot(d)
    };
    let mut turn = 0.0_f64;
    let mut sign = 0.0_f64;
    let n = points.len();
    let mut steps = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(&p), Some(&q)) = (points.get(k), points.get((k + 1) % n)) else {
            return Ok(false);
        };
        let (a, b) = (flat(p), flat(q));
        let step = scx_num::fmath::atan2(a.cross(b).dot(d), a.dot(b));
        if step.abs().partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
            || (sign != 0.0 && step.signum() != sign)
        {
            return Ok(false);
        }
        sign = step.signum();
        turn += step;
        steps.push(step);
    }
    // each half's polygon within less than a half turn, so a line through the vertex meets it
    // (and the side) at most once
    for (k, &from) in starts.iter().enumerate() {
        let to = starts.get(k + 1).copied().unwrap_or(n);
        let span: f64 = steps
            .get(from..to)
            .map_or(f64::INFINITY, |s| s.iter().sum());
        if span.abs().partial_cmp(&core::f64::consts::PI) != Some(core::cmp::Ordering::Less) {
            return Ok(false);
        }
    }
    // the steps sum to a whole number of turns, up to their rounding
    Ok((turn / core::f64::consts::TAU).round().abs() == 1.0)
}

/// Which way `surface` over `uv` faces about `d`: `Some(true)` where every normal is proved
/// within a quarter turn of `d`, `Some(false)` where every one is proved within one of `-d`,
/// `None` where neither is proved.
///
/// # Errors
///
/// [`FillError::Patch`] with [`PatchError::Stopped`] where `stop` is set, with
/// [`PatchError::Exhausted`] where the budget runs out, and with the certificate's
/// own error else.
fn face_way(
    surface: &Surface,
    uv: Extent2d,
    d: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, FillError> {
    surface
        .normal_side_over(uv, d, budget, stop)
        .map_err(|e| FillError::Patch(e.into()))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// A cone search that is stopped or runs out of budget says which, so a caller that
    /// cancelled, or can give more, is told (t2 1221zzTZ: both were a defect).
    #[test]
    fn a_stop_and_a_spent_budget_keep_their_kinds() {
        let plane = Surface::Plane(scx_surface::Plane::new(
            scx_num::frame::Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let d = Vec3::new(0.0, 0.0, 1.0);
        let stop = Stop::new();
        let e = face_way(&plane, uv, d, &mut Budget::new(0), &stop).unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted);
        stop.set();
        let e = face_way(&plane, uv, d, &mut Budget::unlimited(), &stop).unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled);
    }
}
