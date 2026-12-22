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
    SetbackWhy, SidesFrom, bend_of, classify, closed_setbacks, ends_at, face_at, line_away,
    rail_lines, setbacks, span_room, unasked_least,
};
use crate::fill::{CornerFill, FillError};
use crate::law_hole::{hole_fill, point_spring};
use crate::plan::Bend;
use crate::setback::{
    HoleError, HoleSection, SectionForm, SetbackHole, SpringForm, arc, loop_of, loop_order,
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
/// (rows `PF5933`, `PF6121`, [`crate::corner::mixed_convex_nxn`]), as the pin's regular
/// topology makes it (`make_convex_nxn_corner_topology` without a setback): on each face the
/// rails of the two rounds beside it cross (its `RailXRail` vertex, a closed-form crossing of
/// two lines in the face's plane), and each round ends on its cross-section rib between its
/// two crossings (the pin's `FilletBrep::calc_cross_section`). Each rib is [`rib`]
/// ([`SectionForm::Rib`]): the round's arc between its crossings carried along its axis by a
/// cubic that turns its tangent at each crossing onto the other round's rail, so the patch
/// can be tangent to both rounds there (why the pin's ellipse rib does not serve: [`rib`]). Where that lift is zero to rounding
/// (untapered: the crossings at one distance along the round, the rails there square to it)
/// the rib is the round's section, the arc of its ball ([`SectionForm::Arc`]), as one
/// rational quadratic. Each spring is a point ([`SpringForm::Point`]); the hole is the
/// one the fill machinery of the vertex blend (row `BL14d`) takes, each round's setback its
/// least ([`crate::corner::setbacks`]) with its section's points its rib's ends.
///
/// Work: the corner's closed-form setbacks; one crossing of two lines per face; one rib per
/// round, a rational quadratic arc, of degree 5 where lifted (one cubic Hermite lift).
///
/// # Errors
///
/// [`HoleError::Setback`] as [`crate::corner::setbacks`]; [`HoleError::NoLoop`] where the
/// faces close in no one loop; [`HoleError::Pinched`] where the rails on a face do not cross;
/// [`HoleError::NotCircle`] for a round that is no cylinder; [`HoleError::NoCentre`]
/// for a rib not made on its round.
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
    let mut sets: Vec<(EdgeSetback, Vec3)> = Vec::with_capacity(corner.blended().len());
    for s in closed_setbacks(body, plan, asks, corner, opts)? {
        let (a, _) = line_away(body, s.edge, v).ok_or(HoleError::NoCentre { edge: s.edge })?;
        // each rail is a line along the edge: its end at the least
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
    // on each face, where the rails of the round before it in the loop and the round after
    // cross (the pin's RailXRail vertex), as a point of each round's own rail: one point up
    // to the rails' gap, within the body's accuracy
    let mut crossings: Vec<[Point3; 2]> = Vec::with_capacity(n);
    for k in 0..n {
        let (i, face) = *order.get(k).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let (si, ai) = *sets.get(i).ok_or(bad_loop)?;
        let (sj, aj) = *sets.get(j).ok_or(bad_loop)?;
        let (p, q) = (end_on(&si, face)?, end_on(&sj, face)?);
        let pinched = HoleError::Pinched { face };
        let (s, t) = scx_algo::geom::line::line_line_closest_point(p, ai, q, aj).ok_or(pinched)?;
        let (x, y) = (p + ai * s, q + aj * t);
        if x.distance(y) > tol || x.distance(y).is_nan() {
            return Err(pinched);
        }
        crossings.push([x, y]);
    }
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
        let (sj, aj) = *sets.get(j).ok_or(bad_loop)?;
        let (h, _) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (_, a_prev) = *sets.get(h).ok_or(bad_loop)?;
        let [_, from] = *crossings.get((k + n - 1) % n).ok_or(bad_loop)?;
        let [to, _] = *crossings.get(k).ok_or(bad_loop)?;
        let faces = [prev_face, next_face];
        let section = rib(plan, si.edge, ai, [from, to], faces, [a_prev, aj])?;
        let [from, to] = section.ends;
        out.sections.push(section);
        out.springs
            .push(point_spring(next_face, [si.edge, sj.edge], to)?);
        let [f0, f1] = si.faces;
        let end = |f: FaceId| if f == prev_face { from } else { to };
        out.setbacks.push(EdgeSetback {
            section: [end(f0), end(f1)],
            ..si
        });
    }
    Ok(out)
}

/// How many motions since it was made a body's coordinates may carry the rounding of
/// ([`lift_rounding`]).
const MOTIONS: f64 = 8.0;

/// The most a rib's lift ([`rib`]) can be by rounding alone, where it is exactly none: `reach`
/// the largest distance of its ends and its axis's point from the origin, `apart` its ends'
/// distance and `turn` its arc's longest end derivative.
///
/// First order, in roundings `u = EPSILON / 2`, each operation on a length up to `reach` one
/// `u reach`. A crossing:
/// - its edge's foot 11: `at - o` 2 (`|at - o| <= 2 reach`), the dot 6, times the direction 2,
///   the sum 1;
/// - the section's rail end from the foot 6: along the edge 2, across the face 4; back to the
///   least 3;
/// - the rails' crossing 26: the plane's normal 14 (two crosses of 3 and two normalisings of
///   4), the difference 2, the dots 6 and 3, the quotient 1; on to it along the rail 2;
/// - put on the cylinder 8 (the foot 5, the ratio 2, the product 1);
///
/// 56 in all, and 16 for each motion (six operations a coordinate and three roundings in the
/// matrix's entries, in length `sqrt 3` times those). A unit direction: 4 (normalised), and 16
/// for each motion (five operations a component, the matrix's three, normalised). So with
/// `e` a crossing's and `t` a direction's: `dz = (to - from) . z` is off by
/// `2 e + (t + 4) apart`, and an end's `m / 3 = (a . z)(d . a) / (3 |a x z|^2)`, whose `a . z` is
/// zero but for `2 t + 3`, by `(2 t + 3) turn / 3`.
fn lift_rounding(reach: f64, apart: f64, turn: f64) -> f64 {
    let (e, t) = (56.0 + 16.0 * MOTIONS, 4.0 + 16.0 * MOTIONS);
    0.5 * f64::EPSILON * (2.0 * e * reach + (t + 4.0) * apart + (2.0 * t + 3.0) * turn / 3.0)
}

/// Round `edge`'s rib from `ends[0]` to `ends[1]` (on `faces`), its crossings with the rails
/// of the rounds beside it on those faces, whose edges run along `partners` ([`hole`], row
/// `PF6121`): its ball's arc about the axis from `ends[0]`, round to the angle of `ends[1]`
/// (one rational quadratic, [`crate::law_coons::arc_crv`]), carried along the axis by the
/// cubic `h` of `h(0) = 0`, `h(1) = dz` (the ends' distance along the axis) whose slopes at
/// the ends turn the rib's tangent there onto the partner's rail: the rational curve of degree
/// 5 whose homogeneous points are the arc's times `1 + (h, 0)`, on the round's cylinder
/// exactly (its radial part is the arc's, whose ends are put on the cylinder first: an arc
/// between points of unequal distance from the axis leaves it between them). Where `h` is
/// zero (the ends at one distance along the axis and each partner square to it, to the
/// rounding of the coordinates, [`lift_rounding`]) the same curve is the round's section, kept as
/// its arc.
///
/// Why the partner's rail: at a crossing `X` of rounds `i` and `j` the patch's sides are the
/// ribs, `T_i` and `T_j` their tangents, and one twist must serve both sides' tangency:
/// `T_j . W_i(T_i) = s T_i . W_j(T_j)`, `W` each cylinder's shape operator for its outward
/// normal (`(1/r)` times the part square to its axis) and `s = N_i . N_j = +-1` (`-1` where
/// a convex round meets a concave one, as at every crossing of this corner). `T_i` along `j`'s
/// axis and `T_j` along `i`'s make both sides zero for either sign and any radii; ribs square
/// to their axes meet it only where the axes are square (`T_i . T_j (1/r_i + 1/r_j) = 0`
/// otherwise), and the pin's rib (`create_uv_curve`'s carried section, the ellipse in the
/// plane through the ends) does not on drafted faces. Beyond the pin (own
/// design; Brett ruled the smooth corner, D104).
///
/// # Errors
///
/// [`HoleError::NotCircle`] where the round is no cylinder; [`HoleError::NoCentre`] where
/// the arc has no span (its ends a half turn apart or more) or a partner runs along the axis.
fn rib(
    plan: &Plan,
    edge: EdgeId,
    along: Vec3,
    ends: [Point3; 2],
    faces: [FaceId; 2],
    partners: [Vec3; 2],
) -> Result<HoleSection, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let not_round = HoleError::NotCircle { edge };
    let (run, _) = crate::runout::run_of(plan, edge).ok_or(not_round)?;
    let Some(ExactRound::Cylinder(cyl)) = run.exact() else {
        return Err(not_round);
    };
    let frame = cyl.frame();
    let (o, z, r) = (frame.origin(), frame.z().as_vec(), cyl.radius());
    // the axis's point beside `p`, and `p` put on the cylinder square to the axis
    let on = |p: Point3| {
        let foot = o + z * (p - o).dot(z);
        let out = p - foot;
        let k = r.mm() / out.length();
        k.is_finite().then(|| (foot, foot + out * k)).ok_or(bad)
    };
    let ((centre, from), (_, to)) = (on(ends[0])?, on(ends[1])?);
    let ends = [from, to];
    let dz = (to - from).dot(z);
    let round = crate::law_coons::arc_crv(centre, from, to - z * dz).map_err(|_| bad)?;
    let q = round.seg.first().ok_or(bad)?;
    let [q0, q1, q2] = q.as_slice() else {
        return Err(bad);
    };
    // the arc's derivative at each end, square to the axis: 2 (w1 / w0) (P1 - P0) and
    // 2 (w1 / w2) (P2 - P1), P = the homogeneous point over its weight
    let pt = |&[x, y, zz, w]: &[f64; 4]| Point3::new(x / w, y / w, zz / w);
    let ([.., w0], [.., w1], [.., w2]) = (*q0, *q1, *q2);
    let d0 = (pt(q1) - pt(q0)) * (2.0 * w1 / w0);
    let d1 = (pt(q2) - pt(q1)) * (2.0 * w1 / w2);
    // the lift's slope that turns the derivative `d` onto the partner `a`: with `a`'s part
    // square to the axis along `d`, `d + z m` is `a` times `(d . a) / |a x z|^2`
    let slope = |d: Vec3, a: Vec3| {
        let m = a.dot(z) * d.dot(a) / a.cross(z).length_squared();
        m.is_finite().then_some(m).ok_or(bad)
    };
    let [p0, p1] = partners;
    let (m0, m1) = (slope(d0, p0)?, slope(d1, p1)?);
    // the cubic Hermite lift in Bernstein form
    let lift = [0.0, m0 / 3.0, dz - m1 / 3.0, dz];
    // perf: a lift no larger than the rounding of the coordinates it is read from is none: the
    // rib is then the section's arc, one rational quadratic (degree 2, not 5; the patch over
    // six of degree 5 costs hundreds of times as much), the same curve to that rounding. An
    // untapered body off the axes' directions reads its square crossings no closer than this.
    let origin = Point3::new(0.0, 0.0, 0.0);
    let reach = [from, to, o]
        .map(|p| p.distance(origin))
        .into_iter()
        .fold(0.0, f64::max);
    let rounding = lift_rounding(reach, to.distance(from), d0.length().max(d1.length()));
    if lift.iter().all(|h| h.abs() <= rounding) {
        return arc(edge, along, centre, r.mm(), ends, faces);
    }
    let curve = lifted(q, z, &lift)
        .and_then(|c| to_curve(&c).ok())
        .ok_or(bad)?;
    Ok(HoleSection {
        edge,
        form: SectionForm::Rib {
            origin: o,
            axis: z,
            radius: r,
        },
        curve: Curve::Nurbs(Arc::new(curve)),
        over: Extent1d::new(0.0, 1.0).ok_or(bad)?,
        ends,
        faces,
        along,
    })
}

/// The rational quadratic span `arc` carried along `z` by the cubic lift of Bernstein
/// coefficients `lift`: the arc (degree 2) times the lift, degree 5,
/// `L_k = sum over i + j = k of C(2, i) C(3, j) / C(5, k) (q_i + z w_i h_j)`. With no lift it is
/// the arc raised to degree 5, the same curve by the same parameter. `None` for a span of
/// another degree.
fn lifted(arc: &[[f64; 4]], z: Vec3, lift: &[f64; 4]) -> Option<Crv> {
    let c2 = [1.0, 2.0, 1.0];
    let c3 = [1.0, 3.0, 3.0, 1.0];
    let c5 = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    if arc.len() != c2.len() {
        return None;
    }
    let mut seg = vec![[0.0; 4]; 6];
    for (i, (qi, &ci)) in arc.iter().zip(&c2).enumerate() {
        for (j, (&hj, &cj)) in lift.iter().zip(&c3).enumerate() {
            let (slot, &ck) = seg.get_mut(i + j).zip(c5.get(i + j))?;
            let f = ci * cj / ck;
            let [x, y, zz, w] = *qi;
            let [sx, sy, sz, sw] = slot;
            *sx += f * (x + z.x * w * hj);
            *sy += f * (y + z.y * w * hj);
            *sz += f * (zz + z.z * w * hj);
            *sw += f * w;
        }
    }
    Some(Crv {
        brk: vec![0.0, 1.0],
        seg: vec![seg],
    })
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

/// The hole of the crossing class (row `PF5994`, [`crossing_class`]): the setback hole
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
/// ([`crossing_class`]); `None` for any other corner, or none. Work: a unit for each corner
/// of the plan.
///
/// # Errors
///
/// [`FillError::Patch`] where `stop` is set or the budget runs out.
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
        CornerRoute::ConvexNxN => n_sided(c) && crossing_class(body, plan, c),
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
/// ([`hole_fill`]) over one of two holes, chosen for the whole corner from its edges before
/// anything is built ([`crossing_class`]). Where two convex ridges each run straight on
/// through the vertex, the crossing class's setback hole past the rails' crossings
/// ([`crossing_hole`], row `PF5994`): eight arcs and eight parabola springs, sixteen sides.
/// Anywhere else the rounds' ribs at the crossings ([`hole`], rows `PF5933`, `PF6121`). Both
/// go straight to the metered tangent fill (the setback fill's graph route needs a
/// certificate axis of one sign the mixed corner has not, `planar_fill/certify.rs`).
///
/// Each arc is one rational quadratic span over `[0, 1]`, exactly the circle's points, and a
/// lifted rib ([`rib`]) its own curve, each beside its round's cylinder read as a cone of
/// slope zero: the patch is then made tangent to it along the whole side (`on_curved`, which
/// takes a side running any way on the cylinder), where the cylinder neighbour holds it along
/// the axis only and leaves the outer joins 0.75 degrees off at r 3 (t2 1220zzLK); each spring
/// beside its face's plane. The patch must be proved G1 along every side, inner and outer;
/// past the crossings also each side's edges within the resolution of its curve, and the patch
/// one-to-one over one axis ([`over_one_axis`]): regular, unfolded and free of self-contact,
/// which G1 alone does not show.
///
/// # Errors
///
/// [`FillError::Hole`] as [`hole`] and [`crossing_hole`]; [`FillError::Patch`] as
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
    let past = crossing_class(body, plan, corner);
    let hole = if past {
        crossing_hole(body, plan, asks, corner, opts, budget, stop)?
    } else {
        hole(body, plan, asks, corner, opts)?
    };
    let side = |s: &HoleSection| {
        let no_ball = || FillError::Hole(HoleError::NoCentre { edge: s.edge });
        match (s.form, &s.curve) {
            (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) => {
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
            }
            (
                SectionForm::Rib {
                    origin,
                    axis,
                    radius,
                },
                _,
            ) => Ok((
                PatchSide::new(s.curve.clone(), s.over),
                Neighbour::Cone {
                    origin,
                    axis,
                    radius: radius.mm(),
                    slope: 0.0,
                },
            )),
            _ => Err(FillError::Hole(HoleError::NotCircle { edge: s.edge })),
        }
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
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::math::Affine;
    use scx_nurbs::Approach;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};
    use scx_testkit::relations::{self as rel, Map};

    use super::*;
    use crate::Size;

    /// A cone search that is stopped or runs out of budget says which, so a caller that
    /// cancelled, or can give more, is told (t2 1221zzTZ: both were a defect).
    #[test]
    fn a_stop_and_a_spent_budget_keep_their_kinds() {
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(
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

    /// The radius of every round.
    const R: f64 = 3.0;

    fn prism(pts: &[[f64; 2]], z: [f64; 2]) -> Brep {
        let doc = Document::default();
        let at = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
        let segs = (0..pts.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let [lo, hi] = z.map(Length::from_mm);
        made::extrude(&region, &Frame::WORLD, Span::new(lo, hi), &doc)
            .unwrap()
            .body
    }

    /// The untapered tower on its L of wings (`tests/six_edge_vertex.rs`), its vertex
    /// `V = (5, 5, 10)` put `off` its edges' lines as a tolerant one, then moved by `map`, and
    /// `f` of the plan and the hole of its six rounds' corner there.
    fn on_hole<T>(map: &Map, off: Vec3, f: impl FnOnce(&Plan, &SetbackHole) -> T) -> T {
        on_moved(&[map.affine], off, f)
    }

    /// [`on_hole`] with the body moved by `steps` one after another.
    fn on_moved<T>(steps: &[Affine], off: Vec3, f: impl FnOnce(&Plan, &SetbackHole) -> T) -> T {
        let ell = [
            [-5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
        ];
        let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
        let doc = Document::default();
        let body = boolean(
            &prism(&ell, [0.0, 10.0]),
            &prism(&square, [10.0, 20.0]),
            BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let at = Point3::new(5.0, 5.0, 10.0);
        let v = body
            .vertices()
            .find(|v| v.point().distance(at) < 1e-9)
            .unwrap()
            .id();
        let mut draft = body.edit();
        let record = draft.vertex_mut(v).unwrap();
        record.point = at + off;
        if off.length() > 0.0 {
            record.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(4.0 * off.length())).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let mut body = draft.finish(&doc).unwrap().0;
        for &affine in steps {
            let map = Map {
                name: "step",
                affine,
                scale: 1.0,
            };
            body = rel::moved(&body, &map).unwrap();
        }
        let edges: Vec<EdgeId> = body
            .edges()
            .filter(|e| e.ends().contains(&v) && !matches!(e.shape(), EdgeShape::Collapsed))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), 6);
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(R)),
            section: Section::Circle,
        }];
        let plan = crate::plan::plan(
            &body,
            &asks,
            Length::from_mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let corner = plan
            .corners()
            .iter()
            .find(|c| c.blended().len() == 6)
            .unwrap();
        let hole = hole(&body, &plan, &asks, corner, &BlendOptions::default()).unwrap();
        f(&plan, &hole)
    }

    /// Row `PF6121`: untapered, every rib is the round's section as the setback hole makes it
    /// (the arc of its ball, a circle), as before the row: along the axes, turned off them once
    /// and up to [`MOTIONS`] times, and out at 1e3 and 1e6, where the crossings read a lift of
    /// their rounding. A lifted rib is [`SectionForm::Rib`], on a degree 5 curve.
    #[test]
    fn untapered_no_rib_is_lifted_by_a_rounding() {
        let mut maps = vec![Map::IDENTITY, rel::mirrored()];
        for out in [0.0, 1e3, 1e6] {
            let away = Affine::translation(Vec3::new(out, -out, out));
            let (turn, mut affine) = (rel::turned().affine, away);
            for _ in 0..8 {
                affine = turn * affine;
                maps.push(Map {
                    name: "turned",
                    affine,
                    scale: 1.0,
                });
            }
        }
        for map in &maps {
            on_hole(map, Vec3::ZERO, |_, hole| {
                assert_eq!(hole.sections.len(), 6);
                for s in &hole.sections {
                    assert!(
                        matches!(s.form, SectionForm::Arc { .. })
                            && matches!(s.curve, Curve::Circle(_)),
                        "{:?}: {s:?}",
                        map.affine
                    );
                }
            });
        }
    }

    /// The same body moved one motion at a time, each rounding every coordinate.
    #[test]
    fn untapered_no_rib_is_lifted_after_eight_motions() {
        for out in [0.0, 1e3, 1e6] {
            let step =
                Affine::translation(Vec3::new(out, -out, out) * 0.125) * rel::turned().affine;
            let steps = [step; 8];
            on_moved(&steps, Vec3::ZERO, |_, hole| {
                for s in &hole.sections {
                    assert!(matches!(s.form, SectionForm::Arc { .. }), "{out}: {s:?}");
                }
            });
        }
    }

    /// A lift just past the rounding is the general rib's, one just within it the arc's.
    #[test]
    fn a_lift_past_the_rounding_is_kept() {
        on_hole(&Map::IDENTITY, Vec3::ZERO, |plan, hole| {
            let n = hole.sections.len();
            for (k, s) in hole.sections.iter().enumerate() {
                let partners = [(k + n - 1) % n, (k + 1) % n].map(|j| hole.sections[j].along);
                let origin = Point3::new(0.0, 0.0, 0.0);
                let reach = s
                    .ends
                    .map(|p| p.distance(origin))
                    .into_iter()
                    .fold(0.0, f64::max);
                // a quarter arc: its ends sqrt 2 r apart, its end derivatives sqrt 2 r
                let root = core::f64::consts::SQRT_2 * R;
                let [from, to] = s.ends;
                // at least the bound of `reach` read with no axis point, and at most the one
                // with every point under 40 mm out
                let (low, high) = (
                    lift_rounding(reach, root, root),
                    lift_rounding(40.0, 5.0, 5.0),
                );
                for (dz, lifted) in [(0.9 * low, false), (1.1 * high, true)] {
                    for dz in [dz, -dz] {
                        let ends = [from, to + s.along * dz];
                        let made = rib(plan, s.edge, s.along, ends, s.faces, partners).unwrap();
                        assert_eq!(
                            matches!(made.form, SectionForm::Rib { .. }),
                            lifted,
                            "{dz}: {made:?}"
                        );
                    }
                }
            }
        });
    }

    /// The rounds stand on their edges' lines, not on the vertex: with it 1e-6 mm off every
    /// one of them, each rib has the same ends and stays on its round's cylinder (of the exact
    /// vertex's section).
    #[test]
    fn a_tolerant_vertex_moves_no_rib() {
        let exact = on_hole(&Map::IDENTITY, Vec3::ZERO, |_, hole| hole.sections.clone());
        on_hole(&Map::IDENTITY, Vec3::new(1e-6, -1e-6, 1e-6), |_, hole| {
            assert_eq!(hole.sections.len(), exact.len());
            for s in &hole.sections {
                let was = exact.iter().find(|x| x.edge == s.edge).unwrap();
                let SectionForm::Arc { centre, .. } = was.form else {
                    panic!("{was:?}");
                };
                for (face, end) in s.faces.iter().zip(s.ends) {
                    let k = was.faces.iter().position(|f| f == face).unwrap();
                    assert!(was.ends[k].distance(end) < 1e-12, "{s:?} was {was:?}");
                }
                for i in 0..=32 {
                    let t = s.over.min() + s.over.length() * f64::from(i) / 32.0;
                    let d = s.curve.point(t) - centre;
                    let out = (d - s.along * d.dot(s.along)).length();
                    assert!((out - R).abs() < 1e-12, "{out}: {s:?}");
                }
            }
        });
    }

    /// Row `PF6121`: one law: the arc is the rib of no lift, and as the draft goes to zero the
    /// lifted rib goes to it, position and derivative by the same parameter. Each untapered
    /// rib's far end is moved `e` along its axis and its partners tipped `e` toward it, either
    /// way: the lift's coefficients `[0, m0 / 3, dz - m1 / 3, dz]` are at most
    /// `e (1 + sqrt 2 r / 3)` (a quarter arc's end derivative is `sqrt 2 r`), `2.42 e` at `r = 3`,
    /// which bounds the move, and three times twice that its derivative's.
    #[test]
    fn the_lifted_rib_goes_to_the_arc_with_its_lift() {
        // the rounding of points of coordinates to 20
        let eps = 64.0 * f64::EPSILON * 20.0;
        on_hole(&Map::IDENTITY, Vec3::ZERO, |plan, hole| {
            let n = hole.sections.len();
            for (k, s) in hole.sections.iter().enumerate() {
                let partners = [(k + n - 1) % n, (k + 1) % n].map(|j| hole.sections[j].along);
                let made =
                    |ends, partners| rib(plan, s.edge, s.along, ends, s.faces, partners).unwrap();
                assert_eq!(made(s.ends, partners), *s);
                let SectionForm::Arc { centre, .. } = s.form else {
                    panic!("{s:?}");
                };
                let [from, to] = s.ends;
                let arc = crate::law_coons::arc_crv(centre, from, to).unwrap();
                let flat = Curve::Nurbs(Arc::new(to_curve(&arc).unwrap()));
                // the largest gap between points, and between derivatives
                let gaps = |c: &Curve| {
                    (0..=32).fold([0.0_f64; 2], |[p, d], i| {
                        let t = f64::from(i) / 32.0;
                        let side = if i == 32 {
                            Approach::Below
                        } else {
                            Approach::Above
                        };
                        let [a, b] = [c, &flat].map(|c| c.jet::<1>(t, side));
                        [
                            p.max(c.point(t).distance(flat.point(t))),
                            d.max((a.d[0] - b.d[0]).length()),
                        ]
                    })
                };
                let raised = lifted(&arc.seg[0], s.along, &[0.0; 4]).unwrap();
                let [p, d] = gaps(&Curve::Nurbs(Arc::new(to_curve(&raised).unwrap())));
                assert!(p <= eps && d <= 10.0 * eps, "raised: {p} {d}");
                for e in [1e-3_f64, 1e-6, 1e-9, 1e-11]
                    .into_iter()
                    .flat_map(|e| [e, -e])
                {
                    let unit = 1.0 / (1.0 + e * e).sqrt();
                    let tipped = partners.map(|p| (p + s.along * e) * unit);
                    let rib = made([from, to + s.along * e], tipped);
                    assert!(matches!(rib.form, SectionForm::Rib { .. }));
                    let [p, d] = gaps(&rib.curve);
                    let bound = 2.5 * e.abs();
                    assert!(p <= bound + eps, "{e}: {p}");
                    assert!(d <= 6.0 * bound + 10.0 * eps, "{e}: {d}");
                }
            }
        });
    }
}
