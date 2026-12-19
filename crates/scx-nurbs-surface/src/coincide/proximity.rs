// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide.rs`
// (pin bbb1e5b47b, new at #4547, read by #32295's `offset_bound`), which has no upstream: the
// whole-surface path of `certify_nurbs_within_tolerance` / `certify_nets_within_tolerance`
// (`whole_surface == true`), `AffineMap::dihedral_domain` (floating), `domain_corners`,
// `corners_match_dihedral`, `certify_directed_proximity`, `bezier_distance_upper_bound`,
// `add_bound`, `div_bound`, `finite_norm3_upper`, `nonnegative_bound`, `orient_cell`,
// `eval_cell_at_uv`, `collect_piece_breaks`, `first_interior_break`, `lerp2`,
// `invert_onto_net`, `knot_merge_eps`, `clamp_bounds` and `cad_geom`'s `norm3_upper`.
// Changes: the floating pieces are Stage 2's (`propose::Pieces`, scx's blossomed pieces). A
// cell's Bézier points over a sub-rectangle are `crate::bezier::patch_on` of the surface (the
// net blossomed at the rectangle's exact ends, each point with its own error bound), in place of
// the pin's `restrict_cell_outward` / `restrict_cell_inward` (de Casteljau splits of the
// floating piece at rounded fractions, one error bound per cell): the cell is the surface's own
// over the exact rectangle, so it is both the pin's superset and its subset. The distance bound
// reads each point's own error (the pin's per-cell `err_xyz` / `err_w` are their maxima). The
// pin's `norm3_upper` rounds through `sqrt_ulp`; here the square root is rounded once and moved
// one ulp up. The `whole_surface == false` path (corner seeds, Stage 2 seeds) is not moved: no
// scx caller asks it.
//! Certified tolerance proximity of two NURBS surfaces (the pin's
//! `certify_nurbs_within_tolerance` with `whole_surface == true`): a proof that every point of
//! each lies within a tolerance of the other, with the bound proved. Never an identity: two
//! surfaces within a tolerance are not one surface ([`super::full`] answers that).
//!
//! `A`'s domain is partitioned adaptively into rectangles, each carried by an axis-aligned
//! affine map into one Bézier piece of `B`; on each, the Bernstein coefficients of
//! `A - B o psi` (a rational difference over a common denominator) bound the distance from
//! above, every rounding counted outward. The rectangles cover `A`'s domain with no gap, so a
//! bump between samples cannot pass. The maps are found in floating point (corner feet by
//! Gauss-Newton); a map proves nothing by itself, only the bound over it does. The same is
//! asked from `B` to `A`. Before either, the corners of the two domains are checked to meet
//! under one of the eight dihedral orientations: a floating filter that picks the orientation
//! the maps are sought under, not part of the proof. The directed proofs let a corner's
//! nearest point be any point of the other surface, so the bound proves two-way set
//! proximity only: no certified pairing of the corners, no identity, no corresponding trims
//! and no orientation.

use super::propose::{
    Piece, Pieces, eval_piece, find_piece_at, newton_on_piece, newton_on_piece_from,
};
use super::{
    AffineMap, RawNet, bern_product_ratios, boxes_disjoint, eval_bez_cell, norm3, try_vec,
};
use crate::NurbsSurface;
use crate::bezier::{Hb, patch_on};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;

/// Most rectangles one directed proof visits (the pin's `MAX_PROX_CELLS`).
const MAX_PROX_CELLS: usize = 8192;

/// Most halvings of one of `A`'s pieces (the pin's `MAX_PROX_DEPTH`).
const MAX_PROX_DEPTH: usize = 10;

/// Most Gauss-Newton steps of one inversion (the pin's `MAX_NEWTON_ITERS`).
const MAX_NEWTON_ITERS: usize = 40;

/// The proved bound on how far each of `a` and `b` lies from the other, where it is at most
/// `tol` (mm): every point of `a` within it of `b` and every point of `b` within it of `a`
/// (two-way set proximity, nothing more), the orientation the proofs run under chosen by a
/// floating filter on the corners of their domains (the pin's
/// `certify_nurbs_within_tolerance(a, b, tol, true)`). `None` where that is not proved: a
/// tolerance not finite and positive, a net the pieces cannot read, boxes apart, no
/// orientation whose corners meet, or a directed proof refused (a corner with no foot within
/// `tol`, a bound past it at the depth or cell cap).
#[must_use]
pub fn within_tolerance(a: &NurbsSurface<3>, b: &NurbsSurface<3>, tol: f64) -> Option<f64> {
    if !(tol.is_finite() && tol > 0.0) {
        return None;
    }
    proximity(&Net::of(a)?, &Net::of(b)?, tol, None)
}

/// The most control points a net refined for [`within_tolerance_over`] may stand for (the
/// pin's `offset_wall::MAX_REFINED_POINTS`, a 512 × 512 net): a pair whose refinement would
/// pass it is proved on its pieces as they are.
pub const MAX_REFINED_POINTS: usize = 1 << 18;

/// [`within_tolerance`] of `a` over the uv box `over_a` and `b` over `over_b` (each
/// `[u0, u1, v0, v1]`, inside its surface's knots' domain), nothing restricted, refined or
/// turned first: the proof's cells are each surface's own over exact sub-rectangles of its box
/// ([`patch_on`], each point with its error bound), so the bound is of the two patches as
/// they are, with no rounding of a restricted, refined or turned net left out (review
/// 1218zzDH). Under each orientation the corner filter admits, each surface's pieces also
/// break at the other's piece breaks carried onto it by the map of the two boxes (the pin's
/// `offset_wall::with_knots_of` and `knots_to_add`, which insert those knots into rounded
/// nets; here a break is only where a cell ends), within [`MAX_REFINED_POINTS`] (as they are
/// past it). `None` as [`within_tolerance`], and for a box not finite, with no width or past
/// its surface's knots.
#[must_use]
pub fn within_tolerance_over<'s>(
    (a, over_a): (&'s NurbsSurface<3>, [f64; 4]),
    (b, over_b): (&'s NurbsSurface<3>, [f64; 4]),
    tol: f64,
) -> Option<f64> {
    if !(tol.is_finite() && tol > 0.0) {
        return None;
    }
    let none: [&[f64]; 2] = [&[], &[]];
    let (net_a, net_b) = (Net::over(a, over_a, none)?, Net::over(b, over_b, none)?);
    let refined = |turn: Turn| -> Option<(Net<'s>, Net<'s>)> {
        let back = turn.back();
        let ra = carried(&net_b, &net_a, turn);
        let rb = carried(&net_a, &net_b, back);
        let within = |s: &NurbsSurface<3>, [u, v]: &[Vec<f64>; 2]| {
            let net = s.points();
            (net.nrows() + u.len())
                .checked_mul(net.ncols() + v.len())
                .is_some_and(|n| n <= MAX_REFINED_POINTS)
        };
        if !(within(a, &ra) && within(b, &rb)) {
            return Some((Net::over(a, over_a, none)?, Net::over(b, over_b, none)?));
        }
        Some((
            Net::over(a, over_a, [&ra[0], &ra[1]])?,
            Net::over(b, over_b, [&rb[0], &rb[1]])?,
        ))
    };
    proximity(&net_a, &net_b, tol, Some(&refined))
}

/// `from`'s piece breaks carried onto `onto`'s box under `turn` (`onto`'s `(u, v)` against
/// `from`'s), those `onto` does not already break at (the pin's `knots_to_add`: within `1e-12`
/// of the box's span is one break), each sorted: `[u values, v values]`.
fn carried(from: &Net<'_>, onto: &Net<'_>, turn: Turn) -> [Vec<f64>; 2] {
    let (df, d) = (from.domain(), onto.domain());
    let along = |onto_u: bool| {
        let (lo, hi) = if onto_u { (d[0], d[1]) } else { (d[2], d[3]) };
        // the axis of `from` this axis of `onto` runs along, and whether it runs reversed
        let from_u = onto_u != turn.swap_uv;
        let flip = if onto_u { turn.flip_u } else { turn.flip_v };
        let (f0, f1) = if from_u {
            (df[0], df[1])
        } else {
            (df[2], df[3])
        };
        let (t0, t1) = if flip { (f1, f0) } else { (f0, f1) };
        let own = breaks(&onto.pieces.cells, onto_u);
        let near = 1e-12 * (hi - lo);
        let mut out: Vec<f64> = Vec::new();
        for k in breaks(&from.pieces.cells, from_u) {
            let x = lo + (k - t0) / (t1 - t0) * (hi - lo);
            let inside = x > lo + near && x < hi - near;
            if inside && !own.iter().chain(&out).any(|y| (x - y).abs() <= near) {
                out.push(x);
            }
        }
        out.sort_by(f64::total_cmp);
        out
    };
    [along(true), along(false)]
}

/// The two-way proof of [`within_tolerance`] on the nets as read, or under each orientation
/// on the nets `refined` gives for it.
fn proximity<'s>(
    net_a: &Net<'s>,
    net_b: &Net<'s>,
    tol: f64,
    refined: Option<&dyn Fn(Turn) -> Option<(Net<'s>, Net<'s>)>>,
) -> Option<f64> {
    let (box_a, mag_a) = net_a.pieces.bounds();
    let (box_b, mag_b) = net_b.pieces.bounds();
    let mag = mag_a.max(mag_b);
    let pad = tol + 1024.0 * f64::EPSILON * mag.max(1.0);
    if boxes_disjoint(&box_a, &box_b, pad) {
        return None;
    }
    let corners_a = net_a.corners()?;
    let corners_b = net_b.corners()?;
    for swap_uv in [false, true] {
        for flip_u in [false, true] {
            for flip_v in [false, true] {
                let turn = Turn {
                    swap_uv,
                    flip_u,
                    flip_v,
                };
                if !corners_match(&corners_a, &corners_b, turn, tol) {
                    continue;
                }
                let Some(map_ab) = dihedral_domain(net_a.domain(), net_b.domain(), turn) else {
                    continue;
                };
                let own;
                let (net_a, net_b) = match refined {
                    Some(f) => {
                        let Some(nets) = f(turn) else {
                            continue;
                        };
                        own = nets;
                        (&own.0, &own.1)
                    }
                    None => (net_a, net_b),
                };
                let Some(bound_ab) = directed(net_a, net_b, map_ab, turn, tol, pad) else {
                    continue;
                };
                // `B -> A` as well: the two cover each other
                let back = turn.back();
                let Some(map_ba) = dihedral_domain(net_b.domain(), net_a.domain(), back) else {
                    continue;
                };
                if let Some(bound_ba) = directed(net_b, net_a, map_ba, back, tol, pad) {
                    return Some(bound_ab.max(bound_ba));
                }
            }
        }
    }
    None
}

/// A surface as the proof reads it: the surface (whose patches over sub-rectangles are the
/// proof's cells) and its floating pieces (the feet's search).
struct Net<'s> {
    surface: &'s NurbsSurface<3>,
    pieces: Pieces,
}

impl<'s> Net<'s> {
    /// The net of `s` (the pin's `SurfaceNet::from_nurb`): `None` as [`RawNet::of`] and
    /// [`Pieces::of`].
    fn of(s: &'s NurbsSurface<3>) -> Option<Self> {
        let raw = RawNet::of(s)?;
        Some(Self {
            surface: s,
            pieces: Pieces::of(s, raw.domain)?,
        })
    }

    /// The net of `s` over the box `over`, broken also at `extra` ([`Pieces::over`]): `None`
    /// as [`Net::of`] and for a box the pieces refuse.
    fn over(s: &'s NurbsSurface<3>, over: [f64; 4], extra: [&[f64]; 2]) -> Option<Self> {
        RawNet::of(s)?;
        Some(Self {
            surface: s,
            pieces: Pieces::over(s, over, extra)?,
        })
    }

    const fn domain(&self) -> [f64; 4] {
        self.pieces.domain
    }

    /// The points at the domain's corners `(u0, v0), (u1, v0), (u0, v1), (u1, v1)` (the pin's
    /// `domain_corners`).
    fn corners(&self) -> Option<[[f64; 3]; 4]> {
        let [u0, u1, v0, v1] = self.domain();
        let at = |u, v| self.pieces.eval_with_derivs(u, v).map(|e| e.0);
        Some([at(u0, v0)?, at(u1, v0)?, at(u0, v1)?, at(u1, v1)?])
    }

    /// The surface's patch over `[u0, u1] x [v0, v1]` inside `piece` (its span pair), each
    /// point with its error bound ([`patch_on`]).
    fn cell(&self, piece: &Piece, [u0, u1, v0, v1]: [f64; 4]) -> Option<Cell> {
        let span = |knots: &[f64], lo: f64| knots.partition_point(|&k| k <= lo).checked_sub(1);
        let su = span(&self.pieces.u_knots, piece.u0)?;
        let sv = span(&self.pieces.v_knots, piece.v0)?;
        let p = patch_on(
            self.surface,
            su,
            sv,
            Point2::new(u0, v0),
            Point2::new(u1, v1),
        )?;
        Some(Cell {
            du: p.degrees.0,
            dv: p.degrees.1,
            c: p.net,
        })
    }
}

/// A rational Bézier cell over `[0, 1]^2` with each homogeneous point's error bound (the
/// pin's `BezCell` restricted): `(i, j)` at `i (dv + 1) + j`.
struct Cell {
    du: usize,
    dv: usize,
    c: Vec<Hb>,
}

impl Cell {
    /// The point at local `(s, t)`, rounded.
    fn at(&self, s: f64, t: f64) -> Option<[f64; 3]> {
        let c: Vec<[f64; 4]> = self.c.iter().map(|(h, _)| *h).collect();
        eval_bez_cell(self.du, self.dv, &c, s, t).map(|e| e.0)
    }

    /// The cell turned: its axes swapped, then each reversed as asked, no arithmetic (the
    /// pin's `orient_cell`).
    fn oriented(&self, turn: Turn) -> Option<Self> {
        let (du, dv) = if turn.swap_uv {
            (self.dv, self.du)
        } else {
            (self.du, self.dv)
        };
        let mut c = try_vec(self.c.len())?;
        for i in 0..=du {
            let si = if turn.flip_u { du - i } else { i };
            for j in 0..=dv {
                let sj = if turn.flip_v { dv - j } else { j };
                let src = if turn.swap_uv {
                    sj * (self.dv + 1) + si
                } else {
                    si * (self.dv + 1) + sj
                };
                c.push(*self.c.get(src)?);
            }
        }
        Some(Self { du, dv, c })
    }
}

/// One of the eight dihedral orientations: `A`'s axes swapped onto `B`'s, then each reversed.
#[derive(Clone, Copy)]
struct Turn {
    swap_uv: bool,
    flip_u: bool,
    flip_v: bool,
}

impl Turn {
    /// The same orientation read from `B` to `A`.
    const fn back(self) -> Self {
        Self {
            swap_uv: self.swap_uv,
            flip_u: if self.swap_uv {
                self.flip_v
            } else {
                self.flip_u
            },
            flip_v: if self.swap_uv {
                self.flip_u
            } else {
                self.flip_v
            },
        }
    }
}

/// The affine map of `dom_a` onto `dom_b` under `turn` (the pin's floating
/// `AffineMap::dihedral_domain`); `None` for an empty domain or a slope of zero or past the
/// range.
fn dihedral_domain(dom_a: [f64; 4], dom_b: [f64; 4], turn: Turn) -> Option<AffineMap> {
    let [ua0, ua1, va0, va1] = dom_a;
    let (du_a, dv_a) = (ua1 - ua0, va1 - va0);
    if !(du_a > 0.0 && dv_a > 0.0) {
        return None;
    }
    let (target_u, target_v) = if turn.swap_uv {
        ((dom_b[2], dom_b[3]), (dom_b[0], dom_b[1]))
    } else {
        ((dom_b[0], dom_b[1]), (dom_b[2], dom_b[3]))
    };
    let ends = |(lo, hi): (f64, f64), flip: bool| if flip { (hi, lo) } else { (lo, hi) };
    let (tu0, tu1) = ends(target_u, turn.flip_u);
    let (tv0, tv1) = ends(target_v, turn.flip_v);
    let au = (tu1 - tu0) / du_a;
    let bu = tu0 - au * ua0;
    let av = (tv1 - tv0) / dv_a;
    let bv = tv0 - av * va0;
    let finite = [au, bu, av, bv].iter().all(|x| x.is_finite());
    (finite && au != 0.0 && av != 0.0).then_some(AffineMap {
        swap_uv: turn.swap_uv,
        au,
        bu,
        av,
        bv,
    })
}

/// Whether `A`'s four corners lie within `tol` of `B`'s under `turn`, read in floating point
/// (the pin's `corners_match_dihedral`; corner `iv * 2 + iu`): a filter choosing the
/// orientation the directed proofs run under, not a certified pairing of the corners (each
/// directed proof lets a corner's foot be anywhere on the other surface).
fn corners_match(ca: &[[f64; 3]; 4], cb: &[[f64; 3]; 4], turn: Turn, tol: f64) -> bool {
    (0..2).all(|iu| {
        (0..2).all(|iv| {
            let tu = if turn.flip_u { 1 - iu } else { iu };
            let tv = if turn.flip_v { 1 - iv } else { iv };
            let (bu, bv) = if turn.swap_uv { (tv, tu) } else { (tu, tv) };
            match (ca.get(iv * 2 + iu), cb.get(bv * 2 + bu)) {
                (Some(&pa), Some(&pb)) => norm3(sub3(pa, pb)) <= tol,
                _ => false,
            }
        })
    })
}

/// A rectangle of `A` waiting for its proof: its piece, `[u0, u1, v0, v1]`, the feet hinted
/// on `B` at its corners (`00, 10, 01, 11`) and its depth (the pin's `ProxWorkItem`).
type Item = (usize, [f64; 4], [(f64, f64); 4], usize);

/// The proved bound on how far every point of `a` lies from `b`, where at most `tol` (the
/// pin's `certify_directed_proximity`): every rectangle of the partition of `a`'s pieces is
/// carried by the affine map its corners' feet give into one piece of `b`, and bounded there
/// ([`distance_bound`]). A rectangle whose image crosses a knot line of `b` is split there
/// (at the line's foot on `a`, else at its share of the rectangle), or the image snapped onto
/// the line where that moves it at most `tol / 20`; one whose bound passes `tol` is split
/// across the direction its middles differ most, to [`MAX_PROX_DEPTH`].
fn directed(
    a: &Net<'_>,
    b: &Net<'_>,
    seed: AffineMap,
    turn: Turn,
    tol: f64,
    pad: f64,
) -> Option<f64> {
    let b_dom = b.domain();
    let b_u_knots = breaks(&b.pieces.cells, true);
    let b_v_knots = breaks(&b.pieces.cells, false);
    let b_u_eps = knot_merge_eps(b_dom[0], b_dom[1]);
    let b_v_eps = knot_merge_eps(b_dom[2], b_dom[3]);
    let mut stack: Vec<Item> = Vec::new();
    for (idx, pa) in a.pieces.cells.iter().enumerate() {
        let hint = |u, v| seed.apply_clamped(u, v, b_dom);
        stack.push((
            idx,
            [pa.u0, pa.u1, pa.v0, pa.v1],
            [
                hint(pa.u0, pa.v0),
                hint(pa.u1, pa.v0),
                hint(pa.u0, pa.v1),
                hint(pa.u1, pa.v1),
            ],
            0,
        ));
    }
    let swap_uv = turn.swap_uv;
    let mut visited = 0_usize;
    let mut certified_max = 0.0_f64;
    while let Some((pa_idx, rect, hints, depth)) = stack.pop() {
        visited += 1;
        if visited > MAX_PROX_CELLS {
            return None;
        }
        let pa = a.pieces.cells.get(pa_idx)?;
        let [u0, u1, v0, v1] = rect;
        if !(u0 < u1 && v0 < v1) {
            return None;
        }
        // 1. the corners' feet on `B`, each within `tol`
        let mut feet = [(0.0_f64, 0.0_f64); 4];
        for ((&(cu, cv), &hint), slot) in [(u0, v0), (u1, v0), (u0, v1), (u1, v1)]
            .iter()
            .zip(&hints)
            .zip(feet.iter_mut())
        {
            let p = at_uv(pa, cu, cv)?;
            *slot = invert_onto(&b.pieces, p, hint, tol, pad)?;
        }
        // 2. the target rectangle on `B`, along `A`'s u and v
        let coord_u = |f: (f64, f64)| if swap_uv { f.1 } else { f.0 };
        let coord_v = |f: (f64, f64)| if swap_uv { f.0 } else { f.1 };
        let (b_u_dom, b_v_dom) = if swap_uv {
            ((b_dom[2], b_dom[3]), (b_dom[0], b_dom[1]))
        } else {
            ((b_dom[0], b_dom[1]), (b_dom[2], b_dom[3]))
        };
        let bu0 = clamp(0.5 * (coord_u(feet[0]) + coord_u(feet[2])), b_u_dom);
        let bu1 = clamp(0.5 * (coord_u(feet[1]) + coord_u(feet[3])), b_u_dom);
        let bv0 = clamp(0.5 * (coord_v(feet[0]) + coord_v(feet[1])), b_v_dom);
        let bv1 = clamp(0.5 * (coord_v(feet[2]) + coord_v(feet[3])), b_v_dom);
        let sign_u_ok = if turn.flip_u { bu0 > bu1 } else { bu1 > bu0 };
        let sign_v_ok = if turn.flip_v { bv0 > bv1 } else { bv1 > bv0 };
        if !(sign_u_ok && sign_v_ok) {
            return None;
        }
        let (mut bu_lo, mut bu_hi) = (bu0.min(bu1), bu0.max(bu1));
        let (mut bv_lo, mut bv_hi) = (bv0.min(bv1), bv0.max(bv1));
        // 3. a knot line of `B` inside the target: snap onto it where that moves the image at
        //    most `tol / 20`, else split `A`'s rectangle at the line's foot
        let (knots_u, eps_u, knots_v, eps_v) = if swap_uv {
            (&b_v_knots, b_v_eps, &b_u_knots, b_u_eps)
        } else {
            (&b_u_knots, b_u_eps, &b_v_knots, b_v_eps)
        };
        let snap = 0.05 * tol;
        let ctx = Split {
            pa_idx,
            pa,
            rect,
            feet,
            depth,
            tol,
        };
        if let Some(kb) = first_interior_break(knots_u, bu_lo, bu_hi, eps_u) {
            let bm_v = 0.5 * (bv_lo + bv_hi);
            let on_b = |x: f64| {
                let (s, t) = if swap_uv { (bm_v, x) } else { (x, bm_v) };
                b.pieces.eval_with_derivs(s, t).map(|e| e.0)
            };
            match snapped(on_b, kb, (bu_lo, bu_hi), eps_u, snap) {
                Snap::Lo => bu_lo = kb,
                Snap::Hi => bu_hi = kb,
                Snap::Split(p_kb) => {
                    ctx.at_knot(Axis::U, p_kb, (kb, bu0, bu1), &mut stack)?;
                    continue;
                }
            }
        }
        if let Some(kb) = first_interior_break(knots_u, bu_lo, bu_hi, eps_u) {
            ctx.at_share(Axis::U, (kb, bu0, bu1), &mut stack)?;
            continue;
        }
        if let Some(kb) = first_interior_break(knots_v, bv_lo, bv_hi, eps_v) {
            let bm_u = 0.5 * (bu_lo + bu_hi);
            let on_b = |x: f64| {
                let (s, t) = if swap_uv { (x, bm_u) } else { (bm_u, x) };
                b.pieces.eval_with_derivs(s, t).map(|e| e.0)
            };
            match snapped(on_b, kb, (bv_lo, bv_hi), eps_v, snap) {
                Snap::Lo => bv_lo = kb,
                Snap::Hi => bv_hi = kb,
                Snap::Split(p_kb) => {
                    ctx.at_knot(Axis::V, p_kb, (kb, bv0, bv1), &mut stack)?;
                    continue;
                }
            }
        }
        if let Some(kb) = first_interior_break(knots_v, bv_lo, bv_hi, eps_v) {
            ctx.at_share(Axis::V, (kb, bv0, bv1), &mut stack)?;
            continue;
        }
        // 4. the target lies inside one piece of `B`
        let (sb_lo, sb_hi, tb_lo, tb_hi) = if swap_uv {
            (bv_lo, bv_hi, bu_lo, bu_hi)
        } else {
            (bu_lo, bu_hi, bv_lo, bv_hi)
        };
        let pb = find_piece_at(
            &b.pieces.cells,
            0.5 * (sb_lo + sb_hi),
            0.5 * (tb_lo + tb_hi),
        )?;
        if pb.u0 > sb_lo + b_u_eps
            || pb.u1 < sb_hi - b_u_eps
            || pb.v0 > tb_lo + b_v_eps
            || pb.v1 < tb_hi - b_v_eps
        {
            return None;
        }
        let ra = a.cell(pa, rect)?;
        let rb = b
            .cell(
                pb,
                [
                    clamp(sb_lo, (pb.u0, pb.u1)),
                    clamp(sb_hi, (pb.u0, pb.u1)),
                    clamp(tb_lo, (pb.v0, pb.v1)),
                    clamp(tb_hi, (pb.v0, pb.v1)),
                ],
            )?
            .oriented(turn)?;
        // 5. the Bernstein bound on the distance over the rectangle
        let bound = distance_bound(&ra, &rb)?;
        if bound <= tol {
            certified_max = certified_max.max(bound);
            continue;
        }
        // 6. the middle itself farther than `tol` from `B`: refused at once
        let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let p_mid = at_uv(pa, um, vm)?;
        let mid_hint = (
            0.25 * (feet[0].0 + feet[1].0 + feet[2].0 + feet[3].0),
            0.25 * (feet[0].1 + feet[1].1 + feet[2].1 + feet[3].1),
        );
        invert_onto(&b.pieces, p_mid, mid_hint, tol, pad)?;
        if depth >= MAX_PROX_DEPTH {
            return None;
        }
        // 7. halved across the direction whose middles differ most
        let gap = |s: f64, t: f64| Some(norm3(sub3(ra.at(s, t)?, rb.at(s, t)?)));
        let err_u = gap(0.5, 0.0)?.max(gap(0.5, 1.0)?);
        let err_v = gap(0.0, 0.5)?.max(gap(1.0, 0.5)?);
        let axis = if err_u >= err_v { Axis::U } else { Axis::V };
        ctx.push_halves(axis, 0.5, &mut stack);
    }
    Some(certified_max)
}

/// A parameter direction of `A`.
#[derive(Clone, Copy)]
enum Axis {
    U,
    V,
}

/// Where a knot line of `B` inside the target goes.
enum Snap {
    /// The target's low end moves onto it.
    Lo,
    /// The target's high end moves onto it.
    Hi,
    /// `A`'s rectangle is split at it; the line's point on `B` at the target's middle, if
    /// evaluated.
    Split(Option<[f64; 3]>),
}

/// Whether the knot line `kb` inside `(lo, hi)` is snapped onto (the image moves at most
/// `snap` in space and keeps a width past `eps`) or splits.
fn snapped(
    on_b: impl Fn(f64) -> Option<[f64; 3]>,
    kb: f64,
    (lo, hi): (f64, f64),
    eps: f64,
    snap: f64,
) -> Snap {
    let p_kb = on_b(kb);
    let moved = |x: f64| {
        p_kb.zip(on_b(x))
            .map_or(f64::INFINITY, |(p, q)| norm3(sub3(p, q)))
    };
    if moved(lo) <= snap && kb < hi - eps {
        Snap::Lo
    } else if moved(hi) <= snap && kb > lo + eps {
        Snap::Hi
    } else {
        Snap::Split(p_kb)
    }
}

/// A rectangle of `A` being split, with what its halves inherit.
struct Split<'p> {
    pa_idx: usize,
    pa: &'p Piece,
    rect: [f64; 4],
    feet: [(f64, f64); 4],
    depth: usize,
    tol: f64,
}

impl Split<'_> {
    /// Split at the foot on `A` of `B`'s knot line `kb` (its point `p_kb`), from Newton
    /// started at the line's share `(kb - b0) / (b1 - b0)` of the rectangle; at that share
    /// (kept within `[0.05, 0.95]`) where Newton finds none strictly inside.
    fn at_knot(
        &self,
        axis: Axis,
        p_kb: Option<[f64; 3]>,
        (kb, b0, b1): (f64, f64, f64),
        stack: &mut Vec<Item>,
    ) -> Option<()> {
        if self.depth >= MAX_PROX_DEPTH {
            return None;
        }
        let [u0, u1, v0, v1] = self.rect;
        let (lo, hi) = match axis {
            Axis::U => (u0, u1),
            Axis::V => (v0, v1),
        };
        let found = p_kb.and_then(|p| {
            let frac0 = ((kb - b0) / (b1 - b0)).clamp(1e-6, 1.0 - 1e-6);
            let start = lo + frac0 * (hi - lo);
            let (su, sv) = match axis {
                Axis::U => (start, 0.5 * (v0 + v1)),
                Axis::V => (0.5 * (u0 + u1), start),
            };
            newton_on_piece_from(self.pa, p, su, sv, self.tol.max(1e-6))
        });
        let inside = |x: f64| x > lo + 1e-11 * (hi - lo) && x < hi - 1e-11 * (hi - lo);
        let cut = found
            .map(|(fu, fv)| match axis {
                Axis::U => fu,
                Axis::V => fv,
            })
            .filter(|&x| inside(x))
            .unwrap_or_else(|| lo + clamp_nan((kb - b0) / (b1 - b0), (0.05, 0.95)) * (hi - lo));
        if !(cut > lo && cut < hi) {
            return None;
        }
        let frac = clamp_nan((cut - lo) / (hi - lo), (0.0, 1.0));
        self.push_at(axis, cut, frac, stack);
        Some(())
    }

    /// Split at the knot line's share of the rectangle, within `[0.05, 0.95]` (a line left
    /// inside the target after a snap).
    fn at_share(
        &self,
        axis: Axis,
        (kb, b0, b1): (f64, f64, f64),
        stack: &mut Vec<Item>,
    ) -> Option<()> {
        if self.depth >= MAX_PROX_DEPTH {
            return None;
        }
        let frac = clamp_nan((kb - b0) / (b1 - b0), (0.05, 0.95));
        let [u0, u1, v0, v1] = self.rect;
        let (lo, hi) = match axis {
            Axis::U => (u0, u1),
            Axis::V => (v0, v1),
        };
        let cut = lo + frac * (hi - lo);
        if !(cut > lo && cut < hi) {
            return None;
        }
        self.push_at(axis, cut, frac, stack);
        Some(())
    }

    /// The two halves at the middle's share `frac`.
    fn push_halves(&self, axis: Axis, frac: f64, stack: &mut Vec<Item>) {
        let [u0, u1, v0, v1] = self.rect;
        let cut = match axis {
            Axis::U => 0.5 * (u0 + u1),
            Axis::V => 0.5 * (v0 + v1),
        };
        self.push_at(axis, cut, frac, stack);
    }

    /// The halves either side of `cut` along `axis`, their feet hinted by interpolating the
    /// corners' at `frac`; the low half on top.
    fn push_at(&self, axis: Axis, cut: f64, frac: f64, stack: &mut Vec<Item>) {
        let [u0, u1, v0, v1] = self.rect;
        let f = self.feet;
        let d = self.depth + 1;
        match axis {
            Axis::U => {
                let hb = lerp2(f[0], f[1], frac);
                let ht = lerp2(f[2], f[3], frac);
                stack.push((self.pa_idx, [cut, u1, v0, v1], [hb, f[1], ht, f[3]], d));
                stack.push((self.pa_idx, [u0, cut, v0, v1], [f[0], hb, f[2], ht], d));
            }
            Axis::V => {
                let hl = lerp2(f[0], f[2], frac);
                let hr = lerp2(f[1], f[3], frac);
                stack.push((self.pa_idx, [u0, u1, cut, v1], [hl, hr, f[2], f[3]], d));
                stack.push((self.pa_idx, [u0, u1, v0, cut], [f[0], f[1], hl, hr], d));
            }
        }
    }
}

/// `x + y` for bounds (finite, non-negative), rounded up (the pin's `add_bound`).
fn add_bound(x: f64, y: f64) -> Option<f64> {
    nonnegative_bound(x, y, Ivl::add_ulp)
}

/// `x / y` for bounds, rounded up (the pin's `div_bound`).
fn div_bound(x: f64, y: f64) -> Option<f64> {
    nonnegative_bound(x, y, Ivl::div_ulp)
}

/// `op` on two finite non-negative values, its upper end where finite (the pin's
/// `nonnegative_bound`).
fn nonnegative_bound(x: f64, y: f64, op: fn(Ivl, Ivl) -> Ivl) -> Option<f64> {
    if !(x.is_finite() && y.is_finite() && x >= 0.0 && y >= 0.0) {
        return None;
    }
    let hi = op(Ivl::new(x, x), Ivl::new(y, y)).hi;
    hi.is_finite().then_some(hi)
}

/// An upper bound on `|v|` with no overflow or underflow in its squares (the pin's
/// `norm3_upper`, `finite_norm3_upper`): scaled by the largest magnitude, each step rounded
/// outward, the root rounded once and moved one ulp up.
fn norm3_upper(v: [f64; 3]) -> Option<f64> {
    if !v.iter().all(|x| x.is_finite()) {
        return None;
    }
    let m = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if m == 0.0 {
        return Some(0.0);
    }
    let scale = Ivl::new(m, m);
    let squared = |x: f64| {
        let t = Ivl::new(x.abs(), x.abs()).div_ulp(scale);
        t.mul_ulp(t)
    };
    let sum = squared(v[0])
        .add_ulp(squared(v[1]))
        .add_ulp(squared(v[2]))
        .hi;
    let root = scx_num::vector3d::sqrt(sum).next_up();
    let hi = Ivl::new(root, root).mul_ulp(scale).hi;
    hi.is_finite().then_some(hi)
}

/// The proved upper bound on `|ra(s, t) - rb(s, t)|` over `[0, 1]^2` (the pin's
/// `bezier_distance_upper_bound`), each point's error carried and every rounding counted
/// outward. Equal degrees and one weight each, exact: the largest distance between paired
/// points (the difference's Bernstein coefficients). Otherwise the Bernstein coefficients of
/// the numerator `X_a W_b - X_b W_a` (both shifted by `ra`'s first point) over the least
/// product of weights.
fn distance_bound(ra: &Cell, rb: &Cell) -> Option<f64> {
    let ((first_a, _), (first_b, _)) = (*ra.c.first()?, *rb.c.first()?);
    let (wa0, wb0) = (first_a[3], first_b[3]);
    let sound = |c: &[Hb]| {
        c.iter().all(|(h, e)| {
            h.iter().chain(e).all(|x| x.is_finite()) && h[3] > 0.0 && e.iter().all(|&x| x >= 0.0)
        })
    };
    if !(sound(&ra.c) && sound(&rb.c)) {
        return None;
    }
    let constant = |c: &[Hb], w0: f64| c.iter().all(|(h, e)| h[3] == w0 && e[3] == 0.0);
    if constant(&ra.c, wa0) && constant(&rb.c, wb0) && ra.du == rb.du && ra.dv == rb.dv {
        let mut max_d = 0.0_f64;
        for ((ha, ea), (hb, eb)) in ra.c.iter().zip(&rb.c) {
            let mut comps = [0.0_f64; 3];
            for ((slot, (&av, &bv)), (&e_a, &e_b)) in comps
                .iter_mut()
                .zip(ha.iter().zip(hb))
                .zip(ea.iter().zip(eb))
            {
                let pa = av / wa0;
                let pb = bv / wb0;
                if !(pa.is_finite() && pb.is_finite()) {
                    return None;
                }
                // one division's rounding, at most half an ulp of the quotient (none where
                // the numerator is 0 or the weight 1)
                let div_err = |n: f64, q: f64, w: f64| {
                    if n == 0.0 || w == 1.0 {
                        0.0
                    } else {
                        q.abs().next_up() - q.abs()
                    }
                };
                let err_pa = add_bound(div_bound(e_a, wa0)?, div_err(av, pa, wa0))?;
                let err_pb = add_bound(div_bound(e_b, wb0)?, div_err(bv, pb, wb0))?;
                let diff_raw = (pa - pb).abs();
                if !diff_raw.is_finite() {
                    return None;
                }
                let sub_err = if pa == pb {
                    0.0
                } else {
                    diff_raw.next_up() - diff_raw
                };
                *slot = add_bound(add_bound(diff_raw, sub_err)?, add_bound(err_pa, err_pb)?)?;
            }
            max_d = max_d.max(norm3_upper(comps)?);
        }
        return max_d.is_finite().then_some(max_d);
    }
    if ra.du.max(ra.dv).max(rb.du).max(rb.dv) > super::MAX_PATCH_DEGREE {
        return None;
    }
    let least = |c: &[Hb]| {
        c.iter()
            .map(|(h, e)| (h[3] - e[3]).next_down())
            .fold(f64::INFINITY, f64::min)
    };
    let (min_wa_lo, min_wb_lo) = (least(&ra.c), least(&rb.c));
    if !(min_wa_lo > 0.0 && min_wb_lo > 0.0) {
        return None;
    }
    let denom_lo = (min_wa_lo * min_wb_lo).next_down();
    if !(denom_lo.is_finite() && denom_lo > 0.0) {
        return None;
    }
    let origin = [first_a[0] / wa0, first_a[1] / wa0, first_a[2] / wa0];
    if !origin.iter().all(|x| x.is_finite()) {
        return None;
    }
    let tiny = |x: f64| (2.0 * f64::EPSILON * x + f64::MIN_POSITIVE).next_up();
    // each point moved by `-origin w`, with the error of its coordinates
    let shift = |c: &[Hb]| -> Option<Vec<Shifted>> {
        let mut out = try_vec(c.len())?;
        for (h, e) in c {
            let w = h[3];
            let mut sh = [0.0_f64; 4];
            let mut er = [0.0_f64; 3];
            sh[3] = w;
            for ((((sk, ek), &ok), &hk), &e_k) in
                sh.iter_mut().zip(er.iter_mut()).zip(&origin).zip(h).zip(e)
            {
                let ow = ok * w;
                let s = hk - ow;
                let e_shift = ((e_k + (ok.abs() * e[3]).next_up()).next_up()
                    + (4.0 * f64::EPSILON * (hk.abs() + ow.abs()) + f64::MIN_POSITIVE).next_up())
                .next_up();
                if !(s.is_finite() && e_shift.is_finite()) {
                    return None;
                }
                *sk = s;
                *ek = e_shift;
            }
            out.push((sh, er, e[3]));
        }
        Some(out)
    };
    let (xa, xb) = (shift(&ra.c)?, shift(&rb.c)?);
    let (du, dv) = (ra.du + rb.du, ra.dv + rb.dv);
    let out_len = (du + 1).checked_mul(dv + 1)?;
    let ru = bern_product_ratios(ra.du, rb.du)?;
    let rv = bern_product_ratios(ra.dv, rb.dv)?;
    let mut comp = [
        vec![0.0_f64; out_len],
        vec![0.0_f64; out_len],
        vec![0.0_f64; out_len],
    ];
    let mut comp_err = comp.clone();
    for i in 0..=ra.du {
        for m in 0..=rb.du {
            let fac_u = ru.get(i * (rb.du + 1) + m)?;
            for j in 0..=ra.dv {
                let (ha, eha, ewa) = xa.get(i * (ra.dv + 1) + j)?;
                for n in 0..=rb.dv {
                    let (hb, ehb, ewb) = xb.get(m * (rb.dv + 1) + n)?;
                    let fac_v = rv.get(j * (rb.dv + 1) + n)?;
                    let fac = fac_u.nearest * fac_v.nearest;
                    let fac_hi = fac_u.bound.mul_ulp(fac_v.bound).hi;
                    if !fac_hi.is_finite() {
                        return None;
                    }
                    let out_idx = (i + m) * (dv + 1) + (j + n);
                    for ((((c_vec, e_vec), (&hak, &ehak)), &hbk), &ehbk) in comp
                        .iter_mut()
                        .zip(comp_err.iter_mut())
                        .zip(ha.iter().zip(eha))
                        .zip(hb)
                        .zip(ehb)
                    {
                        let p1 = hak * hb[3];
                        let p2 = hbk * ha[3];
                        let diff = p1 - p2;
                        let term = fac * diff;
                        // the inputs' errors `|a| e_b + |b| e_a + e_a e_b`, and the rounding
                        let e_p1 = ((((hak.abs() * ewb).next_up()
                            + (hb[3].abs() * ehak).next_up())
                        .next_up()
                            + (ehak * ewb).next_up())
                        .next_up()
                            + tiny(p1.abs()))
                        .next_up();
                        let e_p2 = ((((hbk.abs() * ewa).next_up()
                            + (ha[3].abs() * ehbk).next_up())
                        .next_up()
                            + (ehbk * ewa).next_up())
                        .next_up()
                            + tiny(p2.abs()))
                        .next_up();
                        let e_diff = ((e_p1 + e_p2).next_up() + tiny(diff.abs())).next_up();
                        let e_term = ((fac_hi * e_diff).next_up()
                            + (6.0 * f64::EPSILON * term.abs() + f64::MIN_POSITIVE).next_up())
                        .next_up();
                        let slot = c_vec.get_mut(out_idx)?;
                        let next = *slot + term;
                        *slot = next;
                        let eslot = e_vec.get_mut(out_idx)?;
                        *eslot = ((*eslot + e_term).next_up() + tiny(next.abs())).next_up();
                    }
                }
            }
        }
    }
    let mut max_num = 0.0_f64;
    for idx in 0..out_len {
        let mut hi = [0.0_f64; 3];
        for (k, slot) in hi.iter_mut().enumerate() {
            let v = *comp.get(k)?.get(idx)?;
            let ev = *comp_err.get(k)?.get(idx)?;
            *slot = add_bound(v.abs(), ev)?;
        }
        max_num = max_num.max(norm3_upper(hi)?);
    }
    div_bound(max_num, denom_lo)
}

/// A cell's point moved by `-origin w` (its first three coordinates; the weight as it is),
/// the bounds of those three coordinates' errors, and its weight's error.
type Shifted = ([f64; 4], [f64; 3], f64);

/// `piece`'s point at `(u, v)`, clamped into it (the pin's `eval_cell_at_uv`).
fn at_uv(piece: &Piece, u: f64, v: f64) -> Option<[f64; 3]> {
    let (du, dv) = (piece.u1 - piece.u0, piece.v1 - piece.v0);
    if !(du > 0.0 && dv > 0.0) {
        return None;
    }
    let s = clamp_nan((u - piece.u0) / du, (0.0, 1.0));
    let t = clamp_nan((v - piece.v0) / dv, (0.0, 1.0));
    eval_piece(piece, s, t).map(|e| e.0)
}

/// The pieces' ends along `u` (or `v`), sorted, without repeats (the pin's
/// `collect_piece_breaks`).
fn breaks(pieces: &[Piece], along_u: bool) -> Vec<f64> {
    let mut out: Vec<f64> = pieces
        .iter()
        .flat_map(|p| if along_u { [p.u0, p.u1] } else { [p.v0, p.v1] })
        .collect();
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The first of `knots` past `eps` inside `(lo, hi)` (the pin's `first_interior_break`).
fn first_interior_break(knots: &[f64], lo: f64, hi: f64, eps: f64) -> Option<f64> {
    knots
        .iter()
        .copied()
        .find(|&k| k > lo + eps && k < hi - eps)
}

/// Two knots this close are one (the pin's `knot_merge_eps`).
fn knot_merge_eps(lo: f64, hi: f64) -> f64 {
    let scale = (hi - lo).abs().max(lo.abs()).max(hi.abs()).max(1.0);
    64.0 * f64::EPSILON * scale
}

/// `x` moved into `[lo, hi]`; a NaN stays (the pin's `clamp_bounds`).
fn clamp_nan(x: f64, (lo, hi): (f64, f64)) -> f64 {
    if x < lo {
        lo
    } else if x > hi {
        hi
    } else {
        x
    }
}

/// [`clamp_nan`] (the target rectangle's ends into `B`'s domain).
fn clamp(x: f64, range: (f64, f64)) -> f64 {
    clamp_nan(x, range)
}

/// `a + t (b - a)` (the pin's `lerp2`).
fn lerp2(a: (f64, f64), b: (f64, f64), t: f64) -> (f64, f64) {
    (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1))
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The foot of `p` on `net` within `tol`, by Gauss-Newton from `hint` across pieces (a step
/// past a piece's side moves to the piece there, at most six), then from the middle of each
/// piece whose box padded by `pad` holds `p` (the pin's `invert_onto_net`). A search: the
/// foot it finds proves nothing; the distance bound over the map it seeds does.
fn invert_onto(
    net: &Pieces,
    p: [f64; 3],
    hint: (f64, f64),
    tol: f64,
    pad: f64,
) -> Option<(f64, f64)> {
    let dom = net.domain;
    let mut cur = (
        clamp_nan(hint.0, (dom[0], dom[1])),
        clamp_nan(hint.1, (dom[2], dom[3])),
    );
    for _ in 0..6 {
        let piece = find_piece_at(&net.cells, cur.0, cur.1)?;
        let (du, dv) = (piece.u1 - piece.u0, piece.v1 - piece.v0);
        if !(du > 0.0 && dv > 0.0) {
            break;
        }
        let mut s = clamp_nan((cur.0 - piece.u0) / du, (0.0, 1.0));
        let mut t = clamp_nan((cur.1 - piece.v0) / dv, (0.0, 1.0));
        let mut diverged = false;
        for _ in 0..MAX_NEWTON_ITERS {
            let (q, ds, dt) = eval_piece(piece, s, t)?;
            let res = sub3(p, q);
            let (g00, g01, g11) = (dot3(ds, ds), dot3(ds, dt), dot3(dt, dt));
            let damp = 1e-24 * (g00 + g11);
            let (a00, a11) = (g00 + damp, g11 + damp);
            let det = a00 * a11 - g01 * g01;
            if !(det.is_finite() && det > 0.0) {
                diverged = true;
                break;
            }
            let (r0, r1) = (dot3(ds, res), dot3(dt, res));
            let step_s = (a11 * r0 - g01 * r1) / det;
            let step_t = (-g01 * r0 + a00 * r1) / det;
            s += step_s;
            t += step_t;
            if !(s.is_finite() && t.is_finite()) || s.abs() > 3.0 || t.abs() > 3.0 {
                diverged = true;
                break;
            }
            if step_s.abs().max(step_t.abs()) < 1e-15 {
                break;
            }
        }
        if diverged {
            break;
        }
        let u = clamp_nan(piece.u0 + s * du, (dom[0], dom[1]));
        let v = clamp_nan(piece.v0 + t * dv, (dom[2], dom[3]));
        let in_piece = (-1e-12..=1.0 + 1e-12).contains(&s) && (-1e-12..=1.0 + 1e-12).contains(&t);
        if in_piece {
            let q = at_uv(piece, u, v)?;
            if norm3(sub3(q, p)) <= tol {
                return Some((u, v));
            }
            break;
        }
        // clamped onto the domain's side and settled there
        if (u - cur.0).abs() <= 1e-15 && (v - cur.1).abs() <= 1e-15 {
            let q = net.eval_with_derivs(u, v)?.0;
            if norm3(sub3(q, p)) <= tol {
                return Some((u, v));
            }
            break;
        }
        cur = (u, v);
    }
    // perf: from the middle of every piece whose padded box holds `p` (the pin's own seed
    // order; not a retry of a refusal: no foot is a refusal only once every piece is tried)
    net.cells
        .iter()
        .filter(|piece| {
            let b = piece.bounds;
            let (lo, hi) = b.split_at(3);
            p.iter()
                .zip(lo.iter().zip(hi))
                .all(|(&x, (&l, &h))| x >= l - pad && x <= h + pad)
        })
        .find_map(|piece| newton_on_piece(piece, p, tol))
}

#[cfg(test)]
#[path = "proximity_tests.rs"]
mod tests;
