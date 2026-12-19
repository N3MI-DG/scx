// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/surface/bspline_coincide.rs`
// (pin 22ba5d37ce, new at #4547), which has no upstream: Stage 2 of
// `certify_bspline_coincidence_inner` (`propose_subpatch_maps`, `map_from_jacobians`,
// `refine_and_snap_map`, `snap_to_knot`, `push_unique_map`, `point_in_piece_box_and_normal`,
// `derivative_hull_vectors`, `newton_on_piece`, `newton_on_piece_from`, `find_piece_at`,
// `cell_bounds`, `net_bounds_with`,
// `SurfaceNet::eval_with_derivs`) and of `exact_verify.rs` (`ExactAffineMap::from_f64_map`,
// `ExactAffineMap::rationalize_f64_map`, `rationalize_f64`).
// Changes: the floating Bézier pieces are `crate::bezier::patches` of the surface (scx's
// blossomed pieces; the pin decomposes by floating Boehm insertion), put in the pin's order
// (`v` spans outer); their error bounds are not read here, as the pin's proposals do not read
// theirs. A piece is `Piece`, the net `Pieces`; each piece keeps its box (the pin's cached
// `box_a`/`box_b`, which it passes in once P8 asks).
// Written here: `Pieces::of`.
//! Stage 2 of the coincidence certificate: axis-aligned affine sub-patch maps proposed in
//! floating point (the pin's `propose_subpatch_maps`). A proposal proves nothing: every map
//! goes through the exact check ([`super::exact_certify_with_map`]) as Stage 1's do.
//!
//! Probe points of one surface are inverted onto the other's pieces by Gauss-Newton (pieces
//! whose padded box holds the point and whose normal cone admits its normal only), and the
//! two tangent frames there give the map's slopes when the parameter Jacobian is diagonal or
//! anti-diagonal. The slopes are then re-read from two inversions across the overlap, and
//! ends that land within `1e-10` of a knot are snapped onto it.

use super::{
    AffineMap, ExactAffineMap, bern_product_ratios, cross3, eval_bez_cell, exact, norm3, scale3,
    try_vec,
};
use crate::bezier::{Patch, patch_on, patches};
use crate::{NurbsSurface, ParamAxis};
use scx_num::rational::Rational;
use scx_num::vector2d::Point2;

/// Maximum Gauss-Newton iterations when proposing a sub-patch affine candidate (the pin's
/// `MAX_NEWTON_ITERS`).
const MAX_NEWTON_ITERS: usize = 40;

/// Maximum candidate affine maps checked in Stage 2 (the pin's `MAX_STAGE2_CANDIDATES`).
const MAX_STAGE2_CANDIDATES: usize = 24;

/// The nine probe fractions of each domain (the pin's).
const PROBES: [(f64, f64); 9] = [
    (0.5, 0.5),
    (0.25, 0.25),
    (0.75, 0.25),
    (0.25, 0.75),
    (0.75, 0.75),
    (0.05, 0.5),
    (0.95, 0.5),
    (0.5, 0.05),
    (0.5, 0.95),
];

/// A rational Bézier piece over `[u0, u1] x [v0, v1]` (the pin's `BezCell`, its points only):
/// homogeneous points `(w x, w y, w z, w)`, `(i, j)` at `i (dv + 1) + j`, and its box.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub(super) u0: f64,
    pub(super) u1: f64,
    pub(super) v0: f64,
    pub(super) v1: f64,
    pub(super) du: usize,
    pub(super) dv: usize,
    pub(super) c: Vec<[f64; 4]>,
    /// `[lo x, lo y, lo z, hi x, hi y, hi z]` of the Cartesian points (the pin's `cell_bounds`).
    pub(super) bounds: [f64; 6],
}

/// A surface's floating Bézier pieces as Stage 2 reads them (the pin's `SurfaceNet` without
/// its exact data).
#[derive(Clone, Debug)]
pub(super) struct Pieces {
    pub(super) domain: [f64; 4],
    pub(super) u_knots: Vec<f64>,
    pub(super) v_knots: Vec<f64>,
    pub(super) cells: Vec<Piece>,
    /// The box of every piece and the largest magnitude of a coordinate (the pin's
    /// `net_bounds`).
    bounds: [f64; 6],
    mag: f64,
}

impl Pieces {
    /// The pieces of `s` over `domain` (the net's own), `v` spans outer as the pin's
    /// `SurfaceNet::from_nurb` lists them. `None` where a piece has no finite box or no
    /// positive weights (the pin then has no boxes and runs no Stage 2).
    pub(super) fn of(s: &NurbsSurface<3>, domain: [f64; 4]) -> Option<Self> {
        let spans = |t: &[f64]| {
            t.windows(2)
                .filter(|w| matches!(w, [x, y] if x < y))
                .count()
        };
        let expected = spans(s.knots(ParamAxis::U)).checked_mul(spans(s.knots(ParamAxis::V)))?;
        Self::of_patches(s, domain, expected, patches(s))
    }

    /// The pieces of `s` over the box `[u0, u1, v0, v1]` inside its knots' domain, broken
    /// also at `extra` (`u` values, `v` values, each sorted; those not strictly inside a span
    /// are ignored): each span pair meeting the box with width, cut to the box and at the
    /// extra breaks ([`patch_on`] at the exact ends, so a break is the surface's own, not a
    /// knot inserted into a rounded net; its points' error bounds are not read here, as in
    /// [`Pieces::of`]). The box is then the domain. `None` for a box not finite, with no width
    /// or past the knots' domain, and as [`Pieces::of`].
    pub(super) fn over(
        s: &NurbsSurface<3>,
        [u0, u1, v0, v1]: [f64; 4],
        extra: [&[f64]; 2],
    ) -> Option<Self> {
        let meeting = |axis: ParamAxis, lo: f64, hi: f64, extra: &[f64]| {
            let (t, p) = (s.knots(axis), s.degree(axis));
            let count = t.len().checked_sub(p + 1)?;
            let (first, last) = (*t.get(p)?, *t.get(count)?);
            if !(lo.is_finite() && hi.is_finite() && first <= lo && lo < hi && hi <= last) {
                return None;
            }
            let mut out: Vec<(usize, f64, f64)> = Vec::new();
            for i in p..count {
                let (a, b) = (*t.get(i)?, *t.get(i + 1)?);
                let (a, b) = (a.max(lo), b.min(hi));
                if a >= b {
                    continue;
                }
                let mut from = a;
                for &x in extra.iter().filter(|&&x| a < x && x < b) {
                    if from < x {
                        out.push((i, from, x));
                        from = x;
                    }
                }
                out.push((i, from, b));
            }
            Some(out)
        };
        let (us, vs) = (
            meeting(ParamAxis::U, u0, u1, extra[0])?,
            meeting(ParamAxis::V, v0, v1, extra[1])?,
        );
        let expected = us.len().checked_mul(vs.len())?;
        let mut cut = try_vec(expected)?;
        for &(su, a, b) in &us {
            for &(sv, c, d) in &vs {
                cut.push(patch_on(s, su, sv, Point2::new(a, c), Point2::new(b, d))?);
            }
        }
        Self::of_patches(s, [u0, u1, v0, v1], expected, cut)
    }

    /// The pieces of `s` from its patches `cut` over `domain`, `expected` of them.
    fn of_patches(
        s: &NurbsSurface<3>,
        domain: [f64; 4],
        expected: usize,
        cut: Vec<Patch>,
    ) -> Option<Self> {
        let (u_knots, v_knots) = (
            s.knots(ParamAxis::U).to_vec(),
            s.knots(ParamAxis::V).to_vec(),
        );
        let mut pieces = try_vec(expected)?;
        for p in cut {
            let c: Vec<[f64; 4]> = p.net.iter().map(|(h, _)| *h).collect();
            let bounds = cell_bounds(&c)?;
            pieces.push(Piece {
                u0: p.lo.x,
                u1: p.hi.x,
                v0: p.lo.y,
                v1: p.hi.y,
                du: p.degrees.0,
                dv: p.degrees.1,
                c,
                bounds: bounds.0,
            });
        }
        if pieces.len() != expected {
            return None;
        }
        pieces.sort_by(|a, b| a.v0.total_cmp(&b.v0).then(a.u0.total_cmp(&b.u0)));
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut mag = 0.0_f64;
        for p in &pieces {
            let b = p.bounds;
            for (k, (l, h)) in lo.iter_mut().zip(hi.iter_mut()).enumerate() {
                *l = l.min(b.get(k).copied().unwrap_or(f64::NAN));
                *h = h.max(b.get(k + 3).copied().unwrap_or(f64::NAN));
            }
            mag = mag.max(b.iter().fold(0.0_f64, |m, x| m.max(x.abs())));
        }
        lo[0].is_finite().then(|| Self {
            domain,
            u_knots,
            v_knots,
            cells: pieces,
            bounds: [lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]],
            mag,
        })
    }

    /// The box of every piece and the largest magnitude of a coordinate.
    pub(super) const fn bounds(&self) -> ([f64; 6], f64) {
        (self.bounds, self.mag)
    }

    /// `(point, dS/du, dS/dv)` at `(u, v)` (the pin's `SurfaceNet::eval_with_derivs`).
    pub(super) fn eval_with_derivs(
        &self,
        u: f64,
        v: f64,
    ) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
        let piece = find_piece_at(&self.cells, u, v)?;
        let (du, dv) = (piece.u1 - piece.u0, piece.v1 - piece.v0);
        if !(du > 0.0 && dv > 0.0) {
            return None;
        }
        let s = ((u - piece.u0) / du).clamp(0.0, 1.0);
        let t = ((v - piece.v0) / dv).clamp(0.0, 1.0);
        let (p, ds, dt) = eval_piece(piece, s, t)?;
        Some((p, scale3(ds, 1.0 / du), scale3(dt, 1.0 / dv)))
    }
}

/// The box and largest magnitude of the Cartesian points of `c` (the pin's `cell_bounds`).
fn cell_bounds(c: &[[f64; 4]]) -> Option<([f64; 6], f64)> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut mag = 0.0_f64;
    for h in c {
        if !(h[3].is_finite() && h[3] > 0.0) {
            return None;
        }
        let inv_w = 1.0 / h[3];
        for ((l, u), &hc) in lo.iter_mut().zip(hi.iter_mut()).zip(h.iter().take(3)) {
            let x = hc * inv_w;
            if !x.is_finite() {
                return None;
            }
            *l = l.min(x);
            *u = u.max(x);
            mag = mag.max(x.abs());
        }
    }
    lo[0]
        .is_finite()
        .then_some(([lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]], mag))
}

/// Proposes axis-aligned affine sub-patch maps `A -> B` (the pin's `propose_subpatch_maps`):
/// probe points of `B` inverted onto `A`'s pieces, then probe points of `A` onto `B`'s, each
/// inversion read into a map by [`map_from_jacobians`] and refined by
/// [`refine_and_snap_map`]; at most [`MAX_STAGE2_CANDIDATES`], duplicates dropped. A proposal
/// proves nothing.
///
/// perf: up to 9 probes times each side's pieces whose box and normal cone admit the probe,
/// each a Gauss-Newton inversion of at most 40 steps, then four more inversions to refine
/// a map; the pin's work, run where Stage 1 certified nothing.
pub(super) fn propose_subpatch_maps(a: &Pieces, b: &Pieces, mag: f64, pad: f64) -> Vec<AffineMap> {
    let mut out = Vec::new();
    let pt_tol = 1e-8 * mag.max(1.0);
    // Direction 1: probe points of B inverted onto A (B inside A, and overlaps).
    probe_onto(b, a, pt_tol, pad, &mut out, |q, at| {
        let ((s, t), (bs, bt)) = q;
        let ((u, v), (au, av)) = at;
        map_from_jacobians((u, v), (s, t), (au, av), (bs, bt))
            .map(|m| refine_and_snap_map(a, b, m, pt_tol))
    });
    // Direction 2: probe points of A inverted onto B (A inside B).
    probe_onto(a, b, pt_tol, pad, &mut out, |q, at| {
        let ((u, v), (au, av)) = q;
        let ((s, t), (bs, bt)) = at;
        map_from_jacobians((u, v), (s, t), (au, av), (bs, bt))
            .map(|m| refine_and_snap_map(a, b, m, pt_tol))
    });
    out
}

/// A parameter pair and the two partial derivatives there.
type Frame = ((f64, f64), ([f64; 3], [f64; 3]));

/// The probes of `from` inverted onto each admitting piece of `onto`, each pair of frames
/// (`from`'s, `onto`'s) read into a map by `read` and pushed unless a duplicate (one
/// direction of the pin's `propose_subpatch_maps`).
fn probe_onto(
    from: &Pieces,
    onto: &Pieces,
    pt_tol: f64,
    pad: f64,
    out: &mut Vec<AffineMap>,
    read: impl Fn(Frame, Frame) -> Option<AffineMap>,
) {
    for &(fs, ft) in &PROBES {
        if out.len() >= MAX_STAGE2_CANDIDATES {
            break;
        }
        let s = from.domain[0] + fs * (from.domain[1] - from.domain[0]);
        let t = from.domain[2] + ft * (from.domain[3] - from.domain[2]);
        let Some((p, ds, dt)) = from.eval_with_derivs(s, t) else {
            continue;
        };
        let n = cross3(ds, dt);
        let n_len = norm3(n);
        let max_d = norm3(ds).max(norm3(dt));
        if !n_len.is_finite() || n_len <= 1e-12 * max_d * max_d {
            continue;
        }
        let n_unit = scale3(n, 1.0 / n_len);
        for piece in &onto.cells {
            if out.len() >= MAX_STAGE2_CANDIDATES {
                break;
            }
            if !point_in_piece_box_and_normal(piece, p, n_unit, pad) {
                continue;
            }
            let Some((x, y)) = newton_on_piece(piece, p, pt_tol) else {
                continue;
            };
            let Some((_, dx, dy)) = onto.eval_with_derivs(x, y) else {
                continue;
            };
            if let Some(m) = read(((s, t), (ds, dt)), ((x, y), (dx, dy))) {
                push_unique_map(out, m);
            }
        }
    }
}

/// Solves `J_B M = J_A` for the 2x2 parameter Jacobian `M` and reads an axis-aligned map
/// where `M` is diagonal (`swap_uv = false`) or anti-diagonal (`swap_uv = true`) (the pin's
/// `map_from_jacobians`). `None` where `B`'s frame is degenerate, the tangent planes differ,
/// or `M` is neither.
fn map_from_jacobians(
    (u_star, v_star): (f64, f64),
    (s_star, t_star): (f64, f64),
    (au_vec, av_vec): ([f64; 3], [f64; 3]),
    (bs, bt): ([f64; 3], [f64; 3]),
) -> Option<AffineMap> {
    let g00 = dot3(bs, bs);
    let g01 = dot3(bs, bt);
    let g11 = dot3(bt, bt);
    let det = g00 * g11 - g01 * g01;
    if !(det.is_finite() && det > 1e-24 * g00 * g11) {
        return None;
    }
    let inv_det = 1.0 / det;
    let solve_col = |rhs: [f64; 3]| -> (f64, f64) {
        let r0 = dot3(bs, rhs);
        let r1 = dot3(bt, rhs);
        (
            (g11 * r0 - g01 * r1) * inv_det,
            (-g01 * r0 + g00 * r1) * inv_det,
        )
    };
    // Column 0 of M = d(s, t)/du; column 1 of M = d(s, t)/dv.
    let (m00, m10) = solve_col(au_vec);
    let (m01, m11) = solve_col(av_vec);

    // Tangent-plane agreement: J_B M must reproduce J_A closely.
    let err0 = sub3(add3(scale3(bs, m00), scale3(bt, m10)), au_vec);
    let err1 = sub3(add3(scale3(bs, m01), scale3(bt, m11)), av_vec);
    let norm_a = (dot3(au_vec, au_vec) + dot3(av_vec, av_vec)).sqrt();
    let norm_err = (dot3(err0, err0) + dot3(err1, err1)).sqrt();
    if !(norm_a > 0.0 && norm_err <= 1e-5 * norm_a) {
        return None;
    }

    let diag = m00.abs() + m11.abs();
    let anti = m01.abs() + m10.abs();
    if anti <= 1e-4 * diag && m00.abs() > 1e-12 && m11.abs() > 1e-12 {
        return Some(AffineMap {
            swap_uv: false,
            au: m00,
            bu: s_star - m00 * u_star,
            av: m11,
            bv: t_star - m11 * v_star,
        });
    }
    if diag <= 1e-4 * anti && m01.abs() > 1e-12 && m10.abs() > 1e-12 {
        return Some(AffineMap {
            swap_uv: true,
            au: m10,
            bu: t_star - m10 * u_star,
            av: m01,
            bv: s_star - m01 * v_star,
        });
    }
    None
}

/// Refines a proposed map (the pin's `refine_and_snap_map`): the slopes and offsets re-read
/// from two inversions across the overlap on each axis, then the pulled-back ends of `B`'s
/// domain snapped onto `A`'s knots where within `1e-10` of the domain width.
fn refine_and_snap_map(a: &Pieces, b: &Pieces, mut map: AffineMap, pt_tol: f64) -> AffineMap {
    if let Some(rect_b) = map.pullback_rect(b.domain) {
        let u0 = a.domain[0].max(rect_b[0]);
        let u1 = a.domain[1].min(rect_b[1]);
        let v0 = a.domain[2].max(rect_b[2]);
        let v1 = a.domain[3].min(rect_b[3]);
        if u1 > u0 && v1 > v0 {
            let vm = 0.5 * (v0 + v1);
            let um = 0.5 * (u0 + u1);
            let u_l = u0 + 0.25 * (u1 - u0);
            let u_r = u0 + 0.75 * (u1 - u0);
            let v_b = v0 + 0.25 * (v1 - v0);
            let v_t = v0 + 0.75 * (v1 - v0);
            let orig = map;
            let invert_a_at_b = |u_guess: f64, v_guess: f64| -> Option<(f64, f64)> {
                let (sb, tb) = orig.apply_clamped(u_guess, v_guess, b.domain);
                let (p, _, _) = b.eval_with_derivs(sb, tb)?;
                let pa = find_piece_at(&a.cells, u_guess, v_guess)?;
                newton_on_piece_from(pa, p, u_guess, v_guess, pt_tol)
            };
            if let (Some((ul_a, _)), Some((ur_a, _))) =
                (invert_a_at_b(u_l, vm), invert_a_at_b(u_r, vm))
            {
                let du_a = ur_a - ul_a;
                if du_a.abs() > 1e-12 * (u1 - u0) {
                    let (sl, tl) = orig.apply(u_l, vm);
                    let (sr, tr) = orig.apply(u_r, vm);
                    let (bl, br) = if orig.swap_uv { (tl, tr) } else { (sl, sr) };
                    let au = (br - bl) / du_a;
                    let bu = bl - au * ul_a;
                    if au.is_finite() && bu.is_finite() && au != 0.0 {
                        map.au = au;
                        map.bu = bu;
                    }
                }
            }
            if let (Some((_, vb_a)), Some((_, vt_a))) =
                (invert_a_at_b(um, v_b), invert_a_at_b(um, v_t))
            {
                let dv_a = vt_a - vb_a;
                if dv_a.abs() > 1e-12 * (v1 - v0) {
                    let (sb, tb) = orig.apply(um, v_b);
                    let (st, tt) = orig.apply(um, v_t);
                    let (bb, bt) = if orig.swap_uv { (sb, st) } else { (tb, tt) };
                    let av = (bt - bb) / dv_a;
                    let bv = bb - av * vb_a;
                    if av.is_finite() && bv.is_finite() && av != 0.0 {
                        map.av = av;
                        map.bv = bv;
                    }
                }
            }
        }
    }

    // Snap pulled-back B domain ends onto exact knots of A when within 1e-10 relative.
    let snap_axis = |(b_lo, b_hi): (f64, f64),
                     a_knots: &[f64],
                     a_span: f64,
                     slope: f64,
                     offset: f64|
     -> (f64, f64) {
        let p0 = (b_lo - offset) / slope;
        let p1 = (b_hi - offset) / slope;
        let tol = 1e-10 * a_span.max(1.0);
        let q0 = snap_to_knot(p0, a_knots, tol);
        let q1 = snap_to_knot(p1, a_knots, tol);
        if (q0.to_bits() != p0.to_bits() || q1.to_bits() != p1.to_bits())
            && (q1 - q0).abs() > 1e-12 * a_span
        {
            let new_slope = (b_hi - b_lo) / (q1 - q0);
            let new_offset = b_lo - new_slope * q0;
            if new_slope.is_finite() && new_offset.is_finite() && new_slope != 0.0 {
                return (new_slope, new_offset);
            }
        }
        (slope, offset)
    };
    let (bu_range, bv_range) = if map.swap_uv {
        ((b.domain[2], b.domain[3]), (b.domain[0], b.domain[1]))
    } else {
        ((b.domain[0], b.domain[1]), (b.domain[2], b.domain[3]))
    };
    let (au, bu) = snap_axis(
        bu_range,
        &a.u_knots,
        a.domain[1] - a.domain[0],
        map.au,
        map.bu,
    );
    let (av, bv) = snap_axis(
        bv_range,
        &a.v_knots,
        a.domain[3] - a.domain[2],
        map.av,
        map.bv,
    );
    AffineMap {
        swap_uv: map.swap_uv,
        au,
        bu,
        av,
        bv,
    }
}

/// The knot nearest `x` within `tol` (the first of equals), else `x` (the pin's
/// `snap_to_knot`).
fn snap_to_knot(x: f64, knots: &[f64], tol: f64) -> f64 {
    let mut best = x;
    let mut best_d = tol;
    for &k in knots {
        let d = (x - k).abs();
        if d < best_d {
            best_d = d;
            best = k;
        }
    }
    best
}

/// Pushes `cand` unless a map within `1e-10` relative on every coefficient is already listed
/// (the pin's `push_unique_map`).
fn push_unique_map(list: &mut Vec<AffineMap>, cand: AffineMap) {
    let dup = list.iter().any(|m| {
        m.swap_uv == cand.swap_uv
            && (m.au - cand.au).abs() <= 1e-10 * m.au.abs().max(1.0)
            && (m.bu - cand.bu).abs() <= 1e-10 * m.bu.abs().max(1.0)
            && (m.av - cand.av).abs() <= 1e-10 * m.av.abs().max(1.0)
            && (m.bv - cand.bv).abs() <= 1e-10 * m.bv.abs().max(1.0)
    });
    if !dup {
        list.push(cand);
    }
}

/// Whether `p` lies in `piece`'s box padded by `pad` and `+-n_unit` is compatible with the
/// piece's control-net normal cone (the pin's `point_in_piece_box_and_normal`): a filter
/// before Gauss-Newton, admitting wherever the cone cannot be bounded.
fn point_in_piece_box_and_normal(piece: &Piece, p: [f64; 3], n_unit: [f64; 3], pad: f64) -> bool {
    let b = piece.bounds;
    if p[0] < b[0] - pad
        || p[0] > b[3] + pad
        || p[1] < b[1] - pad
        || p[1] > b[4] + pad
        || p[2] < b[2] - pad
        || p[2] > b[5] + pad
    {
        return false;
    }
    let (Some(gu), Some(gv)) = (
        derivative_hull_vectors(piece, 0),
        derivative_hull_vectors(piece, 1),
    ) else {
        return true;
    };
    // The normal cone of the cross products `a x b`: where all lie in an open cone
    // `(axis, min_cos)`, require `|n_unit . axis| >= min_cos - 1e-5`.
    let mut longest = 0.0_f64;
    let mut normals = Vec::new();
    for &u in &gu {
        for &v in &gv {
            let c = cross3(u, v);
            let l = norm3(c);
            if l > longest {
                longest = l;
            }
            normals.push((c, l));
        }
    }
    let tiny = 1e-12 * longest;
    let mut sum = [0.0_f64; 3];
    let mut units = Vec::new();
    for (c, l) in normals {
        if l > tiny {
            let u = scale3(c, 1.0 / l);
            sum = add3(sum, u);
            units.push(u);
        }
    }
    let sl = norm3(sum);
    #[expect(
        clippy::cast_precision_loss,
        reason = "the pin's count of unit normals, small"
    )]
    let count = units.len() as f64;
    if units.is_empty() || !sl.is_finite() || sl <= 1e-12 * count {
        return true;
    }
    let axis = scale3(sum, 1.0 / sl);
    let min_cos = units.iter().fold(1.0_f64, |m, &u| m.min(dot3(u, axis)));
    if !min_cos.is_finite() || min_cos <= 1e-9 {
        return true;
    }
    dot3(n_unit, axis).abs() >= min_cos - 1e-5
}

/// Vectors whose positive conical hull holds every partial derivative `dS/ds` (`dir = 0`)
/// or `dS/dt` (`dir = 1`) of a rational Bézier piece (the pin's `derivative_hull_vectors`):
/// the control differences for a constant weight, else the origin-shifted Bernstein product
/// numerator `W H'_s - W_s H'`.
fn derivative_hull_vectors(piece: &Piece, dir: usize) -> Option<Vec<[f64; 3]>> {
    let c = &piece.c;
    let (du, dv) = (piece.du, piece.dv);
    let w0 = c.first()?[3];
    let rational = c.iter().any(|h| h[3].to_bits() != w0.to_bits());
    let mut out = Vec::new();
    if !rational {
        let inv_w = 1.0 / w0;
        let diff = |a: &[f64; 4], b: &[f64; 4]| {
            [
                (b[0] - a[0]) * inv_w,
                (b[1] - a[1]) * inv_w,
                (b[2] - a[2]) * inv_w,
            ]
        };
        if dir == 0 {
            for i in 0..du {
                for j in 0..=dv {
                    out.push(diff(
                        c.get(i * (dv + 1) + j)?,
                        c.get((i + 1) * (dv + 1) + j)?,
                    ));
                }
            }
        } else {
            for i in 0..=du {
                for j in 0..dv {
                    out.push(diff(c.get(i * (dv + 1) + j)?, c.get(i * (dv + 1) + j + 1)?));
                }
            }
        }
        return Some(out);
    }

    // Rational numerator `W dH' - dW H'` with origin shift `H' = H - O W`.
    let first = c.first()?;
    let origin = [first[0] / w0, first[1] / w0, first[2] / w0];
    let shifted: Vec<[f64; 4]> = c
        .iter()
        .map(|h| {
            [
                h[0] - origin[0] * h[3],
                h[1] - origin[1] * h[3],
                h[2] - origin[2] * h[3],
                h[3],
            ]
        })
        .collect();
    let (n_du, n_dv) = if dir == 0 {
        (du.checked_sub(1)?, dv)
    } else {
        (du, dv.checked_sub(1)?)
    };
    let mut dh: Vec<[f64; 4]> = Vec::new();
    for i in 0..=n_du {
        for j in 0..=n_dv {
            let a = shifted.get(i * (dv + 1) + j)?;
            let b = if dir == 0 {
                shifted.get((i + 1) * (dv + 1) + j)?
            } else {
                shifted.get(i * (dv + 1) + j + 1)?
            };
            dh.push([b[0] - a[0], b[1] - a[1], b[2] - a[2], b[3] - a[3]]);
        }
    }
    let ru = bern_product_ratios(du, n_du)?;
    let rv = bern_product_ratios(dv, n_dv)?;
    let out_du = du + n_du;
    let out_dv = dv + n_dv;
    let mut acc = vec![[0.0_f64; 3]; (out_du + 1).checked_mul(out_dv + 1)?];
    for i in 0..=du {
        for m in 0..=n_du {
            let fac_u = ru.get(i * (n_du + 1) + m)?.nearest;
            for j in 0..=dv {
                let h = *shifted.get(i * (dv + 1) + j)?;
                for n in 0..=n_dv {
                    let d = *dh.get(m * (n_dv + 1) + n)?;
                    let fac = fac_u * rv.get(j * (n_dv + 1) + n)?.nearest;
                    let idx = (i + m) * (out_dv + 1) + (j + n);
                    if let Some(slot) = acc.get_mut(idx) {
                        slot[0] += fac * (h[3] * d[0] - d[3] * h[0]);
                        slot[1] += fac * (h[3] * d[1] - d[3] * h[1]);
                        slot[2] += fac * (h[3] * d[2] - d[3] * h[2]);
                    }
                }
            }
        }
    }
    Some(acc)
}

/// Gauss-Newton inversion of `p` onto `piece` from its middle (the pin's `newton_on_piece`).
pub(super) fn newton_on_piece(piece: &Piece, p: [f64; 3], pt_tol: f64) -> Option<(f64, f64)> {
    let u0 = 0.5 * (piece.u0 + piece.u1);
    let v0 = 0.5 * (piece.v0 + piece.v1);
    newton_on_piece_from(piece, p, u0, v0, pt_tol)
}

/// Gauss-Newton inversion of `p` onto `piece` from `(u_init, v_init)` (the pin's
/// `newton_on_piece_from`): `None` where a step leaves the piece by more than `0.05`, the
/// frame degenerates, or the foot is farther than `pt_tol` from `p`.
pub(super) fn newton_on_piece_from(
    piece: &Piece,
    p: [f64; 3],
    u_init: f64,
    v_init: f64,
    pt_tol: f64,
) -> Option<(f64, f64)> {
    let (du, dv) = (piece.u1 - piece.u0, piece.v1 - piece.v0);
    if !(du > 0.0 && dv > 0.0) {
        return None;
    }
    let mut s = ((u_init - piece.u0) / du).clamp(0.0, 1.0);
    let mut t = ((v_init - piece.v0) / dv).clamp(0.0, 1.0);
    for _ in 0..MAX_NEWTON_ITERS {
        let (q, ds, dt) = eval_piece(piece, s, t)?;
        let res = sub3(p, q);
        let g00 = dot3(ds, ds);
        let g01 = dot3(ds, dt);
        let g11 = dot3(dt, dt);
        let damp = 1e-24 * (g00 + g11);
        let a00 = g00 + damp;
        let a11 = g11 + damp;
        let det = a00 * a11 - g01 * g01;
        if !(det.is_finite() && det > 0.0) {
            return None;
        }
        let r0 = dot3(ds, res);
        let r1 = dot3(dt, res);
        let step_s = (a11 * r0 - g01 * r1) / det;
        let step_t = (-g01 * r0 + a00 * r1) / det;
        s += step_s;
        t += step_t;
        if !(s.is_finite()
            && t.is_finite()
            && (-0.05..=1.05).contains(&s)
            && (-0.05..=1.05).contains(&t))
        {
            return None;
        }
        if step_s.abs().max(step_t.abs()) < 1e-15 {
            break;
        }
    }
    if !(-1e-9..=1.0 + 1e-9).contains(&s) || !(-1e-9..=1.0 + 1e-9).contains(&t) {
        return None;
    }
    let s = s.clamp(0.0, 1.0);
    let t = t.clamp(0.0, 1.0);
    let (q, _, _) = eval_piece(piece, s, t)?;
    (norm3(sub3(q, p)) <= pt_tol).then_some((piece.u0 + s * du, piece.v0 + t * dv))
}

/// The first piece whose closed rectangle holds `(u, v)`, else the nearest (`1`-ulp drift
/// at a boundary) (the pin's `find_piece_at`).
pub(super) fn find_piece_at(pieces: &[Piece], u: f64, v: f64) -> Option<&Piece> {
    if let Some(p) = pieces
        .iter()
        .find(|p| p.u0 <= u && u <= p.u1 && p.v0 <= v && v <= p.v1)
    {
        return Some(p);
    }
    let mut best: Option<(&Piece, f64)> = None;
    for p in pieces {
        let du = (p.u0 - u).max(u - p.u1).max(0.0);
        let dv = (p.v0 - v).max(v - p.v1).max(0.0);
        let d = du + dv;
        match best {
            Some((_, bd)) if d >= bd => {}
            _ => best = Some((p, d)),
        }
    }
    best.map(|(p, _)| p)
}

/// `(point, dS/ds, dS/dt)` of a piece at local `(s, t)` in `[0, 1]^2` (the pin's
/// `eval_bez_cell`).
pub(super) fn eval_piece(piece: &Piece, s: f64, t: f64) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    eval_bez_cell(piece.du, piece.dv, &piece.c, s, t)
}

/// The proposal's coefficients exactly as rounded (the pin's `ExactAffineMap::from_f64_map`).
pub(super) fn exact_map(map: &AffineMap) -> Option<ExactAffineMap> {
    let m = ExactAffineMap {
        swap_uv: map.swap_uv,
        au: exact(map.au)?,
        bu: exact(map.bu)?,
        av: exact(map.av)?,
        bv: exact(map.bv)?,
    };
    (!m.au.is_zero() && !m.av.is_zero()).then_some(m)
}

/// The proposal's coefficients recovered as small-denominator fractions where they lie within
/// `1e-11` of one (`-1`, `2`, `1/3`), else exactly as rounded (the pin's
/// `ExactAffineMap::rationalize_f64_map`). Untrusted: the map still goes through the exact
/// check.
pub(super) fn rationalized_map(map: &AffineMap) -> Option<ExactAffineMap> {
    let r = |x: f64| rationalize_f64(x, 10_000, 1e-11).or_else(|| exact(x));
    let m = ExactAffineMap {
        swap_uv: map.swap_uv,
        au: r(map.au)?,
        bu: r(map.bu)?,
        av: r(map.av)?,
        bv: r(map.bv)?,
    };
    (!m.au.is_zero() && !m.av.is_zero()).then_some(m)
}

/// The continued-fraction convergent of `x` with denominator at most `max_den` first within
/// `rel_tol max(|x|, 1)` of it (the pin's `rationalize_f64`); `None` where none is, or `|x|`
/// lies outside `[1e-9, 1e9]`.
fn rationalize_f64(x: f64, max_den: u64, rel_tol: f64) -> Option<Rational> {
    if !x.is_finite() {
        return None;
    }
    if x == 0.0 {
        return Some(Rational::zero());
    }
    let neg = x < 0.0;
    let ax = x.abs();
    if !(1e-9..=1e9).contains(&ax) {
        return None;
    }
    let mut r = ax;
    let (mut p0, mut q0) = (0_u128, 1_u128);
    let (mut p1, mut q1) = (1_u128, 0_u128);
    let max_d = u128::from(max_den);
    for _ in 0..20 {
        let a = r.floor();
        if !a.is_finite() || a < 0.0 || a > 1e12 {
            break;
        }
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "a whole number in [0, 1e12], as the pin casts it"
        )]
        let ai = a as u128;
        let p2 = ai.checked_mul(p1)?.checked_add(p0)?;
        let q2 = ai.checked_mul(q1)?.checked_add(q0)?;
        if q2 > max_d {
            break;
        }
        (p0, q0) = (p1, q1);
        (p1, q1) = (p2, q2);
        #[expect(
            clippy::cast_precision_loss,
            reason = "the pin's rounded convergent, only compared"
        )]
        let approx = (p1 as f64) / (q1 as f64);
        if (approx - ax).abs() <= rel_tol * ax.max(1.0) {
            let val = Rational::from_u128(p1).checked_div(&Rational::from_u128(q1))?;
            return Some(if neg { val.negated() } else { val });
        }
        let rem = r - a;
        if rem <= 1e-14 {
            break;
        }
        r = 1.0 / rem;
    }
    None
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
