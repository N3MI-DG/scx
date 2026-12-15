// Written for solidcorex. Apache-2.0.
//! The offset of a net base read on the base's Bézier patches, made once (row PF4462): the pin's
//! `PatchEval` (`offset/construction/sheets.rs`), which its sampled fit (`sampled_offset`)
//! reads every sample on. [`crate::approximate_deferred`] reads the offset at 49 points of each
//! cell of every round of its fit; through the base's B-spline (`base_eval`, a span search and
//! its basis at each point, in dual numbers) that was two thirds of the fit. Here each point is
//! one patch's Bernstein sums of its point and two first partials. The same point and normal
//! as [`super::Def::eval`] reads, rounded differently: an `f64` read for the deferred fit's
//! samples only (`SurfaceFn::eval_f64`), never an enclosure.

use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::bezier::patches;

/// One Bézier patch of the base: its uv box and its homogeneous points `(w P, w)`, row `i`
/// along `u`, index `i (q + 1) + j`.
struct Piece {
    lo: [f64; 2],
    hi: [f64; 2],
    net: Vec<[f64; 4]>,
}

/// A net base's patches by span, `u` span first (`u` span `i`, `v` span `j` at `i nv + j`).
pub(super) struct Patches {
    degrees: (usize, usize),
    u: Vec<f64>,
    v: Vec<f64>,
    pieces: Vec<Option<Piece>>,
}

/// The Bernstein values of degree `n` (at most 7) at `s`, and their derivatives.
fn bernstein(n: usize, s: f64) -> ([f64; 8], [f64; 8]) {
    // degree n - 1 first, for the derivatives: B'_i = n (B^(n-1)_(i-1) - B^(n-1)_i)
    let r = 1.0 - s;
    let mut low = [0.0_f64; 8];
    low[0] = 1.0;
    for k in 1..n {
        let mut carry = 0.0;
        for x in low.iter_mut().take(k) {
            let was = *x;
            *x = carry + r * was;
            carry = s * was;
        }
        if let Some(x) = low.get_mut(k) {
            *x = carry;
        }
    }
    #[allow(clippy::cast_precision_loss)] // a degree
    let nf = n as f64;
    let (mut b, mut db) = ([0.0_f64; 8], [0.0_f64; 8]);
    let mut before = 0.0;
    for (i, (bi, dbi)) in b.iter_mut().zip(db.iter_mut()).take(n + 1).enumerate() {
        let here = if i == n {
            0.0
        } else {
            low.get(i).copied().unwrap_or(0.0)
        };
        *dbi = nf * (before - here);
        *bi = if n == 0 { 1.0 } else { r * here + s * before };
        before = here;
    }
    (b, db)
}

impl Patches {
    /// The patches of `net`, `None` past degree 7 or where a patch has none.
    pub(super) fn of(net: &NurbsSurface<3>) -> Option<Self> {
        let all = patches(net);
        let first = all.first()?;
        let degrees = first.degrees;
        if degrees.0 > 7 || degrees.1 > 7 {
            return None;
        }
        let mut u: Vec<f64> = all.iter().map(|p| p.lo.x).collect();
        let mut v: Vec<f64> = all.iter().map(|p| p.lo.y).collect();
        for x in [&mut u, &mut v] {
            x.sort_by(f64::total_cmp);
            x.dedup();
        }
        let (nu, nv) = (u.len(), v.len());
        let mut pieces: Vec<Option<Piece>> = (0..nu * nv).map(|_| None).collect();
        for p in all {
            let i = u.partition_point(|&x| x < p.lo.x);
            let j = v.partition_point(|&x| x < p.lo.y);
            let slot = pieces.get_mut(i * nv + j)?;
            *slot = Some(Piece {
                lo: [p.lo.x, p.lo.y],
                hi: [p.hi.x, p.hi.y],
                net: p.net.iter().map(|(h, _)| *h).collect(),
            });
        }
        Some(Self {
            degrees,
            u,
            v,
            pieces,
        })
    }

    /// The point and the unnormalised normal `S_u x S_v` at `(u, v)`, on the patch above a
    /// break (`Approach::Above`); `None` outside the patches or where the weight vanishes.
    pub(super) fn point_normal(&self, uu: f64, vv: f64) -> Option<([f64; 3], [f64; 3])> {
        let i = self.u.partition_point(|&x| x <= uu).checked_sub(1)?;
        let j = self.v.partition_point(|&x| x <= vv).checked_sub(1)?;
        let piece = self.pieces.get(i * self.v.len() + j)?.as_ref()?;
        let ([u0, v0], [u1, v1]) = (piece.lo, piece.hi);
        if !(uu <= u1 && vv <= v1) {
            return None;
        }
        let (p, q) = self.degrees;
        let s = (uu - u0) / (u1 - u0);
        let t = (vv - v0) / (v1 - v0);
        let (bu, dbu) = bernstein(p, s);
        let (bv, dbv) = bernstein(q, t);
        let (mut h, mut hs, mut ht) = ([0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4]);
        let mut rows = piece.net.chunks_exact(q + 1);
        for (&ba, &da) in bu.iter().zip(&dbu).take(p + 1) {
            // the row's sums along v: the point's and its v partial's
            let (mut r, mut rt) = ([0.0_f64; 4], [0.0_f64; 4]);
            for (c, (&bb, &db)) in rows.next()?.iter().zip(bv.iter().zip(&dbv)) {
                for ((rk, rtk), &ck) in r.iter_mut().zip(rt.iter_mut()).zip(c) {
                    *rk += bb * ck;
                    *rtk += db * ck;
                }
            }
            for (((hk, hsk), htk), (&rk, &rtk)) in h
                .iter_mut()
                .zip(hs.iter_mut())
                .zip(ht.iter_mut())
                .zip(r.iter().zip(&rt))
            {
                *hk += ba * rk;
                *hsk += da * rk;
                *htk += ba * rtk;
            }
        }
        let [hx, hy, hz, w] = h;
        if w == 0.0 || !w.is_finite() {
            return None;
        }
        let x = [hx / w, hy / w, hz / w];
        // (w S)_s = w_s S + w S_s; the patch's s and t are u and v scaled by positive widths,
        // which the normal's direction does not see
        let part = |d: [f64; 4]| {
            let [a, b, c, dw] = d;
            [
                (a - x[0] * dw) / w,
                (b - x[1] * dw) / w,
                (c - x[2] * dw) / w,
            ]
        };
        let ([sx, sy, sz], [tx, ty, tz]) = (part(hs), part(ht));
        let m = [sy * tz - sz * ty, sz * tx - sx * tz, sx * ty - sy * tx];
        Some((x, m))
    }
}
