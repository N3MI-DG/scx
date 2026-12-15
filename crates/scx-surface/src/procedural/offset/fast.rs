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

/// One Bézier patch of the base: its homogeneous points `(w P, w)`, row `i` along `u`, index
/// `i (q + 1) + j`; its uv box is its spans' (`Patches::u`, `u_hi`, `v`, `v_hi`).
struct Piece {
    net: Vec<[f64; 4]>,
}

/// A net base's patches by span, `u` span first (`u` span `i`, `v` span `j` at `i nv + j`).
pub(super) struct Patches {
    degrees: (usize, usize),
    u: Vec<f64>,
    v: Vec<f64>,
    /// The upper end of each `u` (`v`) span, every patch of it having that end.
    u_hi: Vec<f64>,
    v_hi: Vec<f64>,
    pieces: Vec<Option<Piece>>,
}

/// A parameter read along one direction: its span and the Bernstein values (and derivatives)
/// of its place in the span's patches.
struct Along {
    span: usize,
    b: [f64; 8],
    db: [f64; 8],
}

/// [`Along`] at `x` over the spans starting at `lo` and ending at `hi`, on the span above a
/// break; `None` outside them.
fn along(lo: &[f64], hi: &[f64], degree: usize, x: f64) -> Option<Along> {
    let span = lo.partition_point(|&t| t <= x).checked_sub(1)?;
    let (a, b) = (*lo.get(span)?, *hi.get(span)?);
    if x > b || x.is_nan() {
        return None;
    }
    let (b, db) = bernstein(degree, (x - a) / (b - a));
    Some(Along { span, b, db })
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
        let (mut u_hi, mut v_hi) = (vec![f64::NAN; nu], vec![f64::NAN; nv]);
        for p in all {
            let i = u.partition_point(|&x| x < p.lo.x);
            let j = v.partition_point(|&x| x < p.lo.y);
            // every patch of a span ends where the span does
            for (end, at) in [(u_hi.get_mut(i)?, p.hi.x), (v_hi.get_mut(j)?, p.hi.y)] {
                if end.is_nan() {
                    *end = at;
                } else if end.to_bits() != at.to_bits() {
                    return None;
                }
            }
            let slot = pieces.get_mut(i * nv + j)?;
            *slot = Some(Piece {
                net: p.net.iter().map(|(h, _)| *h).collect(),
            });
        }
        Some(Self {
            degrees,
            u,
            v,
            u_hi,
            v_hi,
            pieces,
        })
    }

    /// [`Self::point_normal`] at each point of the grid `us x vs`, row by row: the same
    /// values, each direction's Bernstein values made once a parameter (row PF4513).
    pub(super) fn grid_point_normals(
        &self,
        us: &[f64],
        vs: &[f64],
    ) -> Vec<Option<([f64; 3], [f64; 3])>> {
        let (p, q) = self.degrees;
        let at_v: Vec<Option<Along>> = vs
            .iter()
            .map(|&x| along(&self.v, &self.v_hi, q, x))
            .collect();
        let mut out = Vec::with_capacity(us.len() * vs.len());
        for &x in us {
            let a = along(&self.u, &self.u_hi, p, x);
            out.extend(at_v.iter().map(|b| self.at(a.as_ref()?, b.as_ref()?)));
        }
        out
    }

    /// The point and the unnormalised normal `S_u x S_v` at `(u, v)`, on the patch above a
    /// break (`Approach::Above`); `None` outside the patches or where the weight vanishes.
    pub(super) fn point_normal(&self, uu: f64, vv: f64) -> Option<([f64; 3], [f64; 3])> {
        let (p, q) = self.degrees;
        let a = along(&self.u, &self.u_hi, p, uu)?;
        let b = along(&self.v, &self.v_hi, q, vv)?;
        self.at(&a, &b)
    }

    /// The point and the unnormalised normal on the patch of `a`'s and `b`'s spans.
    fn at(&self, a: &Along, b: &Along) -> Option<([f64; 3], [f64; 3])> {
        let piece = self.pieces.get(a.span * self.v.len() + b.span)?.as_ref()?;
        let (p, q) = self.degrees;
        let (bu, dbu, bv, dbv) = (&a.b, &a.db, &b.b, &b.db);
        let (mut h, mut hs, mut ht) = ([0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4]);
        let mut rows = piece.net.chunks_exact(q + 1);
        for (&ba, &da) in bu.iter().zip(dbu).take(p + 1) {
            // the row's sums along v: the point's and its v partial's
            let (mut r, mut rt) = ([0.0_f64; 4], [0.0_f64; 4]);
            for (c, (&bb, &db)) in rows.next()?.iter().zip(bv.iter().zip(dbv)) {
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
