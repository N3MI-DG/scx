// Written for solidcorex. Apache-2.0.
//! A certified proof that two NURBS patches are one place over a piece (row PF4990, scx's own
//! design: the pin reads the shape at one point, `check_shape_match`, with an angle allowance
//! of its tolerance over the boxes' diagonal, which two fits of one wall a few nanometres apart
//! can miss at scx's resolution).
//!
//! The piece is a rectangle of the first patch's parameters. It is cut into cells at the first
//! patch's knots and into an even grid; each grid point is paired with its foot on the second patch. Over a
//! cell the pairing is the bilinear map `M` of the four feet, so the pieces of the two patches
//! correspond one to one over the whole piece (neighbouring cells share their corners' feet,
//! and a bilinear map's edges are straight). With `E = B(M(s, t)) - A(s, t)`, the claim over
//! every cell is that `B(M(s, t))` lies within the limit of `A`: the smaller of
//!
//! - `|E|`, the rational Bernstein form of each patch's span read on the same `(s, t)`, so that
//!   what the two fits have in common cancels; and
//! - `|E . n|`, `n` `A`'s normal at `(s, t)` (the polynomial `N_s x N_t` of the net, over a
//!   lower bound of its length), plus `bend |dx|^2`: the tangential part of `E` is reached by
//!   `A(x + dx)` with `J dx = E_t`, `|dx| <= |E| / sigma` (`sigma` a lower bound of the
//!   Jacobian's least singular value) and Taylor's remainder bounded by `A`'s second
//!   derivatives over the cell grown by `|dx|`. So the pairing may drift along the patches
//!   (a bilinear map of the true correspondence, off by `|B_u| f'' h^2 / 8`) at no cost. The
//!   foot `x + dx` of a point beside a knot or a side of `A` may lie on the span's own
//!   continuation, within `|dx|` of it. The other way, every `A(x)` of the piece but a rim
//!   `|dx|` wide is `A(x' + dx')` for some cell point `x'` (the step moves the piece by at
//!   most `|dx|`), so lies within the same bound of `B`.
//!
//! - `B` composed with `M` is a polynomial: each span of `B` that `M`'s image box meets is read
//!   in its own coordinates, past its knots where the box crosses them (a span's polynomial is
//!   the patch's own only inside the span, so the bound over the cell is the largest over those
//!   spans: at every point of the cell one of them is the patch). A cell across a knot of the
//!   second patch is refined like any other.
//! - Every coefficient carries its rounding ([`Bounded`]), the spans' nets their distance from
//!   the patch ([`Net::delta`]), so the bound is outward.
//! - The patches' normals are proved to keep one sense over the piece: a cone of each over every
//!   cell ([`Surface::normal_cone_over`]), the two within a quarter turn of each other or of its
//!   reverse, the same one in every cell, and `M` turning the same way in every cell. A fold or a
//!   second sheet within the distance cannot pass.
//!
//! The grid is refined evenly while a cell's bound is over the limit, to a fixed depth: an
//! adaptive subdivision by a stated bound, not a retry. Every cell is charged to the budget.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::net::{Net, up};
use super::rims::Cut;
use crate::SsiError;

/// The deepest even refinement of the piece: `2^DEPTH` cells a side, past its knots.
const DEPTH: usize = 5;

/// Whether `a` over `piece` and `b` are one place, within `tol` everywhere over it, with the
/// pairing above. `feet` gives a point's foot on `b`, from a start near it (`None` where there
/// is none inside `b`'s extent); `near` is the foot of `piece`'s first corner's neighbourhood.
/// `false` where the bound does not prove it: undecided reads as not one place.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
pub(super) fn one_place(
    [a, b]: [&Surface; 2],
    piece: &Extent2d,
    near: Point2,
    tol: f64,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let (Surface::Nurbs(na), Surface::Nurbs(nb)) = (a, b) else {
        return Ok(false);
    };
    let knots_a = [na.knots(ParamAxis::U), na.knots(ParamAxis::V)];
    let knots_b = [nb.knots(ParamAxis::U), nb.knots(ParamAxis::V)];
    let dom_b = nb.domain();
    'depth: for depth in 0..=DEPTH {
        let cuts = [
            cuts(piece.x_min(), piece.x_max(), depth, knots_a[0]),
            cuts(piece.y_min(), piece.y_max(), depth, knots_a[1]),
        ];
        let Some(grid) = Grid::of(&cuts, near, feet) else {
            return Ok(false);
        };
        // A foot over the limit already disproves the piece, at the price of its points.
        if !grid.is_near(&cuts, a, b, tol) {
            return Ok(false);
        }
        let mut sense: Option<(bool, bool)> = None;
        for i in 0..cuts[0].len() - 1 {
            for j in 0..cuts[1].len() - 1 {
                budget.charge(1).map_err(|x| Cut::End(x.into()))?;
                stop.check().map_err(|_| Cut::End(SsiError::Stopped))?;
                let Some(cell) = grid.cell(&cuts, i, j) else {
                    return Ok(false);
                };
                // A bound over the limit, or normals too spread for one cone, asks for smaller
                // cells.
                let near = gap(a, b, &cell, &knots_b, &dom_b).is_some_and(|gap| gap <= tol);
                let Some(here) = near.then(|| cell.sense(a, b)).flatten() else {
                    continue 'depth;
                };
                if *sense.get_or_insert(here) != here {
                    return Ok(false);
                }
            }
        }
        return Ok(true);
    }
    Ok(false)
}

/// The cuts of `lo..hi`: `2^depth` even parts, and the knots inside.
#[allow(clippy::cast_precision_loss)] // at most 2^DEPTH parts
fn cuts(lo: f64, hi: f64, depth: usize, knots: &[f64]) -> Vec<f64> {
    let n = 1_usize << depth;
    let mut out: Vec<f64> = (0..=n)
        .map(|k| {
            if k == n {
                hi
            } else {
                lo + (hi - lo) * (k as f64 / n as f64)
            }
        })
        .chain(knots.iter().copied().filter(|&k| k > lo && k < hi))
        .collect();
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The grid points' feet on the second patch, `feet[i][j]` at `(cuts[0][i], cuts[1][j])`.
struct Grid {
    feet: Vec<Vec<Point2>>,
}

impl Grid {
    /// Each foot found from its neighbour's (the first from `near`): along each row from the
    /// row's start, and each row's start from the one before.
    fn of(
        cuts: &[Vec<f64>; 2],
        near: Point2,
        feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    ) -> Option<Self> {
        let mut out: Vec<Vec<Point2>> = Vec::with_capacity(cuts[0].len());
        let mut start = near;
        for &u in &cuts[0] {
            let mut row = Vec::with_capacity(cuts[1].len());
            let mut from = start;
            for &v in &cuts[1] {
                let f = feet(Point2::new(u, v), from)?;
                row.push(f);
                from = f;
            }
            start = *row.first()?;
            out.push(row);
        }
        Some(Self { feet: out })
    }

    /// Whether every grid point of `a` is within `tol` of its foot on `b`.
    fn is_near(&self, [cu, cv]: &[Vec<f64>; 2], a: &Surface, b: &Surface, tol: f64) -> bool {
        cu.iter().zip(&self.feet).all(|(&u, row)| {
            cv.iter()
                .zip(row)
                .all(|(&v, &f)| (a.point(Point2::new(u, v)) - b.point(f)).length() <= tol)
        })
    }

    fn cell(&self, [cu, cv]: &[Vec<f64>; 2], i: usize, j: usize) -> Option<Cell> {
        let at = |i: usize, j: usize| self.feet.get(i).and_then(|r| r.get(j)).copied();
        Some(Cell {
            uv: Extent2d::from_bounds(*cu.get(i)?, *cv.get(j)?, *cu.get(i + 1)?, *cv.get(j + 1)?),
            feet: [at(i, j)?, at(i, j + 1)?, at(i + 1, j)?, at(i + 1, j + 1)?],
        })
    }
}

/// A cell of the first patch and its corners' feet on the second, as the bilinear map's
/// Bernstein coefficients: `(0, 0)`, `(0, 1)`, `(1, 0)`, `(1, 1)`.
struct Cell {
    uv: Option<Extent2d>,
    feet: [Point2; 4],
}

impl Cell {
    /// The box of the feet, which holds the bilinear map's image.
    fn image(&self) -> Option<Extent2d> {
        let xs = self.feet.map(|p| p.x);
        let ys = self.feet.map(|p| p.y);
        let lo = |v: [f64; 4]| v.into_iter().fold(f64::INFINITY, f64::min);
        let hi = |v: [f64; 4]| v.into_iter().fold(f64::NEG_INFINITY, f64::max);
        Extent2d::from_bounds(lo(xs), lo(ys), hi(xs), hi(ys))
    }

    /// The way the map turns (the sign of its Jacobian, the same at all four corners) and
    /// whether the normals' cones over the cell and over the image agree (`true`) or are
    /// reversed (`false`); `None` where either is not proved.
    fn sense(&self, a: &Surface, b: &Surface) -> Option<(bool, bool)> {
        let [p00, p01, p10, p11] = self.feet;
        // The Jacobian's determinant at each corner: `(d/ds, d/dt)` there.
        let dets = [
            (p10 - p00).cross(p01 - p00),
            (p10 - p00).cross(p11 - p10),
            (p11 - p01).cross(p01 - p00),
            (p11 - p01).cross(p11 - p10),
        ];
        let size = self.image()?.max_dimension();
        let least = 1e-9 * size * size;
        let turn = dets.iter().all(|&d| d > least);
        if !turn && !dets.iter().all(|&d| d < -least) {
            return None;
        }
        let (na, ha) = a.normal_cone_over(self.uv?)?;
        let (nb, hb) = b.normal_cone_over(self.image()?)?;
        let (na, nb) = (na.normalized()?, nb.normalized()?);
        let cos = na.as_vec().dot(nb.as_vec());
        let room = std::f64::consts::FRAC_PI_2 - ha - hb;
        if room <= 0.0 {
            return None;
        }
        let angle = fmath::acos(cos.clamp(-1.0, 1.0));
        if angle < room {
            Some((turn, true))
        } else if std::f64::consts::PI - angle < room {
            Some((turn, false))
        } else {
            None
        }
    }
}

/// A bound over the cell of the distance from `B(M(s, t))` to `A` (module docs): the
/// smaller of `|A - B o M|` and its normal part plus the second-order step to the foot;
/// `None` where a net cannot be read or a weight or the normal is not proved positive.
fn gap(
    a: &Surface,
    b: &Surface,
    cell: &Cell,
    knots_b: &[&[f64]; 2],
    dom: &Extent2d,
) -> Option<f64> {
    let na = Net::of(a, cell.uv.as_ref()?)?;
    let frame = Frame::of(&na);
    let image = cell.image()?;
    let spans = |lo: f64, hi: f64, knots: &[f64], dlo: f64, dhi: f64| -> Vec<(f64, f64)> {
        let mut k: Vec<f64> = knots
            .iter()
            .copied()
            .filter(|&x| x >= dlo && x <= dhi)
            .collect();
        k.dedup();
        k.windows(2)
            .filter_map(|w| match *w {
                [x, y] if y > x && y > lo && x < hi => Some((x, y)),
                _ => None,
            })
            .collect()
    };
    let su = spans(
        image.x_min(),
        image.x_max(),
        knots_b[0],
        dom.x_min(),
        dom.x_max(),
    );
    let sv = spans(
        image.y_min(),
        image.y_max(),
        knots_b[1],
        dom.y_min(),
        dom.y_max(),
    );
    if su.is_empty() || sv.is_empty() {
        return None;
    }
    let mut most = 0.0_f64;
    for &(u0, u1) in &su {
        for &(v0, v1) in &sv {
            let span = Extent2d::from_bounds(u0, v0, u1, v1)?;
            let nb = Net::of(b, &span)?;
            let local = |f: fn(&Point2) -> f64, lo: f64, len: f64| {
                bilinear(cell.feet.map(|p| (f(&p) - lo) / len))
            };
            let lu = local(|p| p.x, u0, u1 - u0)?;
            let lv = local(|p| p.y, v0, v1 - v0)?;
            most = most.max(apart(&na, &nb, frame.as_ref(), &lu, &lv)?);
        }
    }
    Some(most)
}

/// The first patch's net over a cell as the normal bound reads it ([`apart`]), all on the
/// cell's unit square: `N_s = H_s W - H W_s` and `N_t` (`W^2` times the derivatives),
/// `N = N_s x N_t` (`W^4` times the normal `A_s x A_t`) with `least`, a lower bound of `|N|`
/// (its part along its own direction at the middle), and the weight's bounds.
struct Frame {
    n: Bounded3,
    least: f64,
    ns: Bounded3,
    nt: Bounded3,
    w: Bounded,
    ws: Bounded,
    wt: Bounded,
}

impl Frame {
    fn of(net: &Net) -> Option<Self> {
        let [hx, hy, hz] = net.h.clone().map(Bounded::exact);
        let h = Poly3::new(hx, hy, hz);
        let w = Bounded::exact(net.w.clone());
        let (ws, wt) = (w.deriv_u(), w.deriv_v());
        let ns = h
            .deriv_u()
            .mul_each(&w)
            .ok()?
            .sub(&h.mul_each(&ws).ok()?)
            .ok()?;
        let nt = h
            .deriv_v()
            .mul_each(&w)
            .ok()?
            .sub(&h.mul_each(&wt).ok()?)
            .ok()?;
        let n = ns.cross(&nt).ok()?;
        let mid = n.clone().unbounded().eval(0.5, 0.5);
        let d = mid.normalized()?.as_vec();
        let along =
            n.x.scale(d.x)
                .add(&n.y.scale(d.y))
                .ok()?
                .add(&n.z.scale(d.z))
                .ok()?;
        // `d` is a unit vector to within its rounding: `|N| >= N . d / |d|`.
        let least = least(&along) / (1.0 + gamma(6));
        (least > 0.0).then_some(Self {
            n,
            least,
            ns,
            nt,
            w,
            ws,
            wt,
        })
    }

    /// A lower bound of the least singular value of `A`'s Jacobian over the cell:
    /// `|A_s x A_t| / sqrt(|A_s|^2 + |A_t|^2)`.
    fn speed(&self) -> Option<f64> {
        let (lw, hw) = (least(&self.w), most(&self.w));
        if lw.is_nan() || lw <= 0.0 {
            return None;
        }
        let cross = self.least / (up(hw * hw) * up(hw * hw) * (1.0 + gamma(2)));
        let (s, t) = (
            up(up(norm(&self.ns, 0.0) / lw) / lw),
            up(up(norm(&self.nt, 0.0) / lw) / lw),
        );
        let out = cross / up(up(up(s * s) + up(t * t)).sqrt() * (1.0 + gamma(6)));
        (out.is_finite() && out > 0.0).then_some(out)
    }

    /// A bound of `A`'s second derivatives over the cell grown by `m` on every side (the
    /// span's own polynomial there): `A_ss = (N_s,s W - 2 N_s W_s) / W^3`, and so on.
    fn bend(&self, m: f64) -> Option<f64> {
        let low = least(&self.w);
        let fall = up(m * up(reach(&self.ws, m) + reach(&self.wt, m)));
        let lw = low - fall - gamma(2) * low;
        if lw.is_nan() || lw <= 0.0 {
            return None;
        }
        let second = |d: &Bounded3, n: &Bounded3, dw: &Bounded| -> Option<f64> {
            let num = d
                .mul_each(&self.w)
                .ok()?
                .sub(&n.mul_each(&dw.scale(2.0)).ok()?)
                .ok()?;
            Some(norm(&num, m))
        };
        let most = [
            second(&self.ns.deriv_u(), &self.ns, &self.ws)?,
            second(&self.ns.deriv_v(), &self.ns, &self.wt)?,
            second(&self.nt.deriv_v(), &self.nt, &self.wt)?,
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        let out = up(most / (lw * lw * lw * (1.0 - gamma(4))));
        out.is_finite().then_some(out)
    }
}

/// The least coefficient of `x` less its error: a lower bound of it over the square.
fn least(x: &Bounded) -> f64 {
    let c = x.f.min_coefficient();
    c - x.err - gamma(2) * c.abs()
}

/// The largest coefficient of `x` plus its error.
fn most(x: &Bounded) -> f64 {
    up(x.f.max_coefficient() + x.err)
}

/// How much the square grown by `m` on every side can raise a polynomial's largest
/// coefficient: `sum |B_i(t)| = (|1 - t| + |t|)^n <= (1 + 2m)^n` there, per parameter.
fn grown(f: &Bernstein2, m: f64) -> f64 {
    let (p, q) = f.degrees();
    let k = i32::try_from(p + q).unwrap_or(i32::MAX);
    up(fmath::powi(up(1.0 + 2.0 * m), k) * (1.0 + gamma(p + q + 1)))
}

/// A bound of `|x|` over the square grown by `m` on every side.
fn reach(x: &Bounded, m: f64) -> f64 {
    up(up(x.f.max_abs_coefficient() + x.err) * grown(&x.f, m))
}

/// A bound of the length of `v` over the square grown by `m`.
fn norm(v: &Bounded3, m: f64) -> f64 {
    let (x, y, z) = (reach(&v.x, m), reach(&v.y, m), reach(&v.z, m));
    up(up(up(up(x * x) + up(y * y)) + up(z * z)).sqrt() * (1.0 + gamma(1)))
}

/// The bilinear polynomial with corner values `c` (Bernstein order), each within its own
/// rounding of the exact one.
fn bilinear(c: [f64; 4]) -> Option<Bounded> {
    let size = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let f = Bernstein2::new(1, 1, c.to_vec()).ok()?;
    Some(Bounded {
        f,
        err: up(gamma(3) * size),
    })
}

/// A bound of `|H_a / W_a - H_b(M) / W_b(M)|` over the square, `M = (lu, lv)`, plus `nb`'s
/// own distance from its patch.
fn apart(na: &Net, nb: &Net, frame: Option<&Frame>, lu: &Bounded, lv: &Bounded) -> Option<f64> {
    let (p, q) = nb.w.degrees();
    let one = Bounded::exact(Bernstein2::constant(1.0));
    let minus = |x: &Bounded| one.sub(x).ok();
    let basis = |x: &Bounded, d: usize| -> Option<Vec<Bounded>> {
        let y = minus(x)?;
        let pow = |z: &Bounded| -> Option<Vec<Bounded>> {
            let mut out = vec![one.clone()];
            for _ in 0..d {
                let next = out.last()?.mul(z).ok()?;
                out.push(next);
            }
            Some(out)
        };
        let (xs, ys) = (pow(x)?, pow(&y)?);
        (0..=d)
            .map(|i| {
                let t = xs.get(i)?.mul(ys.get(d - i)?).ok()?;
                Some(t.scale(binomial(d, i)?))
            })
            .collect()
    };
    let (bu, bv) = (basis(lu, p)?, basis(lv, q)?);
    let mut terms = Vec::with_capacity((p + 1) * (q + 1));
    for x in &bu {
        for y in &bv {
            terms.push(x.mul(y).ok()?);
        }
    }
    let compose = |c: &Bernstein2| -> Option<Bounded> {
        let mut out: Option<Bounded> = None;
        for (t, &k) in terms.iter().zip(c.coefficients()) {
            out = Some(match out {
                None => t.scale(k),
                Some(o) => o.plus_scaled(t, k).ok()?,
            });
        }
        out
    };
    let wb = compose(&nb.w)?;
    let wa = Bounded::exact(na.w.clone());
    let w_least = |w: &Bounded| w.f.min_coefficient() - w.err;
    let (la, lb) = (w_least(&wa), w_least(&wb));
    if !(la > 0.0 && lb > 0.0) {
        return None;
    }
    // `W_a W_b (A - B o M)`, one polynomial per axis.
    let mut diff = Vec::with_capacity(3);
    for (ha, hb) in na.h.iter().zip(&nb.h) {
        let hb = compose(hb)?;
        let ha = Bounded::exact(ha.clone());
        diff.push(ha.mul(&wb).ok()?.sub(&hb.mul(&wa).ok()?).ok()?);
    }
    let [dx, dy, dz]: [Bounded; 3] = diff.try_into().ok()?;
    let diff = Poly3::new(dx, dy, dz);
    let low = la * lb * (1.0 - gamma(4));
    let deltas = up(na.delta + nb.delta);
    // `|A - B o M|` over the cell.
    let full = up(norm(&diff, 0.0) / low);
    if !full.is_finite() {
        return None;
    }
    // Its part along `A`'s normal at the same point, `|E . N| / |N|`, and the step to the
    // foot: `B(M(x))`'s tangential part `E_t` is reached by `A(x + dx)`, `J dx = E_t`, with
    // `|dx| <= |E| / sigma` and a remainder of at most `bend |dx|^2` (Taylor, the cell grown
    // by `|dx|`). Where it cannot be read, the whole distance stands.
    let normal = (|| {
        let frame = frame?;
        let dot = diff.dot(&frame.n).ok()?;
        let along =
            up(up(dot.f.max_abs_coefficient() + dot.err) / (low * frame.least * (1.0 - gamma(4))));
        let step = up(full / frame.speed()?);
        if step > 0.5 {
            return None;
        }
        let rest = up(frame.bend(step)? * up(step * step));
        // The foot may lie `step` outside the cell, where `A`'s net is off by that much more.
        let out = up(up(along + rest) + up(na.delta * up(grown(&na.w, step) - 1.0)));
        out.is_finite().then_some(out)
    })();
    let out = up(normal.map_or(full, |x| x.min(full)) + deltas);
    out.is_finite().then_some(out)
}

/// `C(n, k)`, exact as a float for the degrees a net has.
#[allow(clippy::cast_precision_loss)] // under 2^53
fn binomial(n: usize, k: usize) -> Option<f64> {
    let k = k.min(n.checked_sub(k)?);
    let mut out: u64 = 1;
    for i in 0..k {
        // `C(n, i + 1)` from `C(n, i)`: a whole number at each step.
        out = out.checked_mul(u64::try_from(n - i).ok()?)? / u64::try_from(i + 1).ok()?;
    }
    Some(out as f64)
}
