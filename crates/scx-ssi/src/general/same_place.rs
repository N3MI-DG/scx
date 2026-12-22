// Written for solidcorex. Apache-2.0.
//! A certified proof that two NURBS patches are one place over a piece (row PF4990, scx's own
//! design: the pin reads the shape at one point, `check_shape_match`, with an angle allowance
//! of its tolerance over the boxes' diagonal, which two fits of one wall a few nanometres apart
//! can miss at scx's resolution).
//!
//! The piece is a rectangle of the first patch's parameters. It is cut into cells at the first
//! patch's knots and into an even grid, and each cell carries a bicubic map `M` into the second
//! patch's extent, through the feet of the cell's `4 x 4` even points, its control points held
//! inside the extent. Neighbouring cells share the feet of their common side and so `M` along
//! it: `M` is one continuous map of the piece, and its image never leaves the covered part of
//! the second patch. `M` is only a pairing; nothing is asked of the feet. The claims are:
//!
//! - **`|A(s, t) - B(M(s, t))|` is within the limit at every point of every cell**, the
//!   rational Bernstein form of each patch's span read on the same `(s, t)`, so that what the
//!   two fits have in common cancels. The whole paired distance is bounded, not its normal
//!   part, so it holds the drift along the patches too: every point of the piece is within the
//!   limit of a point of the second patch's extent, and every point of the image within the
//!   limit of a point of the piece, with no strip left out at a side or a knot. (The cubic
//!   pairing's drift falls 256 times a refinement, a bilinear one's 4 times.)
//! - **`M` is one-to-one.** With `L` the inverse of its mean derivative over the piece, the
//!   symmetric part of `L DM` is positive definite in every cell. The piece is convex, so along
//!   the segment between two of its points `L M` moves forward, and no two share an image: one
//!   check of the whole piece, not of each cell's turn.
//! - **The normals keep one sense over the piece**: a cone of each over every cell
//!   ([`Surface::normal_cone_over`]), the two within a quarter turn of each other or of its
//!   reverse, the same one in every cell. A fold or a second sheet within the distance cannot
//!   pass.
//!
//! `B` composed with `M` is a polynomial: each span of `B` that `M`'s image box meets is read in
//! its own coordinates, past its knots where the box crosses them (a span's polynomial is the
//! patch's own only inside the span, so the bound over the cell is the largest over those spans:
//! at every point of the cell one of them is the patch). Where such spans join with unlike
//! speeds the feet are not smooth across the knot and the cell stays undecided: not one place.
//! Every coefficient carries its rounding ([`Bounded`]), the spans' nets their distance from the
//! patch ([`Net::delta`]), so the bound is outward.
//!
//! The grid is refined evenly while a cell's bound is over the limit, to a fixed depth: an
//! adaptive subdivision by a stated bound, not a retry. Every foot and every cell is charged to
//! the budget and polls the stop, those of a refinement given up too.
//!
//! The proof is of the piece alone: what the region holds away from it is the caller's lattice
//! ([`Region`](super::region::Region)), sampled, owing `Owed::CoincidentPatches`.

use scx_algo::bernstein::{Bernstein2, Bounded, Poly3};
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

/// The deepest even refinement of the piece: `2^DEPTH` cells a side, past its knots. A cap of
/// the cost, not a tolerance.
const DEPTH: usize = 4;

/// Even points a side of a cell its map goes through, both ends counted: a cubic's.
const NODES: usize = 4;

/// Whether `a` over `piece` and `b` over `eb` are one place, within `tol` everywhere over it,
/// with the pairing above. `feet` gives a point's foot on `b`, from a start near it (`None`
/// where there is none inside `eb`); `near` is the foot of a point of `piece`. `false` where
/// the bound does not prove it: undecided reads as not one place.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
#[allow(clippy::too_many_arguments)] // the pair, the piece and the limits
pub(super) fn one_place(
    [a, b]: [&Surface; 2],
    piece: &Extent2d,
    eb: &Extent2d,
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
    // `M` keeps to the knots there are: an extent past them, or one that runs over the seam of
    // a patch closed on itself, has no span there to be read, and a piece whose feet lie there
    // is squeezed onto the domain's side and not proved.
    let Some(eb) = &eb.intersect(dom_b) else {
        return Ok(false);
    };
    'depth: for depth in 0..=DEPTH {
        let cuts = [
            cuts(piece.x_min(), piece.x_max(), depth, knots_a[0]),
            cuts(piece.y_min(), piece.y_max(), depth, knots_a[1]),
        ];
        let Some(grid) = Grid::of([a, b], &cuts, near, tol, feet, budget, stop)? else {
            return Ok(false);
        };
        let Some(steady) = Steady::of(piece, &grid) else {
            return Ok(false);
        };
        let mut sense: Option<bool> = None;
        for i in 0..cuts[0].len() - 1 {
            for j in 0..cuts[1].len() - 1 {
                pay(budget, stop)?;
                let Some(cell) = grid.cell(&cuts, eb, i, j) else {
                    return Ok(false);
                };
                // A bound over the limit, a map not proved to move forward, or normals too
                // spread for one cone, asks for smaller cells.
                let held = steady.holds(&cell)
                    && gap(a, b, &cell, &knots_b, &dom_b, budget, stop)?
                        .is_some_and(|gap| gap <= tol);
                let Some(here) = held.then(|| cell.sense(a, b)).flatten() else {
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

/// One foot or cell of the proof: a unit of `budget`, and `stop` polled.
pub(super) fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), Cut> {
    budget.charge(1).map_err(|x| Cut::End(x.into()))?;
    stop.check().map_err(|_| Cut::End(SsiError::Stopped))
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

/// The feet on the second patch of every cell's even points, `feet[i][j]` at the `i`-th and
/// `j`-th of the points each way ([`NODES`] a cell, its ends shared with its neighbours).
struct Grid {
    feet: Vec<Vec<Point2>>,
}

impl Grid {
    /// Each foot found from its neighbour's (the first from `near`): along each row from the
    /// row's start, and each row's start from the one before. `None` where a point has no foot,
    /// or one over `tol` from it, which disproves the piece.
    fn of(
        [a, b]: [&Surface; 2],
        [cu, cv]: &[Vec<f64>; 2],
        near: Point2,
        tol: f64,
        feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Cut> {
        let (us, vs) = (nodes(cu), nodes(cv));
        let mut out: Vec<Vec<Point2>> = Vec::with_capacity(us.len());
        let mut start = near;
        for &u in &us {
            let mut row: Vec<Point2> = Vec::with_capacity(vs.len());
            for &v in &vs {
                pay(budget, stop)?;
                let at = Point2::new(u, v);
                let from = row.last().copied().unwrap_or(start);
                match feet(at, from) {
                    Some(f) if (a.point(at) - b.point(f)).length() <= tol => row.push(f),
                    _ => return Ok(None),
                }
            }
            start = row.first().copied().unwrap_or(start);
            out.push(row);
        }
        Ok(Some(Self { feet: out }))
    }

    /// The feet of the piece's corners: `(0, 0)`, `(0, 1)`, `(1, 0)`, `(1, 1)`.
    fn corners(&self) -> Option<[Point2; 4]> {
        let (lo, hi) = (self.feet.first()?, self.feet.last()?);
        Some([*lo.first()?, *lo.last()?, *hi.first()?, *hi.last()?])
    }

    /// The cell `(i, j)` of the cuts, its map held inside `eb`.
    fn cell(&self, [cu, cv]: &[Vec<f64>; 2], eb: &Extent2d, i: usize, j: usize) -> Option<Cell> {
        let uv = Extent2d::from_bounds(*cu.get(i)?, *cv.get(j)?, *cu.get(i + 1)?, *cv.get(j + 1)?)?;
        // Along v at each of the four rows of points, then across them: a side's control points
        // come from its own feet alone, in the same steps from either cell.
        let (i, j) = (i * (NODES - 1), j * (NODES - 1));
        let mut rows = [[Point2::new(0.0, 0.0); NODES]; NODES];
        for (k, row) in rows.iter_mut().enumerate() {
            let at: [Point2; NODES] = self.feet.get(i + k)?.get(j..j + NODES)?.try_into().ok()?;
            *row = control(at);
        }
        let mut net = [Point2::new(0.0, 0.0); NODES * NODES];
        let [r0, r1, r2, r3] = rows;
        for (l, (((a, b), c), d)) in r0.into_iter().zip(r1).zip(r2).zip(r3).enumerate() {
            let column = control([a, b, c, d]);
            for (to, p) in net.iter_mut().skip(l).step_by(NODES).zip(column) {
                *to = eb.clamp_point(p);
            }
        }
        Some(Cell { uv, net })
    }
}

/// The points of every cell of `cuts`: its ends and the even points between.
#[allow(clippy::cast_precision_loss)] // under NODES
fn nodes(cuts: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = cuts.first().copied().into_iter().collect();
    for w in cuts.windows(2) {
        let [lo, hi] = *w else { continue };
        let n = NODES - 1;
        out.extend((1..n).map(|k| lo + (hi - lo) * (k as f64 / n as f64)));
        out.push(hi);
    }
    out
}

/// The control points of the cubic through `f` at `0, 1/3, 2/3, 1`; its ends are `f`'s own.
fn control(f: [Point2; NODES]) -> [Point2; NODES] {
    let inner = |a: Point2, b: Point2, c: Point2, d: Point2| {
        let of =
            |x: fn(&Point2) -> f64| (-5.0 * x(&a) + 18.0 * x(&b) - 9.0 * x(&c) + 2.0 * x(&d)) / 6.0;
        Point2::new(of(|p| p.x), of(|p| p.y))
    };
    let [a, b, c, d] = f;
    [a, inner(a, b, c, d), inner(d, c, b, a), d]
}

/// A cell of the first patch and its map into the second patch's extent: bicubic, by its
/// Bernstein coefficients, `net[4 i + j]` that of `B_i(s) B_j(t)`.
struct Cell {
    uv: Extent2d,
    net: [Point2; NODES * NODES],
}

impl Cell {
    /// The box of the control points, which holds the map's image.
    fn image(&self) -> Option<Extent2d> {
        let lo = |f: fn(&Point2) -> f64| self.net.iter().map(f).fold(f64::INFINITY, f64::min);
        let hi = |f: fn(&Point2) -> f64| self.net.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
        Extent2d::from_bounds(lo(|p| p.x), lo(|p| p.y), hi(|p| p.x), hi(|p| p.y))
    }

    /// Whether the normals' cones over the cell and over the image agree (`true`) or are
    /// reversed (`false`); `None` where neither is proved.
    fn sense(&self, a: &Surface, b: &Surface) -> Option<bool> {
        let (na, ha) = a.normal_cone_over(self.uv)?;
        let (nb, hb) = b.normal_cone_over(self.image()?)?;
        let (na, nb) = (na.normalized()?, nb.normalized()?);
        let cos = na.as_vec().dot(nb.as_vec());
        let room = std::f64::consts::FRAC_PI_2 - ha - hb;
        if room <= 0.0 {
            return None;
        }
        let angle = fmath::acos(cos.clamp(-1.0, 1.0));
        if angle < room {
            Some(true)
        } else if std::f64::consts::PI - angle < room {
            Some(false)
        } else {
            None
        }
    }
}

/// The check that the cells' maps are together one-to-one over the piece (module docs): `L`,
/// the inverse of the mean derivative over the piece, its parameters taken from 0 to 1.
struct Steady {
    /// The piece's size.
    size: [f64; 2],
    /// `L`'s rows.
    l: [[f64; 2]; 2],
}

impl Steady {
    fn of(piece: &Extent2d, grid: &Grid) -> Option<Self> {
        let [p00, p01, p10, p11] = grid.corners()?;
        let du = ((p10 - p00) + (p11 - p01)) * 0.5;
        let dv = ((p01 - p00) + (p11 - p10)) * 0.5;
        let det = du.cross(dv);
        let l = [[dv.y / det, -dv.x / det], [-du.y / det, du.x / det]];
        l.iter().flatten().all(|x| x.is_finite()).then_some(Self {
            size: [piece.x_length(), piece.y_length()],
            l,
        })
    }

    /// Whether the symmetric part of `L DM` is positive definite over `cell`: with `P = L M`,
    /// `4 min(P1_s) min(P2_t) > (max |P1_t| + max |P2_s|)^2`, each by the coefficients of the
    /// derivative.
    fn holds(&self, cell: &Cell) -> bool {
        let [p1, p2] = self.l.map(|[x, y]| cell.net.map(|p| x * p.x + y * p.y));
        // The rounding of a coefficient of `P`, twice over in a difference of two.
        let err = |[x, y]: [f64; 2]| {
            let most =
                |f: fn(&Point2) -> f64| cell.net.iter().map(|p| f(p).abs()).fold(0.0, f64::max);
            up(2.0 * gamma(8) * (x.abs() * most(|p| p.x) + y.abs() * most(|p| p.y)))
        };
        let [e1, e2] = self.l.map(err);
        let degree = 3.0;
        let [along_s, along_t] = [
            degree * self.size[0] / cell.uv.x_length(),
            degree * self.size[1] / cell.uv.y_length(),
        ];
        // The least and the largest size of a derivative's coefficients, outward.
        let range = |c: &[f64; NODES * NODES], axis: ParamAxis, err: f64| -> [f64; 2] {
            let (step, along) = match axis {
                ParamAxis::U => (NODES, along_s),
                ParamAxis::V => (1, along_t),
            };
            let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
            for (k, (x, y)) in c.iter().zip(c.iter().skip(step)).enumerate() {
                if axis == ParamAxis::V && k % NODES == NODES - 1 {
                    continue;
                }
                lo = lo.min(y - x);
                hi = hi.max((y - x).abs());
            }
            [
                (lo - err) * along * (1.0 - gamma(8)),
                up((hi + err) * along * (1.0 + gamma(8))),
            ]
        };
        let ([a, _], [d, _]) = (range(&p1, ParamAxis::U, e1), range(&p2, ParamAxis::V, e2));
        let cross = up(range(&p1, ParamAxis::V, e1)[1] + range(&p2, ParamAxis::U, e2)[1]);
        a > 0.0 && d > 0.0 && 4.0 * a * d * (1.0 - gamma(8)) > up(cross * cross)
    }
}

/// A bound over the cell of `|A - B o M|` (module docs); `None` where a net cannot be read or a
/// weight is not proved positive. Each pair of `b`'s spans the image meets is charged.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
fn gap(
    a: &Surface,
    b: &Surface,
    cell: &Cell,
    knots_b: &[&[f64]; 2],
    dom: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Cut> {
    let (Some(na), Some(image)) = (Net::of(a, &cell.uv), cell.image()) else {
        return Ok(None);
    };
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
        return Ok(None);
    }
    let over_span = |(u0, u1): (f64, f64), (v0, v1): (f64, f64)| -> Option<f64> {
        let nb = Net::of(b, &Extent2d::from_bounds(u0, v0, u1, v1)?)?;
        let local = |f: fn(&Point2) -> f64, lo: f64, len: f64| {
            bicubic(cell.net.map(|p| (f(&p) - lo) / len))
        };
        let lu = local(|p| p.x, u0, u1 - u0)?;
        let lv = local(|p| p.y, v0, v1 - v0)?;
        apart(&na, &nb, &lu, &lv)
    };
    let mut most = 0.0_f64;
    for &u in &su {
        for &v in &sv {
            pay(budget, stop)?;
            let Some(here) = over_span(u, v) else {
                return Ok(None);
            };
            most = most.max(here);
        }
    }
    Ok(Some(most))
}

/// The bicubic with coefficients `c`, each within its own rounding of the exact one.
fn bicubic(c: [f64; NODES * NODES]) -> Option<Bounded> {
    let size = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let f = Bernstein2::new(NODES - 1, NODES - 1, c.to_vec()).ok()?;
    Some(Bounded {
        f,
        err: up(gamma(3) * size),
    })
}

/// A bound of the length of `v` over the square.
fn norm(v: &Poly3<Bounded>) -> f64 {
    let most = |x: &Bounded| up(x.f.max_abs_coefficient() + x.err);
    let (x, y, z) = (most(&v.x), most(&v.y), most(&v.z));
    up(up(up(up(x * x) + up(y * y)) + up(z * z)).sqrt() * (1.0 + gamma(1)))
}

/// A bound of `|H_a / W_a - H_b(M) / W_b(M)|` over the square, `M = (lu, lv)`, plus `nb`'s
/// own distance from its patch.
fn apart(na: &Net, nb: &Net, lu: &Bounded, lv: &Bounded) -> Option<f64> {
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
    let out = up(up(norm(&diff) / low) + deltas);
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

/// The meter inside a cell's product with the second patch's spans ([`gap`]).
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod gap_tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net as Points, NurbsSurface};

    use super::*;

    /// The unit square of `z = 0` over itself, in `n` even spans a side.
    fn square(n: u32) -> Surface {
        let at: Vec<f64> = (0..=n).map(|k| f64::from(k) / f64::from(n)).collect();
        let knots = || KnotVector::new(1, [&[0.0], &at[..], &[1.0]].concat()).unwrap();
        let net = at
            .iter()
            .flat_map(|&x| at.iter().map(move |&y| [x, y, 0.0]))
            .collect();
        let net = Points::new(at.len(), at.len(), net).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// A stop set once a cell of the first patch is mapped ends its product with the second's
    /// 400 spans at the next pair of spans, not at the cell's end.
    #[test]
    fn a_stop_ends_the_product_of_a_cells_spans() {
        let (a, b) = (square(1), square(20));
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let cuts = [vec![0.0, 1.0], vec![0.0, 1.0]];
        let stop = Stop::new();
        let grid = Grid::of(
            [&a, &b],
            &cuts,
            Point2::new(0.0, 0.0),
            1e-6,
            &|p, _| Some(p),
            &mut Budget::unlimited(),
            &stop,
        )
        .ok()
        .flatten()
        .unwrap();
        let cell = grid.cell(&cuts, &unit, 0, 0).unwrap();
        let Surface::Nurbs(nb) = &b else {
            panic!("a net");
        };
        let knots = [nb.knots(ParamAxis::U), nb.knots(ParamAxis::V)];
        let run = |budget: &mut Budget| gap(&a, &b, &cell, &knots, &unit, budget, &stop);
        let mut whole = Budget::unlimited();
        assert!(run(&mut whole).ok().flatten().is_some_and(|g| g <= 1e-6));
        assert_eq!(whole.used(), 400);
        stop.set();
        let mut cut = Budget::unlimited();
        assert!(matches!(run(&mut cut), Err(Cut::End(SsiError::Stopped))));
        assert_eq!(cut.used(), 1);
    }
}
