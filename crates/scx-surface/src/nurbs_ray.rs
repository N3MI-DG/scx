// Written for solidcorex. Apache-2.0.
//! A ray's meetings with a NURBS surface as the pin's ray fire finds them, sampled (row
//! `PF3769`, [`Owed::PointClass`](scx_num::cert::Owed::PointClass)): the Sample arm of point
//! classification reads each NURBS face a ray meets by this, where the Prove arm runs the
//! certified box search ([`crate::intersect_curve`], `nurbs_hits`).
//!
//! The pin's `SmBrep::RayFire` (`topology::brep::p2::ray_fire`, `SolverOperation::Rayfire`)
//! walks each face's surface tree, keeping a branch only where the ray, grown by the
//! tolerance, enters its box (`MayContainAnswer`), and solves each leaf left by a local f64
//! solve: nothing bounds a root it does not converge to. In scx's form, on the surface's
//! [`PatchTree`]:
//!
//! - a node is kept where the ray over `[0, len]` enters its control box grown by `tol`, and
//!   a leaf is one Bezier patch of the surface (a knot span pair: the pin's solve cache is
//!   built with no chord-height or angle tolerance, so its leaves are the exact patches);
//! - each patch kept is solved as the pin's `SmLSIGlobalSolver::LocalSolve` solves a leaf
//!   (`surface::surface::p10::LsiGlobalSolver::local_solve_branch`): the ray's stretch in the
//!   patch's box, grown by twice the tolerance, is the line interval; the guess is its middle,
//!   dropped to the tangent plane at the patch's middle, then (where that leaves the patch) the
//!   interval's tenth and ninth tenths, then the patch's middle against the interval's
//!   middle, start and end; each guess is solved by the pin's local curve-surface solve
//!   ([`Local::local_solve`], `Surface::local_curve_intersect`);
//! - then the pin's search with "Certify geometry" off (`LsiGlobalSolver::add_sampled_roots`):
//!   the same local solve from the middles of a 3 x 3 grid of cells over the patch, the line
//!   parameter the foot of the cell's surface point on the interval, keeping each root no
//!   other root of the patch's grid stands for (within `tol` along the ray) where the ray
//!   crosses the surface (the sine of their angle at least [`SAMPLED_MIN_SINE`]);
//! - two hits within `tol` of each other along the ray are one.
//!
//! Not ported (row PF3769, research 88): the pseudo-box narrowing of the line interval, the
//! patch normal map's "no other crossing" decision that spares a patch the grid (here every
//! patch kept runs it: more work, no fewer roots), the near-tangent extra guess
//! (`classify_curve_surface_xsect_point`), the boundary solves at the patch's
//! discontinuities, and the trimmed cache's splitting of patches along the face's trim (the
//! caller classifies hits against the face).
//!
//! A hit is a [`Contact::Crossing`] where the surface has a normal there, else
//! [`Contact::Tangent`]; the caller reads how steeply the ray meets it. Every start is
//! decided up front: none depends on another's result. A crossing no start's Newton
//! converges to is not seen: the answer is sampled, never a bound.

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::span_tree::SpanBox;
use scx_nurbs_surface::patch_tree::PatchTree;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::intersect::{Contact, CurveSurfaceHit};
use crate::nurbs_hits::Halt;
use crate::nurbs_hits::seeded::{Cell, Local};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The pin's cells a side of a patch's grid with "Certify geometry" off (`SAMPLED_SEEDS`,
/// `surface::surface::p10`).
const SAMPLED_SEEDS: usize = 3;

/// The pin's least sine of the angle between the ray and the tangent plane at a root the grid
/// adds (`SAMPLED_MIN_SINE`, `surface::surface::p10`): a near-tangent contact is left to the
/// guesses.
const SAMPLED_MIN_SINE: f64 = 1.0e-3;

/// A hit: the ray's parameter, the surface's, the point and the contact.
type Hit = (f64, Point2, Point3, Contact);

/// The ray's frame and the walk's limits.
struct Ray<'a> {
    surface: &'a NurbsSurface<3>,
    /// The ray as a curve, `o + t d`, for the local solve.
    line: Curve,
    o: Point3,
    d: Vec3,
    len: f64,
    tol: f64,
    /// Where Newton may move: `se` within the surface's domain.
    within: Extent2d,
    stop: &'a Stop,
}

/// The meetings of the ray `o + t d` (`d` a unit vector), `t` in `[0, len]`, with the NURBS
/// surface `n` inside `se`, within `tol`, as the pin's ray fire finds them (module doc), sorted
/// by `t`. Each is a [`CurveSurfaceHit::Point`] whose `t` is the distance along the ray. Only a
/// decision site's sampled arm calls it: it takes that arm's `licence`.
///
/// One unit of `budget` for each tree node and patch tested, each grid point evaluated and
/// each Newton step and each step tried; `stop` polled at each node.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop` is
/// set; neither returns a partial answer.
#[allow(clippy::too_many_arguments)]
pub(crate) fn ray_hits_sampled(
    _licence: &Licence<'_>,
    n: &NurbsSurface<3>,
    o: Point3,
    d: Vec3,
    len: f64,
    se: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let Some(within) = se.intersect(n.domain()) else {
        return Ok(Vec::new());
    };
    let Ok(line) = Line::new(o, d) else {
        return Ok(Vec::new());
    };
    let ray = Ray {
        surface: n,
        line: Curve::Line(line),
        o,
        d,
        len,
        tol,
        within,
        stop,
    };
    let tree = n.patch_tree();
    let mut hits: Vec<Hit> = Vec::new();
    if !tree.nodes().is_empty() {
        ray.walk(tree, &mut hits, budget)?;
    }
    hits.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(a.1.x.total_cmp(&b.1.x))
            .then(a.1.y.total_cmp(&b.1.y))
    });
    // two runs that end within the tolerance of each other along the ray found one root
    let mut out: Vec<CurveSurfaceHit> = Vec::with_capacity(hits.len());
    let mut last = f64::NEG_INFINITY;
    for (t, uv, point, contact) in hits {
        if t - last <= tol {
            continue;
        }
        last = t;
        out.push(CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        });
    }
    Ok(out)
}

fn tick(budget: &mut Budget) -> Result<(), Halt> {
    budget.charge(1).map_err(Halt::Exhausted)
}

impl Ray<'_> {
    /// Where the ray over `[0, len]` lies in `b` grown by the tolerance: its stretch of `t`
    /// there, `None` where it misses.
    fn enters(&self, b: &SpanBox<3>) -> Option<Ivl> {
        let o = [self.o.x, self.o.y, self.o.z];
        let d = [self.d.x, self.d.y, self.d.z];
        let (mut lo, mut hi) = (0.0_f64, self.len);
        for (((&blo, &bhi), &ok), &dk) in b.lo.iter().zip(&b.hi).zip(&o).zip(&d) {
            let (a, z) = (blo - self.tol, bhi + self.tol);
            // a box with a coordinate not a number, or empty, holds nothing
            if a.partial_cmp(&z)
                .is_none_or(|c| c == core::cmp::Ordering::Greater)
            {
                return None;
            }
            if dk == 0.0 {
                if ok < a || ok > z {
                    return None;
                }
                continue;
            }
            let (t0, t1) = ((a - ok) / dk, (z - ok) / dk);
            let (t0, t1) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
            lo = lo.max(t0);
            hi = hi.min(t1);
            if lo > hi {
                return None;
            }
        }
        Some(Ivl::new(lo, hi))
    }

    /// The tree walk, node by node in pre-order (module doc).
    fn walk(
        &self,
        tree: &PatchTree<3>,
        hits: &mut Vec<Hit>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let mut todo = vec![0_usize];
        while let Some(i) = todo.pop() {
            self.stop.check().map_err(|_| Halt::Stopped)?;
            tick(budget)?;
            let Some(node) = tree.nodes().get(i) else {
                continue;
            };
            if self.enters(&node.bounds.bbox).is_none() {
                continue;
            }
            match node.halves {
                // the second half is pushed first, so the first is walked first
                Some([a, b]) => todo.extend([b, a]),
                None => {
                    for k in node.run.clone() {
                        let (Some(&[su, sv]), Some(pb)) =
                            (tree.patches().get(k), tree.patch_boxes().get(k))
                        else {
                            continue;
                        };
                        tick(budget)?;
                        if let Some(stretch) = self.enters(&pb.bbox) {
                            self.patch(su, sv, stretch, hits, budget)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The patch `(su, sv)`, which the ray meets over `stretch` of its box: the pin's leaf
    /// solve and its grid with "Certify geometry" off (module doc).
    fn patch(
        &self,
        su: usize,
        sv: usize,
        stretch: Ivl,
        hits: &mut Vec<Hit>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let n = self.surface;
        let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
        let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
            (ku.get(su), ku.get(su + 1), kv.get(sv), kv.get(sv + 1))
        else {
            return Ok(());
        };
        let (lo, hi) = (self.within.min(), self.within.max());
        let (u0, u1, v0, v1) = (u0.max(lo.x), u1.min(hi.x), v0.max(lo.y), v1.min(hi.y));
        // (the pin's "remaining domain has a zero length dimension": no work)
        if !(u0 < u1 && v0 < v1) {
            return Ok(());
        }
        // The line interval: the ray's stretch in the box, expanded by more than the
        // tolerance (the pin's [B242]), from just behind the ray's start (the pin's band a
        // ray's roots are looked for in).
        let behind = EFF_ZERO * (1.0 + self.o.x.abs().max(self.o.y.abs()).max(self.o.z.abs()))
            + 2.0 * self.tol;
        let t = Ivl::new(
            (stretch.lo - 2.0 * self.tol).max(-behind),
            stretch.hi + 2.0 * self.tol,
        );
        let cell = Cell {
            u: Ivl::new(u0, u1),
            v: Ivl::new(v0, v1),
            t,
        };
        let local = Local {
            n,
            c: &self.line,
            tol: self.tol,
        };
        let at = |f: f64| t.lo + f * (t.hi - t.lo);
        let mid = cell.mid();
        let drop = |t: f64| local.tangent_drop(mid, self.line.point(t));
        // The guesses (`LocalSolve`): the interval's middle dropped to the tangent plane at
        // the patch's middle; where that leaves the patch, its tenth, then its ninth tenth;
        // where those leave it too, the first clamped into the patch and the patch's middle
        // against the interval's middle, start and end.
        let eps = EFF_ZERO * (1.0 + (u1 - u0).max(v1 - v0));
        let inside = |uv: Point2, eps: f64| {
            u0 - eps <= uv.x && uv.x <= u1 + eps && v0 - eps <= uv.y && uv.y <= v1 + eps
        };
        let mut guesses: Vec<(Point2, f64)> = Vec::with_capacity(4);
        let (mut first_t, mut first_uv) = (at(0.5), drop(at(0.5)));
        if !inside(first_uv, eps) {
            (first_t, first_uv) = (at(0.1), drop(at(0.1)));
            if !inside(first_uv, 0.0) {
                (first_t, first_uv) = (at(0.9), drop(at(0.9)));
                if !inside(first_uv, 0.0) {
                    first_uv = cell.clamp(first_uv);
                    guesses.extend([0.5, 0.1, 0.9].map(|f| (mid, at(f))));
                }
            }
        }
        guesses.insert(0, (first_uv, first_t));
        let mut charge = || tick(budget);
        for (uv, t) in guesses {
            if let Some(r) = local.local_solve(&cell, uv, t, &mut charge)?
                && let Some(hit) = self.hit(r.t, r.uv)
            {
                hits.push(hit);
            }
        }
        // The pin's grid with "Certify geometry" off (`add_sampled_roots`): the local solve from
        // the middle of each of 3 x 3 cells, the line parameter the foot of the cell's point;
        // a root another of the patch's stands for, or that meets the surface near its tangent
        // plane, is not added.
        // perf: up to 9 local solves on every patch the ray's box test keeps (the pin spares a
        // patch whose normal map allows one crossing only; not ported, PF3769)
        let mut found: Vec<f64> = Vec::new();
        let speed2 = self.d.dot(self.d);
        let cells = SAMPLED_SEEDS as f64 * 2.0;
        for i in 0..SAMPLED_SEEDS {
            for j in 0..SAMPLED_SEEDS {
                let f = |k: usize| (2 * k + 1) as f64 / cells;
                let uv = Point2::new(u0 + f(i) * (u1 - u0), v0 + f(j) * (v1 - v0));
                charge()?;
                let Some(p) = local.surface_point(uv) else {
                    continue;
                };
                let foot = (p - self.o).dot(self.d) / speed2;
                let Some(r) = local.local_solve(&cell, uv, foot.clamp(t.lo, t.hi), &mut charge)?
                else {
                    continue;
                };
                if !r.t.is_finite() || found.iter().any(|&f| (f - r.t).abs() <= self.tol) {
                    continue;
                }
                found.push(r.t);
                let Some((_, su, sv)) = local.surface_jet(r.uv) else {
                    continue;
                };
                let Some(normal) = su.cross(sv).normalized() else {
                    continue;
                };
                if normal.dot(self.d).abs() < SAMPLED_MIN_SINE {
                    continue;
                }
                hits.extend(self.hit(r.t, r.uv));
            }
        }
        Ok(())
    }

    /// The hit at the ray's `t` and the surface's `uv`, where `t` lies on `[0, len]`.
    fn hit(&self, t: f64, uv: Point2) -> Option<Hit> {
        if !(0.0..=self.len).contains(&t) {
            return None;
        }
        let j = self.surface.jet::<1>(uv.to_array(), ABOVE).ok()?;
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let normal = Vec3::new(su[0], su[1], su[2]).cross(Vec3::new(sv[0], sv[1], sv[2]));
        let contact = if normal.length_squared() > 0.0 {
            Contact::Crossing
        } else {
            Contact::Tangent
        };
        Some((t, uv, self.o + self.d * t, contact))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::cert::{DecisionSite, Proofs};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::hash::Rng;
    use scx_num::units::Resolution;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::intersect::{intersect_curve, intersect_line_sampled};
    use crate::surface::Surface;

    /// A rational bicubic over `m x m` spans, rolling twice across its square: a line square
    /// to it may cross it twice inside one patch.
    fn rolling(m: usize) -> NurbsSurface<3> {
        let mut knots = vec![0.0; 4];
        knots.extend((1..m).map(|i| i as f64));
        knots.extend([m as f64; 4]);
        let k = m + 3;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..k {
            for j in 0..k {
                let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
                points.push([x, y, 0.2 * fmath::sin(9.0 * x) * fmath::cos(7.0 * y)]);
                weights.push(1.0 + 0.5 * (1.0 + fmath::sin(3.0 * x + 2.0 * y)));
            }
        }
        let u = KnotVector::new(3, knots.clone()).unwrap();
        let v = KnotVector::new(3, knots).unwrap();
        let w = Some(Net::new(k, k, weights).unwrap());
        NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), w).unwrap()
    }

    fn sampled(
        line: &Curve,
        ce: &Extent1d,
        s: &Surface,
        se: &Extent2d,
        budget: &mut Budget,
    ) -> Vec<CurveSurfaceHit> {
        let stop = Stop::new();
        let res = Resolution::DEFAULT;
        let d = Proofs::Sample.fork_decision(
            DecisionSite::PointClass,
            budget,
            (),
            |_, ()| -> Result<_, core::convert::Infallible> { unreachable!("Sample samples") },
            |budget, licence, ()| {
                let hits = intersect_line_sampled(licence, line, ce, s, se, res, budget, &stop);
                Ok(licence.unproved(hits))
            },
        );
        let d = d.unwrap_or_else(|e| match e {});
        assert!(d.is_sampled());
        d.settle_with(|_| {}).unwrap()
    }

    /// The crossings `intersect_line_sampled` finds on `n` against the certified search's,
    /// for 60 lines from a box around `n` (scaled by `size`) through it: the crossings found
    /// and the work units of each.
    fn agree(n: NurbsSurface<3>, size: f64, seed: u64) -> (usize, u64, u64) {
        let se = n.domain();
        let s = Surface::Nurbs(Arc::new(n));
        let mut rng = Rng::new(seed);
        let (mut found, mut certified_units, mut sampled_units) = (0, 0, 0);
        for _ in 0..60 {
            let mut r = |lo: f64, hi: f64| size * (lo + (hi - lo) * rng.next_f64());
            let o = Point3::new(r(-0.2, 1.2), r(-0.2, 1.2), r(-1.0, 1.0));
            let aim = Point3::new(r(0.1, 0.9), r(0.1, 0.9), r(-0.2, 0.2));
            let Ok(line) = Line::new(o, (aim - o).normalized().unwrap().as_vec()) else {
                continue;
            };
            let line = Curve::Line(line);
            let ce = Extent1d::new(0.0, 4.0 * size).unwrap();
            let mut budget = Budget::unlimited();
            let res = Resolution::DEFAULT;
            let want =
                intersect_curve(&line, &ce, &s, &se, res, &mut budget, &Stop::new()).unwrap();
            certified_units += budget.used();
            let mut budget = Budget::unlimited();
            let got = sampled(&line, &ce, &s, &se, &mut budget);
            sampled_units += budget.used();
            let t = |h: &[CurveSurfaceHit]| -> Vec<f64> {
                h.iter()
                    .filter_map(|h| match h {
                        CurveSurfaceHit::Point {
                            t,
                            contact: Contact::Crossing,
                            ..
                        } => Some(*t),
                        _ => None,
                    })
                    .collect()
            };
            let (w, g) = (t(&want), t(&got));
            assert_eq!(w.len(), g.len(), "{o:?} {aim:?}: {want:?} {got:?}");
            for (a, b) in w.iter().zip(&g) {
                assert!((a - b).abs() < 1e-6 * size, "{o:?} {aim:?}: {a} {b}");
            }
            found += w.len();
        }
        (found, certified_units, sampled_units)
    }

    /// Row PF3769: the pin's ray fire on a NURBS surface finds the certified search's
    /// crossings, at the same places: lines steep and shallow, crossing once, twice in one
    /// patch and not at all.
    #[test]
    fn a_sampled_ray_finds_the_certified_crossings() {
        let (found, _, _) = agree(rolling(6), 1.0, 0x3769);
        assert!(found > 60, "{found}");
    }

    /// Row PF3769: a wide rational patch of degree 1 across (a ruled loft between two cubic
    /// rails, one Bezier patch 40 units on a side, as the parts whose rays the earlier grid
    /// missed): every crossing the certified search finds, the ray fire finds.
    #[test]
    fn a_sampled_ray_meets_a_wide_rational_ruled_patch() {
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..4_u8 {
            let x = f64::from(i) / 3.0;
            for (j, y) in [0.0, 1.0].into_iter().enumerate() {
                let z = if j == 0 {
                    0.3 * fmath::sin(5.0 * x)
                } else {
                    -0.25 * x
                };
                points.push([40.0 * x, 40.0 * y, 40.0 * z]);
                weights.push(if i % 3 == 0 {
                    1.0
                } else {
                    0.6 + 0.3 * j as f64
                });
            }
        }
        let w = Some(Net::new(4, 2, weights).unwrap());
        let n = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), w).unwrap();
        let (found, _, _) = agree(n, 40.0, 0x15858);
        assert!(found > 40, "{found}");
    }
}
