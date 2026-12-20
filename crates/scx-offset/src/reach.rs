// Written for solidcorex. Apache-2.0.
//! How far an offset of a convex body of planes reaches (research 80 `OF3a`, the reach).
//!
//! A convex solid bounded by planes is the intersection of its faces' half-spaces
//! `n_i . x <= h_i`, with `n_i` the outward unit normal. Offsetting face `i` by `d_i` away
//! from the material moves its plane to `h_i + d_i`, and the offset with extended joins is
//! the intersection of the moved half-spaces, whatever the topology becomes. That holds a
//! solid exactly when the largest ball inside it has a positive radius:
//!
//! ```text
//! t* = max t  subject to  n_i . x + t <= h_i + d_i  for every face i
//! ```
//!
//! a linear programme in `(x, t)`. Its optimum is at a vertex where four constraints are
//! tight; each 4-subset is solved (Gaussian elimination with partial pivoting) and kept when
//! it satisfies every constraint. Deterministic, and exact up to the rounding of that solve in
//! floats (the radius `t` is a float quotient of 4 x 4 determinants, not an enclosure); the cost is `C(m, 4)` subsets times
//! `m` constraint reads for `m` faces, each read one budget unit. There is no cap: the
//! budget decides.
//!
//! Sources: the half-space form is the standard reading of a convex polyhedron (Ziegler,
//! *Lectures on Polytopes*, §1); the largest inscribed ball as an LP is the Chebyshev centre
//! (Boyd and Vandenberghe, *Convex Optimization*, §8.5.1). The pin's offset has no such
//! test: it refuses by fixed caps on how far a face may travel.

use scx_brep::{Brep, FaceId, FaceSide};
use scx_num::budget::{Budget, Exhausted};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

/// What the reach found for a convex body of planes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Reach {
    /// The offset holds a solid whose largest inscribed ball has this radius (mm).
    Solid {
        /// The radius.
        inner: f64,
    },
    /// The offset leaves no solid at the resolution: the moved half-spaces miss each other by
    /// `short` (mm, at least zero; zero is a set whose largest inscribed ball has a diameter
    /// under the zone, thinner than the resolution at every point).
    Empty {
        /// How far short.
        short: f64,
    },
}

/// The reach of `asks` on `body` when it is one convex solid bounded by planes, else `None`
/// (the reach is not built for it).
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn convex_reach(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Option<Reach>, Exhausted> {
    let tol = body.resolution().xsect().mm();
    let mut planes: Vec<(Vec3, f64)> = Vec::with_capacity(body.faces().len());
    let mut sited: Vec<Sited> = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let Surface::Plane(pl) = face.surface() else {
            return Ok(None);
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => z,
            (true, false) => -z,
            _ => return Ok(None),
        };
        let d = asks
            .iter()
            .find(|(f, _)| *f == face.id())
            .map_or(0.0, |(_, d)| d.mm());
        let h = n.dot(pl.frame().origin().to_vec());
        planes.push((n, h + d));
        sited.push((n, pl.frame().origin().to_vec(), d, 1.0));
        budget.charge(1)?;
    }
    // Convex: every vertex is behind every face's own plane.
    let unmoved: Vec<(Vec3, f64)> = body
        .faces()
        .zip(&planes)
        .map(|(face, &(n, _))| {
            let Surface::Plane(pl) = face.surface() else {
                unreachable!("every face was read as a plane above")
            };
            (n, n.dot(pl.frame().origin().to_vec()))
        })
        .collect();
    for v in body.vertices() {
        for &(n, h) in &unmoved {
            budget.charge(1)?;
            if n.dot(v.point().to_vec()) > h + tol {
                return Ok(None);
            }
        }
    }
    // One measure for "thinner than the resolution" (the coordinator's 12-12 ruling, row
    // PF3362): the cavity's full signed thickness, the inscribed ball's diameter `2 t`. The
    // programme is solved about the body's own centre and its optimum bounded both ways
    // ([`largest`], zzJX 1), so a body far from the origin reads as it does at it; each band is
    // read only where both bounds fall in it: at or above the zone a solid; under it either way
    // gone (`short` under half the zone); at or past `-zone` the walls cross (`short` the most
    // they may overshoot, so the room it gives is short of the meeting, never past it). Bounds
    // across a band's edge decide nothing (`None`): the caller keeps a named refusal.
    let zone = body.resolution().zone().mm();
    Ok(largest(&local(body, &sited), budget)?.and_then(|o| {
        if 2.0 * o.lo >= zone {
            Some(Reach::Solid { inner: o.lo })
        } else if 2.0 * o.hi < zone && 2.0 * o.lo > -zone {
            Some(Reach::Empty {
                short: (-o.lo).max(0.0),
            })
        } else if 2.0 * o.hi <= -zone {
            Some(Reach::Empty { short: -o.lo })
        } else {
            None
        }
    }))
}

/// A face's plane as read: its outward normal `n`, a point `q` on it, the distance `d` it
/// moves away from the material, and its share `c` of the programme's variable.
type Sited = (Vec3, Vec3, f64, f64);

/// The rows `(n, h, c)` of `n . x + c t <= h` about the centre `o` of `body`'s vertices,
/// `h = n . (q - o) + d`, each with the bound on its rounding, and the radius about `o` of the
/// vertices: the programme in coordinates local to the body, its offsets and their rounding on
/// the body's scale, not the world's (zzJX 1: a body 500 m from the origin read its planes'
/// offsets to 5e-4 mm in world coordinates).
fn local(body: &Brep, planes: &[Sited]) -> Local {
    let pts: Vec<Vec3> = body.vertices().map(|v| v.point().to_vec()).collect();
    #[allow(clippy::cast_precision_loss)]
    let k = pts.len().max(1) as f64;
    let o = pts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p) * (1.0 / k);
    let spread = pts.iter().map(|&p| (p - o).length()).fold(0.0, f64::max);
    let eps = f64::EPSILON;
    let (rows, slop) = planes
        .iter()
        .map(|&(n, q, d, c)| {
            // `q - o` split error-free, its error terms carried by `|n|`
            let parts =
                [(q.x, o.x), (q.y, o.y), (q.z, o.z)].map(|(a, b)| scx_num::eft::two_sum(a, -b));
            let (h, dh) = bounded_dot(
                &[n.x, n.y, n.z, 1.0],
                &[parts[0].0, parts[1].0, parts[2].0, d],
            );
            let carried =
                (n.x * parts[0].1).abs() + (n.y * parts[1].1).abs() + (n.z * parts[2].1).abs();
            ((n, h, c), dh + carried * (1.0 + 4.0 * eps))
        })
        .unzip();
    Local { rows, slop, spread }
}

/// A row `(n, h, c)` of a programme `n . x + c t <= h`.
type Row = (Vec3, f64, f64);

/// A programme's rows in coordinates local to its body, the bound on each row's `h`'s
/// rounding, and the body's radius there.
struct Local {
    rows: Vec<Row>,
    slop: Vec<f64>,
    spread: f64,
}

/// Bounds on a programme's optimum: `lo <= max t <= hi` ([`largest`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Optimum {
    lo: f64,
    hi: f64,
}

/// The wall at which the faces of `asks` on `body` meet when it is one convex solid bounded
/// by planes, each moved into the material by its ask's share of `wall` (`|d| / wall`, one on
/// an inward shell) and every other face (an open one) left: the largest `s` with a point
/// `x` where `n_i . x + s m_i <= h_i` for every face, `m_i` its share (zzJN Q2: the actual
/// moving supports, so a face that stays slows the meeting, unlike the overshoot `short` of
/// [`Reach::Empty`], which reads the inscribed ball shrinking at unit speed). At that wall the
/// moved half-spaces hold a set of no volume. A linear programme in `(x, s)`, solved as
/// [`convex_reach`]'s about the body's centre; the lower bound of its optimum is returned, so
/// the wall named is never past the meeting (zzJX 1); `None` where the body is not such a
/// solid, no face moves, or the bounds are not read.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn meets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    wall: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, Exhausted> {
    if !(wall.is_finite() && wall > 0.0) {
        return Ok(None);
    }
    let tol = body.resolution().xsect().mm();
    let mut rows: Vec<(Vec3, f64, f64)> = Vec::with_capacity(body.faces().len());
    let mut sited: Vec<Sited> = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let Surface::Plane(pl) = face.surface() else {
            return Ok(None);
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => z,
            (true, false) => -z,
            _ => return Ok(None),
        };
        let share = asks
            .iter()
            .find(|(f, _)| *f == face.id())
            .map_or(0.0, |(_, d)| -d.mm() / wall);
        rows.push((n, n.dot(pl.frame().origin().to_vec()), share));
        sited.push((n, pl.frame().origin().to_vec(), 0.0, share));
        budget.charge(1)?;
    }
    if rows.iter().all(|r| r.2 <= 0.0) {
        return Ok(None);
    }
    // Convex: every vertex is behind every face's own plane (as [`convex_reach`]).
    for v in body.vertices() {
        for &(n, h, _) in &rows {
            budget.charge(1)?;
            if n.dot(v.point().to_vec()) > h + tol {
                return Ok(None);
            }
        }
    }
    Ok(largest(&local(body, &sited), budget)?
        .filter(|o| o.hi.is_finite() && o.lo.is_finite())
        .map(|o| o.lo))
}

/// Bounds on `max t` subject to `n . x + c t <= h` for each local row `(n, h, c)` (`c` zero or
/// positive), or `None` when no 4-subset gives a vertex feasible to rounding (zzJX 1).
///
/// **The lower bound.** Each 4-subset's vertex point `p` is solved (Cramer), and the greatest
/// `t` it holds read ([`holds`]): the least `(h - n . p) / c` over the rows that move
/// (`c > 0`), each less its rounding (bounded from error-free products and sums,
/// [`bounded_dot`], so nothing where the floats are exact, with each row's `h`'s own,
/// [`local`]), so `(p, t)` is feasible; a fixed row (`c` zero, an open face) is held to
/// `eta`, a millionth of a millionth of the body's size, a relaxation of its plane ten million
/// times under the zone. The point with the greatest bound is kept, and read again a hair inside
/// any of its rows whose multiplier (below) is nothing (tight only by degeneracy).
///
/// **The upper bound** is weak duality at that vertex: multipliers `y >= 0` on its four rows
/// with `sum y (n, c) = (0, 0, 0, 1)` (solved, clamped at zero; a multiplier below `-1e-9`
/// leaves the bound open, `hi` infinite) give, for every feasible `(x, t)`,
/// `t sum y c <= sum y h - (sum y n) . x`, so `t <= (sum y h + |sum y n| X) / sum y c` with
/// the sums' rounding (error-free products and sums, [`bounded_dot`]) and each row's `h`'s
/// rounding ([`local`]) added, where `X` bounds `|x|` at the optimum: `10^6 (1 + spread +
/// |lo|)`, which holds unless two faces meet at under a microradian. Where `sum y n` is exact
/// (normals along the axes) that term is nothing; otherwise it is the residual's rounding
/// times `X`.
fn largest(prog: &Local, budget: &mut Budget) -> Result<Option<Optimum>, Exhausted> {
    let planes = &prog.rows;
    let m = planes.len() as u64;
    let eps = f64::EPSILON;
    let eta = 1e-12 * (1.0 + prog.spread);
    // (the vertex's rows, its lower bound)
    let mut best: Option<([Row; 4], Vec3, f64)> = None;
    let slop_of = |row: Row| {
        planes
            .iter()
            .zip(&prog.slop)
            .find(|(r, _)| **r == row)
            .map_or(0.0, |(_, &s)| s)
    };
    for (i, &a) in planes.iter().enumerate() {
        for (j, &b) in planes.iter().enumerate().skip(i + 1) {
            for (k, &c) in planes.iter().enumerate().skip(j + 1) {
                for &d in planes.iter().skip(k + 1) {
                    budget.charge(m)?;
                    let four = [a, b, c, d];
                    let Some((p, _)) = solve4(four) else {
                        continue;
                    };
                    if let Some(lower) = holds(prog, p, eta)
                        && best.is_none_or(|(_, _, b)| lower > b)
                    {
                        best = Some((four, p, lower));
                    }
                }
            }
        }
    }
    let Some((rows, p, lo)) = best else {
        return Ok(None);
    };
    // A row of the vertex whose multiplier is nothing is tight there only by degeneracy (a
    // box's centre is a vertex of none of its faces' pairs): its plane's rounding at `p` would
    // cost the bound for nothing, so the point is also read a hair inside it, and the better
    // bound kept.
    let lo = dual(rows).map_or(lo, |y| {
        let away = y
            .iter()
            .zip(&rows)
            .filter(|(yk, _)| **yk == 0.0)
            .fold(Vec3::new(0.0, 0.0, 0.0), |a, (_, r)| a - r.0);
        let hair = 1e-9 * (1.0 + prog.spread);
        holds(prog, p + away * hair, eta).map_or(lo, |l| l.max(lo))
    });
    let hi = dual(rows).map_or(f64::INFINITY, |y| {
        // each sum with the bound on its rounding, from error-free products and sums
        let col = |f: &dyn Fn(Row) -> f64| bounded_dot(&y, &rows.map(f));
        let gx = col(&|r| r.0.x);
        let gy = col(&|r| r.0.y);
        let gz = col(&|r| r.0.z);
        let (s, ds) = col(&|r| r.2);
        let (big_h, dh) = col(&|r| r.1);
        let slop: f64 = y.iter().zip(rows).map(|(&yk, r)| yk * slop_of(r)).sum();
        let g = [gx, gy, gz]
            .iter()
            .map(|&(v, dv)| v.abs() + dv)
            .sum::<f64>();
        let x = 1e6 * (1.0 + prog.spread + lo.abs());
        if s - ds <= 0.5 {
            return f64::INFINITY;
        }
        let top = big_h + dh + g * x + slop * (1.0 + 4.0 * eps);
        let below = s - ds;
        // the division's own rounding, outward (none by one, which is exact)
        if below == 1.0 {
            top
        } else {
            let hi = top / below;
            hi + 2.0 * eps * hi.abs()
        }
    });
    Ok(Some(Optimum { lo, hi: hi.max(lo) }))
}

/// The greatest `t` the point `p` holds in the programme `prog`, as a lower bound: each moving
/// row's `(h - n . p) / c` less its rounding, so `(p, t)` is feasible; `None` where a fixed row
/// (`c` zero, an open face) is not held to `eta` or no row moves.
fn holds(prog: &Local, p: Vec3, eta: f64) -> Option<f64> {
    let mut lower = f64::INFINITY;
    for (&(n, h, c), &slop) in prog.rows.iter().zip(&prog.slop) {
        let (q, dq) = bounded_dot(&[n.x, n.y, n.z, -1.0], &[p.x, p.y, p.z, h]);
        let e = dq + slop;
        if c > 0.0 {
            let room = -q - e;
            lower = lower.min(if c == 1.0 {
                room
            } else {
                (room / c).next_down()
            });
        } else if q > e + eta {
            return None;
        }
    }
    lower.is_finite().then_some(lower)
}

/// `sum y_k a_k` and a bound on its rounding: each product and partial sum split error-free
/// (`scx_num::eft`), the error terms summed in floats, whose own rounding is second order.
fn bounded_dot(y: &[f64], a: &[f64]) -> (f64, f64) {
    let (mut hi, mut lo, mut mag) = (0.0, 0.0, 0.0);
    for (&yk, &ak) in y.iter().zip(a) {
        let (p, e) = scx_num::eft::two_prod(yk, ak);
        let (s, f) = scx_num::eft::two_sum(hi, p);
        hi = s;
        lo += e + f;
        mag += e.abs() + f.abs();
    }
    // (the error terms' float sum is off by at most `n eps mag`; the last add is split too)
    let (v, err) = scx_num::eft::two_sum(hi, lo);
    (v, 8.0 * f64::EPSILON * mag + err.abs())
}

/// The multipliers `y` of four rows with `sum y_k (n_k, c_k) = (0, 0, 0, 1)` (Cramer on the
/// transposed system), clamped at zero, or `None` where the rows are singular or a multiplier
/// is below `-1e-9` (the vertex is not shown optimal).
fn dual(rows: [(Vec3, f64, f64); 4]) -> Option<[f64; 4]> {
    let cols = rows.map(|(n, _, c)| [n.x, n.y, n.z, c]);
    let det = det4(cols[0], cols[1], cols[2], cols[3]);
    if det.abs() < 1e-12 {
        return None;
    }
    let e = [0.0, 0.0, 0.0, 1.0];
    let y = [
        det4(e, cols[1], cols[2], cols[3]) / det,
        det4(cols[0], e, cols[2], cols[3]) / det,
        det4(cols[0], cols[1], e, cols[3]) / det,
        det4(cols[0], cols[1], cols[2], e) / det,
    ];
    if y.iter().any(|&v| v.is_nan() || v < -1e-9) {
        return None;
    }
    Some(y.map(|v| v.max(0.0)))
}

/// The solution `(x, t)` of `n_k . x + c_k t = h_k` for four rows by Cramer's rule, or
/// `None` when they are singular (the rows' normals are unit and `c_k` at most one, so the
/// determinant is on the scale of one).
fn solve4(rows: [(Vec3, f64, f64); 4]) -> Option<(Vec3, f64)> {
    let cx = rows.map(|r| r.0.x);
    let cy = rows.map(|r| r.0.y);
    let cz = rows.map(|r| r.0.z);
    let c1 = rows.map(|r| r.2);
    let ch = rows.map(|r| r.1);
    let det = det4(cx, cy, cz, c1);
    if det.abs() < 1e-12 {
        return None;
    }
    let p = Vec3::new(
        det4(ch, cy, cz, c1) / det,
        det4(cx, ch, cz, c1) / det,
        det4(cx, cy, ch, c1) / det,
    );
    Some((p, det4(cx, cy, cz, ch) / det))
}

/// The determinant of the 4 x 4 matrix with these columns, by its first column's cofactors.
fn det4(a: [f64; 4], b: [f64; 4], c: [f64; 4], d: [f64; 4]) -> f64 {
    // Each column without row 0, 1, 2, 3 in turn.
    let drop = |x: [f64; 4]| {
        [
            [x[1], x[2], x[3]],
            [x[0], x[2], x[3]],
            [x[0], x[1], x[3]],
            [x[0], x[1], x[2]],
        ]
    };
    let det3 = |b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
        b[0] * (c[1] * d[2] - c[2] * d[1]) - b[1] * (c[0] * d[2] - c[2] * d[0])
            + b[2] * (c[0] * d[1] - c[1] * d[0])
    };
    let ([b0, b1, b2, b3], [c0, c1, c2, c3], [d0, d1, d2, d3]) = (drop(b), drop(c), drop(d));
    a[0] * det3(b0, c0, d0) - a[1] * det3(b1, c1, d1) + a[2] * det3(b2, c2, d2)
        - a[3] * det3(b3, c3, d3)
}
