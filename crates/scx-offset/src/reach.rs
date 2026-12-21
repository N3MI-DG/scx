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
//! tight; each 4-subset is solved in floats to pick candidates, and the optimum is then bounded
//! both ways in exact arithmetic (a basis's dual weights shown non-negative by exact signs, its
//! vertex shown feasible; [`largest`]). Deterministic; the cost is `C(m, 4)` subsets times
//! `m` constraint reads for `m` faces, each read one budget unit. There is no cap: the
//! budget decides.
//!
//! Sources: the half-space form is the standard reading of a convex polyhedron (Ziegler,
//! *Lectures on Polytopes*, §1); the largest inscribed ball as an LP is the Chebyshev centre
//! (Boyd and Vandenberghe, *Convex Optimization*, §8.5.1). The pin's offset has no such
//! test: it refuses by fixed caps on how far a face may travel.

use core::cmp::Ordering;
use scx_brep::{Brep, FaceId, FaceSide};

use scx_num::budget::{Budget, Exhausted};
use scx_num::expansion::Expansion;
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
    /// under the zone, thinner than the resolution at every point). Under half the zone where
    /// the gap is shown under it, at or over it where the walls are shown to cross by the zone.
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
    // programme is solved about the body's own centre and its optimum bounded both ways in
    // exact arithmetic ([`largest`], zzJX 1, zzKK), so a body far from the origin reads as it
    // does at it; each band is read only where both bounds fall in it, each compared with the
    // band's edge exactly: at or above the zone a solid; under it either way gone (`short`
    // under half the zone); at or past `-zone` the walls cross (`short` the most they may
    // overshoot, so the room it gives is short of the meeting, never past it). Bounds across a
    // band's edge decide nothing (`None`): the caller keeps a named refusal.
    let half = body.resolution().zone().mm() * 0.5;
    Ok(largest(&local(body, &sited), budget)?.and_then(|o| band(&o, half)))
}

/// The band an optimum of the inscribed ball's programme lies in, `half` half the zone
/// ([`convex_reach`]); `None` where its bounds lie across a band's edge.
fn band(o: &Optimum, half: f64) -> Option<Reach> {
    let (lo, hi) = (&o.lo, o.hi.as_ref());
    let hi_is = |edge: f64, fits: &[Ordering]| hi.is_some_and(|h| fits.contains(&h.cmp_to(edge)));
    if lo.cmp_to(half) != Ordering::Less {
        Some(Reach::Solid { inner: lo.down() })
    } else if hi_is(half, &[Ordering::Less]) && lo.cmp_to(-half) == Ordering::Greater {
        // the band is decided exactly; its double is held under half the zone so that
        // every reader of `short` reads the same band (zzKK 2a: `-Z/2 + d/2` read as
        // `-Z/2` crossed the edge)
        Some(Reach::Empty {
            short: (-lo.down()).clamp(0.0, half.next_down()),
        })
    } else if hi_is(-half, &[Ordering::Less, Ordering::Equal]) {
        Some(Reach::Empty { short: -lo.down() })
    } else {
        None
    }
}

/// A convex piece of a body of planes (a kept term of its faces' sides, `crate::terms`): each
/// side's outward unit normal, a point on its plane, and the body's faces on it.
pub(crate) type Piece = Vec<(Vec3, Vec3, Vec<FaceId>)>;

/// How far each side of `piece` moves away from the material under `asks`: the ask of its
/// faces, zero where none is asked (an open face stays); `None` where its faces' asks differ.
fn moves(piece: &Piece, asks: &[(FaceId, Length)]) -> Option<Vec<f64>> {
    piece
        .iter()
        .map(|(_, _, faces)| {
            let mut d: Option<f64> = None;
            for f in faces {
                let at = asks
                    .iter()
                    .find(|(g, _)| g == f)
                    .map_or(0.0, |(_, d)| d.mm());
                match d {
                    Some(e) if e != at => return None,
                    _ => d = Some(at),
                }
            }
            Some(d.unwrap_or(0.0))
        })
        .collect()
}

/// The reach of `asks` on `body` read as the union of the convex `pieces` (a body of planes
/// that is no convex solid, row PF6299): its extended offset is the union of the pieces' own
/// (each piece's sides moved, `crate::terms`), so it holds a solid where one piece's offset
/// does, the largest inscribed ball of them all; it is empty where every piece's is, short by
/// the least of theirs. Each piece is read as [`convex_reach`] reads a convex body, about
/// `body`'s centre. `None` where a piece's bounds decide no band and no piece holds a solid,
/// or its faces' asks differ.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn union_reach(
    body: &Brep,
    pieces: &[Piece],
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Option<Reach>, Exhausted> {
    let half = body.resolution().zone().mm() * 0.5;
    let mut solid: Option<f64> = None;
    let mut short: Option<f64> = None;
    let mut undecided = false;
    for piece in pieces {
        let Some(d) = moves(piece, asks) else {
            return Ok(None);
        };
        let sited: Vec<Sited> = piece
            .iter()
            .zip(d)
            .map(|(&(n, q, _), d)| (n, q, d, 1.0))
            .collect();
        budget.charge(sited.len() as u64)?;
        match largest(&local(body, &sited), budget)?.and_then(|o| band(&o, half)) {
            Some(Reach::Solid { inner }) => solid = Some(solid.map_or(inner, |s| s.max(inner))),
            Some(Reach::Empty { short: s }) => short = Some(short.map_or(s, |m| m.min(s))),
            None => undecided = true,
        }
    }
    Ok(match (solid, short) {
        (Some(inner), _) => Some(Reach::Solid { inner }),
        (None, Some(short)) if !undecided => Some(Reach::Empty { short }),
        _ => None,
    })
}

/// The wall at which the faces of `asks` on `body`, read as the union of the convex `pieces`,
/// meet ([`meets`] of each piece, the open faces staying): the greatest of the pieces'
/// meetings, past which no piece's offset holds a solid (row PF6299). `None` where a piece's
/// is not read, no face moves, or a side's faces' asks differ.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn union_meets(
    body: &Brep,
    pieces: &[Piece],
    asks: &[(FaceId, Length)],
    wall: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, Exhausted> {
    if !(wall.is_finite() && wall > 0.0) {
        return Ok(None);
    }
    let mut at: Option<f64> = None;
    for piece in pieces {
        let Some(d) = moves(piece, asks) else {
            return Ok(None);
        };
        if d.iter().all(|&d| d >= 0.0) {
            return Ok(None);
        }
        let sited: Vec<Sited> = piece
            .iter()
            .zip(d)
            .map(|(&(n, q, _), d)| (n, q, 0.0, -d / wall))
            .collect();
        budget.charge(sited.len() as u64)?;
        let Some(meet) = largest(&local(body, &sited), budget)?
            .filter(|o| o.hi.is_some())
            .map(|o| o.lo.down())
            .filter(|lo| lo.is_finite())
        else {
            return Ok(None);
        };
        at = Some(at.map_or(meet, |a| a.max(meet)));
    }
    Ok(at)
}

/// A face's plane as read: its outward normal `n`, a point `q` on it, the distance `d` it
/// moves away from the material, and its share `c` of the programme's variable.
type Sited = (Vec3, Vec3, f64, f64);

/// The rows `n . x + c t <= h` about the centre `o` of `body`'s vertices,
/// `h = n . (q - o) + d` held exactly ([`Expansion`]), each with the nearest double for the
/// float solve, and the radius about `o` of the vertices: the programme in coordinates local
/// to the body (zzJX 1: a body 500 m from the origin read its planes' offsets to 5e-4 mm in
/// world coordinates), the same programme as the body's exactly, translated by `o`.
fn local(body: &Brep, planes: &[Sited]) -> Local {
    let pts: Vec<Vec3> = body.vertices().map(|v| v.point().to_vec()).collect();
    #[allow(clippy::cast_precision_loss)]
    let k = pts.len().max(1) as f64;
    let o = pts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p) * (1.0 / k);
    let spread = pts.iter().map(|&p| (p - o).length()).fold(0.0, f64::max);
    let rows = planes
        .iter()
        .map(|&(n, q, d, c)| {
            let exact = [(n.x, q.x, o.x), (n.y, q.y, o.y), (n.z, q.z, o.z)]
                .iter()
                .fold(Expansion::of(d), |acc, &(nk, qk, ok)| {
                    acc.add(&Expansion::of(nk).mul(&Expansion::difference(qk, ok)))
                });
            Plane::new(n, exact, c)
        })
        .collect();
    Local { rows, spread }
}

/// A row `(n, h, c)` of a programme `n . x + c t <= h`, `h` the double nearest the row's
/// exact offset.
type Row = (Vec3, f64, f64);

/// A row `n . x + c t <= h` of a programme, its offset `h` exactly and the double nearest it.
#[derive(Debug, Clone)]
struct Plane {
    n: Vec3,
    h: f64,
    c: f64,
    exact: Expansion,
}

impl Plane {
    fn new(n: Vec3, exact: Expansion, c: f64) -> Self {
        let h = exact.quotient(&Expansion::of(1.0));
        Plane { n, h, c, exact }
    }

    /// The row in doubles, for the float solve.
    fn row(&self) -> Row {
        (self.n, self.h, self.c)
    }

    /// Whether the row moves (`c` positive) rather than stays (an open face).
    fn moves(&self) -> bool {
        self.c > 0.0
    }

    /// `h - n . p` at the double point `p`, exactly.
    fn residual(&self, p: Vec3) -> Expansion {
        let n = self.n;
        [(n.x, p.x), (n.y, p.y), (n.z, p.z)]
            .iter()
            .fold(self.exact.clone(), |acc, &(a, b)| {
                acc.sub(&Expansion::of(a).mul(&Expansion::of(b)))
            })
    }
}

/// A programme's rows in coordinates local to its body, and the body's radius there.
struct Local {
    rows: Vec<Plane>,
    spread: f64,
}

/// A value `num / den` held exactly, `den` positive.
#[derive(Debug, Clone)]
struct Ratio {
    num: Expansion,
    den: Expansion,
}

impl Ratio {
    /// How the value compares with the double `edge`, exactly.
    fn cmp_to(&self, edge: f64) -> Ordering {
        self.num
            .sub(&self.den.mul(&Expansion::of(edge)))
            .sign()
            .cmp(&0)
    }

    /// Whether the value is under `other`'s, exactly.
    fn under(&self, other: &Ratio) -> bool {
        self.num
            .mul(&other.den)
            .sub(&other.num.mul(&self.den))
            .sign()
            < 0
    }

    /// A double at or under the value (the nearest read, stepped down until it is shown
    /// under exactly), or minus infinity.
    fn down(&self) -> f64 {
        let mut v = self.num.quotient(&self.den);
        for _ in 0..64 {
            if !v.is_finite() {
                break;
            }
            if self.cmp_to(v) != Ordering::Less {
                return v;
            }
            v = v.next_down();
        }
        f64::NEG_INFINITY
    }
}

/// Bounds on a programme's optimum, each exact: `lo <= max t <= hi`, `hi` open (`None`)
/// where no dual certificate was found ([`largest`]).
#[derive(Debug, Clone)]
struct Optimum {
    lo: Ratio,
    hi: Option<Ratio>,
}

/// The wall at which the faces of `asks` on `body` meet when it is one convex solid bounded
/// by planes, each moved into the material by its ask's share of `wall` (`|d| / wall`, one on
/// an inward shell) and every other face (an open one) left: the largest `s` with a point
/// `x` where `n_i . x + s m_i <= h_i` for every face, `m_i` its share (zzJN Q2: the actual
/// moving supports, so a face that stays slows the meeting, unlike the overshoot `short` of
/// [`Reach::Empty`], which reads the inscribed ball shrinking at unit speed). At that wall the
/// moved half-spaces hold a set of no volume. A linear programme in `(x, s)`, solved as
/// [`convex_reach`]'s about the body's centre; a double at or under the lower bound of its
/// optimum is returned, so the wall named is never past the meeting (zzJX 1); `None` where the
/// body is not such a solid, no face moves, or the bounds are not read.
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
        .filter(|o| o.hi.is_some())
        .map(|o| o.lo.down())
        .filter(|lo| lo.is_finite()))
}

/// Exact bounds on `max t` subject to `n . x + c t <= h` for each row (`c` zero or positive),
/// or `None` when no point is shown feasible (zzJX 1, zzKK).
///
/// Every 4-subset of rows is solved in floats (Cramer) for its vertex `(p, t)`: that picks the
/// candidates; nothing read in floats is a bound.
///
/// **A basis.** The rows' matrix `A` (rows `(n, c)`, doubles) has its cofactors and
/// determinant computed exactly ([`Expansion`]). Its dual weights `y = A^-T e_4` (so
/// `sum y (n, c) = (0, 0, 0, 1)` exactly) are shown non-negative by the exact signs of their
/// numerators and the determinant; then for every feasible `(x, t)`,
/// `t = sum y (n . x + c t) <= sum y h`: an upper bound with no bound on `x` needed, the exact
/// quotient `sum y h` held as a [`Ratio`] (zzKK 1). If the vertex itself (exact, by Cramer)
/// satisfies every row exactly, it is feasible and the two bounds are one: the optimum exactly.
/// Candidates whose float weights are not below `-1e-9` are tried in order of their float `t`.
///
/// **Otherwise the lower bound** is the float vertex with the greatest float bound, read
/// exactly: a fixed row (`c` zero, an open face) it does not satisfy exactly moves it toward
/// the centre, inside every face of the body, by the least share that is then shown to (zzKK
/// 2b: a point outside a fixed plane is no witness); the bound is the least `(h - n . p) / c`
/// over the moving rows, each exact.
fn largest(prog: &Local, budget: &mut Budget) -> Result<Option<Optimum>, Exhausted> {
    let planes = &prog.rows;
    let m = planes.len() as u64;
    // the float vertex with the greatest float bound, and the dual-feasible candidates
    let mut best: Option<(Vec3, f64)> = None;
    let mut duals: Vec<([&Plane; 4], f64)> = Vec::new();
    for (i, a) in planes.iter().enumerate() {
        for (j, b) in planes.iter().enumerate().skip(i + 1) {
            for (k, c) in planes.iter().enumerate().skip(j + 1) {
                for d in planes.iter().skip(k + 1) {
                    budget.charge(m)?;
                    let four = [a, b, c, d];
                    let rows = four.map(Plane::row);
                    let Some((p, t)) = solve4(rows) else {
                        continue;
                    };
                    if let Some(lower) = reads(prog, p)
                        && best.is_none_or(|(_, b)| lower > b)
                    {
                        best = Some((p, lower));
                    }
                    if t.is_finite() && dual(rows).is_some() {
                        duals.push((four, t));
                    }
                }
            }
        }
    }
    duals.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut hi: Option<(Ratio, f64)> = None;
    for &(four, t) in &duals {
        // past the least certified bound by more than its float reading's error: none better
        if let Some(&(_, at)) = hi.as_ref()
            && t > at + 1e-9 * (1.0 + prog.spread + at.abs())
        {
            break;
        }
        budget.charge(m)?;
        let Some((value, vertex)) = basis(four) else {
            continue;
        };
        if feasible(prog, &vertex) {
            return Ok(Some(Optimum {
                lo: value.clone(),
                hi: Some(value),
            }));
        }
        if hi.as_ref().is_none_or(|(h, _)| value.under(h)) {
            hi = Some((value, t));
        }
    }
    let lo = best.and_then(|(p, _)| witness(prog, p));
    Ok(lo.map(|lo| Optimum {
        lo,
        hi: hi.map(|(h, _)| h),
    }))
}

/// The float bound the point `p` holds: the least `(h - n . p) / c` over the moving rows, or
/// `None` where a fixed row misses it by more than a millionth of a millionth of the body's
/// size or no row moves. A choice among candidates, not a bound.
fn reads(prog: &Local, p: Vec3) -> Option<f64> {
    let slack = 1e-12 * (1.0 + prog.spread);
    let mut lower = f64::INFINITY;
    for row in &prog.rows {
        let (n, h, c) = row.row();
        let r = h - n.dot(p);
        if row.moves() {
            lower = lower.min(r / c);
        } else if r < -slack {
            return None;
        }
    }
    lower.is_finite().then_some(lower)
}

/// An exact lower bound from the float point `p`: moved toward the centre (the origin, inside
/// every face of the body) by the least share shown to satisfy every fixed row exactly, then
/// the least `(h - n . p) / c` over the moving rows, exact. `None` where no share up to a
/// millionth is shown, or no row moves.
fn witness(prog: &Local, p: Vec3) -> Option<Ratio> {
    let holds = |at: Vec3| {
        prog.rows
            .iter()
            .filter(|r| !r.moves())
            .all(|r| r.residual(at).sign() >= 0)
    };
    let mut share = prog
        .rows
        .iter()
        .filter(|r| !r.moves())
        .map(|r| (r.n.dot(p), r.h))
        .filter(|&(a, h)| a > h && h > 0.0)
        .map(|(a, h)| (a - h) / a)
        .fold(0.0_f64, f64::max);
    let mut at = p * (1.0 - share);
    for _ in 0..8 {
        if share > 1e-6 {
            return None;
        }
        at = p * (1.0 - share);
        if holds(at) {
            break;
        }
        share = if share == 0.0 {
            f64::EPSILON
        } else {
            share * 4.0
        };
    }
    if !holds(at) {
        return None;
    }
    prog.rows
        .iter()
        .filter(|r| r.moves())
        .map(|r| Ratio {
            num: r.residual(at),
            den: Expansion::of(r.c),
        })
        .reduce(|a, b| if b.under(&a) { b } else { a })
}

/// The vertex `(x, t)` of a basis held exactly: the numerators of its four coordinates over a
/// positive common denominator (Cramer).
struct Vertex {
    coords: [Expansion; 4],
    den: Expansion,
}

/// The basis of rows `four`: where its matrix is not singular and its dual weights are shown
/// non-negative exactly, the upper bound `sum y h` ([`largest`]) and the basis's vertex.
fn basis(four: [&Plane; 4]) -> Option<(Ratio, Vertex)> {
    let a = four.map(|r| [r.n.x, r.n.y, r.n.z, r.c]);
    // the cofactors of the last column: the dual weights' numerators
    let last: [Expansion; 4] = core::array::from_fn(|k| cofactor(&a, k, 3));
    let det = a
        .iter()
        .zip(&last)
        .fold(Expansion::default(), |acc, (row, w)| {
            acc.add(&Expansion::of(row[3]).mul(w))
        });
    let sd = det.sign();
    if sd == 0 || last.iter().any(|w| w.sign() * sd < 0) {
        return None;
    }
    let flip = |e: Expansion| if sd < 0 { e.neg() } else { e };
    let coords: [Expansion; 4] = core::array::from_fn(|j| {
        flip(
            four.iter()
                .enumerate()
                .fold(Expansion::default(), |acc, (k, r)| {
                    acc.add(&r.exact.mul(&cofactor(&a, k, j)))
                }),
        )
    });
    let den = flip(det);
    let [_, _, _, t] = &coords;
    let value = Ratio {
        num: t.clone(),
        den: den.clone(),
    };
    Some((value, Vertex { coords, den }))
}

/// Whether the exact vertex satisfies every row exactly: `n . X + c T <= h D` for the
/// numerators `(X, T)` over the positive denominator `D`.
fn feasible(prog: &Local, v: &Vertex) -> bool {
    prog.rows.iter().all(|r| {
        let lhs = [r.n.x, r.n.y, r.n.z, r.c]
            .iter()
            .zip(&v.coords)
            .fold(Expansion::default(), |acc, (&a, x)| {
                acc.add(&x.mul(&Expansion::of(a)))
            });
        lhs.sub(&r.exact.mul(&v.den)).sign() <= 0
    })
}

/// The cofactor of entry `(k, j)` of the 4 x 4 matrix `a` of doubles, exactly.
fn cofactor(a: &[[f64; 4]; 4], k: usize, j: usize) -> Expansion {
    let drop = |[a0, a1, a2, a3]: [f64; 4]| match j {
        0 => [a1, a2, a3],
        1 => [a0, a2, a3],
        2 => [a0, a1, a3],
        _ => [a0, a1, a2],
    };
    let [r0, r1, r2, r3] = *a;
    let [m0, m1, m2] = match k {
        0 => [r1, r2, r3],
        1 => [r0, r2, r3],
        2 => [r0, r1, r3],
        _ => [r0, r1, r2],
    }
    .map(drop);
    let x = Expansion::of;
    let prod = |p: f64, q: f64, r: f64| x(p).mul(&x(q)).mul(&x(r));
    let minor = prod(m0[0], m1[1], m2[2])
        .add(&prod(m0[1], m1[2], m2[0]))
        .add(&prod(m0[2], m1[0], m2[1]))
        .sub(&prod(m0[2], m1[1], m2[0]))
        .sub(&prod(m0[0], m1[2], m2[1]))
        .sub(&prod(m0[1], m1[0], m2[2]));
    if (k + j).is_multiple_of(2) {
        minor
    } else {
        minor.neg()
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// The programme of these rows `(n, h, c)`, in local coordinates already.
    fn programme(rows: &[(Vec3, f64, f64)], spread: f64) -> Local {
        Local {
            rows: rows
                .iter()
                .map(|&(n, h, c)| Plane::new(n, Expansion::of(h), c))
                .collect(),
            spread,
        }
    }

    fn solve(prog: &Local) -> Optimum {
        let mut budget = Budget::new(1 << 30);
        largest(prog, &mut budget)
            .unwrap()
            .expect("a feasible point")
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// zzKK 2b: moving rows `-x + t <= 2`, `-y + t <= 3`, `+-z + t <= 10` and fixed rows
    /// `x <= 2` and `(x + y) / sqrt 2 <= (3 + 2 delta) / sqrt 2`, `delta = 2^-38`: the first
    /// and the fixed `x` rows give `t <= 4`, held at `(2, 1, 0)`. Both bounds are exactly 4,
    /// and a point outside the fixed `x` plane is no witness past it.
    #[test]
    fn a_fixed_row_bounds_the_optimum_exactly() {
        let delta = scx_num::fmath::powi(2.0, -38);
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let prog = programme(
            &[
                (v(-1.0, 0.0, 0.0), 2.0, 1.0),
                (v(0.0, -1.0, 0.0), 3.0, 1.0),
                (v(0.0, 0.0, 1.0), 10.0, 1.0),
                (v(0.0, 0.0, -1.0), 10.0, 1.0),
                (v(1.0, 0.0, 0.0), 2.0, 0.0),
                (v(s, s, 0.0), (3.0 + 2.0 * delta) * s, 0.0),
            ],
            12.0,
        );
        let o = solve(&prog);
        assert_eq!(o.lo.cmp_to(4.0), Ordering::Equal, "{o:?}");
        assert_eq!(o.hi.unwrap().cmp_to(4.0), Ordering::Equal);
        for out in [1e-12, 1e-9] {
            let lo = witness(&prog, v(2.0 + out, 1.0, 0.0)).expect("moved inside");
            assert_ne!(lo.cmp_to(4.0), Ordering::Greater, "{out}: {}", lo.down());
            assert!(lo.down() > 4.0 - 1e-6, "{out}: {}", lo.down());
        }
    }

    /// A fixed diagonal row tight at the optimum: `t = (H / s + 5) / 2` exactly, `s` the
    /// diagonal's double; a point just outside the diagonal is moved inside before it bounds.
    #[test]
    fn a_tight_diagonal_is_held_exactly() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let big_h = 4.0;
        let prog = programme(
            &[
                (v(-1.0, 0.0, 0.0), 2.0, 1.0),
                (v(0.0, -1.0, 0.0), 3.0, 1.0),
                (v(0.0, 0.0, 1.0), 10.0, 1.0),
                (v(0.0, 0.0, -1.0), 10.0, 1.0),
                (v(s, s, 0.0), big_h, 0.0),
            ],
            12.0,
        );
        // t* = (H + 5 s) / (2 s)
        let exact = Ratio {
            num: Expansion::of(big_h).add(&Expansion::of(5.0).mul(&Expansion::of(s))),
            den: Expansion::of(2.0).mul(&Expansion::of(s)),
        };
        let o = solve(&prog);
        assert!(
            !exact.under(&o.lo) && !o.hi.as_ref().unwrap().under(&exact),
            "{o:?}"
        );
        let t = o.lo.down();
        let p = v(t - 2.0, t - 3.0, 0.0) * (1.0 + 1e-13);
        assert!(s * p.x + s * p.y > big_h, "the probe is outside");
        let lo = witness(&prog, p).expect("moved inside");
        assert!(!exact.under(&lo), "{}", lo.down());
    }

    /// zzKK 1: three nearly dependent normals (equatorial, 120 degrees apart, each with the
    /// same `1e-9` up, normalized) over a floor: the upper bound needs no bound on the point
    /// (the dual weights are exact), and both bounds are the floor's `1 / (1 + b)`.
    #[test]
    fn nearly_dependent_normals_bound_the_optimum() {
        let b = 1e-9;
        let rows: Vec<(Vec3, f64, f64)> = (0..3)
            .map(|i| {
                let a = f64::from(i) * 2.0 * core::f64::consts::PI / 3.0;
                let n = v(scx_num::fmath::cos(a), scx_num::fmath::sin(a), b);
                (n * (1.0 / n.length()), 1.0, 1.0)
            })
            .chain([(v(0.0, 0.0, -1.0), 0.0, 1.0)])
            .collect();
        let o = solve(&programme(&rows, 2.0));
        let hi = o.hi.as_ref().expect("a certified upper bound");
        assert!(!hi.under(&o.lo));
        let want = 1.0 / (1.0 + b);
        assert!((o.lo.down() - want).abs() < 1e-12, "{o:?}");
        assert!((hi.down() - want).abs() < 1e-12, "{o:?}");
    }
}
