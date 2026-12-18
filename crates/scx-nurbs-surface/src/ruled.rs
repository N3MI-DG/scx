// Written for solidcorex. Apache-2.0.
//! The double curve of a ruled surface (row `PF5490`): where the sheet `S(u, l) = A(u) +
//! l D(u)`, `D = B - A`, meets itself, certified over the whole ordered parameter triangle
//! ([`double_curve`]).
//!
//! # The surface
//!
//! A net of degree 1 in `v` with no interior `v` knot is exactly ruled: with `A = iso(V, v0)`
//! and `B = iso(V, v1)` (rational where the net is), `S(u, v) = A(u) + λ D(u)` with `λ = W1 t
//! / (W0 (1 - t) + W1 t)`, `t` the fraction of `v` along its domain and `W0`, `W1` the rails'
//! denominators: `λ` runs from 0 to 1 with `t`, so a point of the sheet is a point of a ruling
//! between its rails and the fractions below are `λ`. A D59 chord net is such a net
//! (`scx-surface`'s blend net, `Layout::Chord`: two controls of weight 1 per station, and
//! the Hermite fit along `u` keeps the weights 1, as their rate is 0). Every weight must be
//! positive, which bounds each rail's denominator below by its least weight (the basis is a
//! partition of unity), so no quotient below divides by a value that can reach 0.
//!
//! # The line meet, in divided differences (t2 1218w, condition 1)
//!
//! Rulings `u < w` meet where `A(u) + l D(u) = A(w) + m D(w)`. With `δ = w - u`,
//! `a = A[u, w]`, `d = D(u)` and `e = D[u, w]` that is `a + k d + m e = 0` with `l = m - δ k`:
//! no step solves against the two nearly parallel directions `D(u)` and `D(w)` near the
//! diagonal. With `n = d × e` (a nonzero component is the certified minor),
//! `m n = a × d`, `l n = a × d + δ a × e`, `k n = -a × e`, and the remaining equation is
//! `G = det[a, d, e] = 0`. `G` is symmetric in `u` and `w`, and on the diagonal it is the
//! torsal function `det[A', D, D']`.
//!
//! Each divided difference is enclosed three ways and the enclosures intersected: by its
//! quotient where the boxes are apart, by the mean value (`A[u, w]` in the hull of `A'` over
//! `[u, w]`, `A[u, u, w]` in half the hull of `A''`), and inside one knot span by Taylor at
//! `u` (`A'(u) + δ A[u, u, w]`). The last keeps the sign of `G` near the diagonal, where
//! the quotient loses its digits as `δ` shrinks.
//! The cover starts from the knot spans, so a box's derivatives are one piece's.
//!
//! # The cover (condition 2)
//!
//! The triangle `u <= w` is cut into boxes (squares on the diagonal, whose part below it is
//! dropped). A box is empty where `G` excludes 0 or where a meet's fraction cannot be in
//! `[0, 1]` (`m n_i = (a × d)_i` with `m` in `[0, 1]` needs `(a × d)_i` in the hull of 0 and
//! `n_i`; so for `l`). A box is regular where `G_u` or `G_w` excludes 0 and each edge is
//! either free of zeros or monotone along itself: its zeros are then one arc, a graph, from
//! one edge crossing to another, the crossings read from the signs at the corners (turns
//! switch the parameter by themselves: a box past a turn of `w(u)` is a graph in `u`). An
//! arc whose fractions stay in `[0, 1]` over its box is in range; one whose fractions reach a
//! bound ends there, at a rail meeting the sheet, proved by Krawczyk's test and counted
//! against the in-range and out-of-range crossings of the box. An arc reaching the diagonal
//! ends at a pinch, one reaching the first or last ruling at a station end. The crossings
//! are joined through the points every box puts on each line, so each arc is a chain of
//! boxes from end to end, or a loop. A box that reaches the float floor without one of these
//! is [`Unresolved`] by name, never a guess.
//!
//! # Pinches (condition 3)
//!
//! A diagonal crossing is a candidate. It ends the branch only once the rank loss
//! `A' + l D' + k D = 0` is proved unique in the box with `l` in `[0, 1]`, and the
//! cross-cap test `det[D, D', S_uu + 2 k D'] != 0` (with `S_uu = A'' + l D''`) holds over the
//! proved box: the Jacobian of the rank-loss system has that determinant. The system is
//! linear in `(k, l)`, so Krawczyk's test proves the torsal function's root in `u` alone (a
//! box of fractions has no width where they are constant), and `D x D'` nonzero gives the
//! one `(k, l)` by Cramer.
//!
//! # Triple points (condition 4)
//!
//! The ordered cube of stations `u1 <= u2 <= u3` is cut into boxes; a box is dropped where
//! one of its three pairs is proved not to meet in range (`G` zero-free, or the fractions
//! out), or where a ruling's fractions from its two pairs are disjoint. The six unknowns
//! `(u1, u2, k, m, u3, k2)` of the pair meets `A[u1, u2] + k D(u1) + m D[u1, u2] = 0` and
//! `A[u2, u3] + k2 D(u2) + l3 D[u2, u3] = 0` (with `l3 = m + (u3 - u2) k2`, so both put
//! their point at fraction `m` on ruling `u2`) are linear in the three fractions. With
//! `D x D[u, w]` nonzero they are eliminated by Cramer, and the system is the three
//! stations' `G(u1, u2) = G(u2, u3) = m(u1, u2) - l(u2, u3) = 0`: the six-unknown Jacobian
//! is regular exactly where this one is, so Krawczyk's test on the stations proves the
//! root and its transversality, and a fraction constant along an arc (a box of no width)
//! never stalls the test. Without the third equation, three pair meets would also hold
//! for rulings in one plane, which meet in pairs at three points. The proved root must
//! have strictly ordered stations and fractions in `[0, 1]`. A box is also dropped where
//! ruling `u1` (or `u3`) cannot meet the other two rulings at different stations (`G_w`,
//! or `G_u`, zero-free between them): about a pinch, `u1 = u2 = u3` solves the system.
//! Each triple point names the three arcs through its pairs; all arcs are kept.
//!
//! No step samples, retries or compares against a tolerance: every decision is an interval
//! sign or Krawczyk's inclusion, and the only limit is the float floor and the [`Budget`].

use std::collections::HashMap;

use scx_algo::krawczyk::{Invert, contraction, k_operator};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::interval::{Ivl, cmax, cmin};
use scx_nurbs::{Approach, NurbsCurve, NurbsError};

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis};

/// A point or vector of intervals.
type V3 = [Ivl; 3];

/// Why a surface has no double curve here.
#[derive(Debug, Clone, PartialEq)]
pub enum RuledError {
    /// The surface is not of degree 1 in `v` with no interior `v` knot.
    NotRuled {
        /// The degree in `v`.
        degree: usize,
        /// The distinct `v` knots.
        knots: usize,
    },
    /// A weight is not positive, so a rail's denominator is not bounded away from 0.
    Weight {
        /// The least weight.
        least: f64,
    },
    /// A rail could not be read.
    Rail(NurbsSurfaceError),
    /// A rail's knot span could not be found.
    Knots(NurbsError),
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

impl std::fmt::Display for RuledError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotRuled { degree, knots } => write!(
                f,
                "not a ruled net: degree {degree} in v with {knots} distinct v knots"
            ),
            Self::Weight { least } => write!(f, "a weight is not positive ({least})"),
            Self::Rail(e) => write!(f, "rail: {e}"),
            Self::Knots(e) => write!(f, "rail knots: {e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for RuledError {}

impl From<Exhausted> for RuledError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for RuledError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// A box of the ordered triangle: stations `u` and `w`, `u <= w`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairBox {
    /// The first ruling's station.
    pub u: Ivl,
    /// The second ruling's station.
    pub w: Ivl,
}

/// One box of an arc: the stations and the enclosures of the two fractions there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcPiece {
    /// The box.
    pub at: PairBox,
    /// The fraction along ruling `u` (`l`).
    pub l: Ivl,
    /// The fraction along ruling `w` (`m`).
    pub m: Ivl,
    /// `k = (m - l) / (w - u)`.
    pub k: Ivl,
}

/// Where an arc ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArcEnd {
    /// At the event of this index.
    Event(usize),
    /// At a crossing no neighbour box continues (an [`Unresolved`] box is there).
    Open,
}

/// A connected piece of the double curve's preimage pairs, both preimages kept.
#[derive(Debug, Clone, PartialEq)]
pub struct Arc {
    /// The boxes in order along the arc.
    pub pieces: Vec<ArcPiece>,
    /// The two ends; `None` for a loop.
    pub ends: Option<[ArcEnd; 2]>,
    /// The triple points on it (indices into [`DoubleCurve::triples`]).
    pub triples: Vec<usize>,
}

/// A fraction bound a rail meet reaches.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bound {
    /// `l` (ruling `u`) at 0 or 1.
    First(u8),
    /// `m` (ruling `w`) at 0 or 1.
    Second(u8),
}

/// A rail meeting the sheet, proved unique in its box: the arc's fraction reaches its bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailMeet {
    /// Which fraction is at which bound.
    pub bound: Bound,
    /// The proved stations.
    pub at: PairBox,
    /// The other fraction there.
    pub fraction: Ivl,
}

/// An end of an arc.
#[derive(Debug, Clone, PartialEq)]
pub enum Event {
    /// A pinch: the rank loss `A' + l D' + k D = 0`, unique in its box, `l` in `[0, 1]`, the
    /// cross-cap determinant away from 0.
    Pinch {
        /// The station.
        u: Ivl,
        /// The fraction.
        l: Ivl,
        /// The kernel's `k`.
        k: Ivl,
        /// `det[D, D', S_uu + 2 k D']` over the proved box.
        cross_cap: Ivl,
    },
    /// The arc reaches the first (`u` at the domain's start) or last (`w` at its end) ruling.
    StationEnd {
        /// The crossing.
        at: PairBox,
    },
    /// The arc leaves `[0, 1]` in a fraction: each bound reached in the box, proved.
    RailMeets {
        /// The box.
        at: PairBox,
        /// The proved meets.
        meets: Vec<RailMeet>,
    },
}

/// Why a box of the cover could not be decided at the float floor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    /// A ruling of zero length can be in the box.
    DegenerateRuling,
    /// The rulings can be parallel (`D(u) × D[u, w]` holds 0) and apart.
    ParallelRulings,
    /// The rulings can coincide (parallel and the line between them along them).
    CoincidentRulings,
    /// Neither partial of `G` excludes 0, or an edge is neither free of zeros nor monotone.
    NotRegular,
    /// A zero of `G` at a corner or a point between two boxes.
    OnCorner,
    /// A diagonal crossing whose pinch is not proved.
    Pinch,
    /// Fraction bounds reached in the box and not proved.
    Fractions,
    /// A triple-point candidate neither proved nor excluded.
    Triple,
}

/// A box left undecided, by name.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unresolved {
    /// The box (for [`Reason::Triple`], the stations `u1`, `u3`).
    pub at: PairBox,
    /// Why.
    pub reason: Reason,
}

/// A triple point: three rulings `u1 < u2 < u3` through one point, transversal.
#[derive(Debug, Clone, PartialEq)]
pub struct TriplePoint {
    /// The stations.
    pub u: [Ivl; 3],
    /// The fractions along them.
    pub l: [Ivl; 3],
    /// The point.
    pub point: V3,
    /// The determinant of the three unit normals there.
    pub normals: Ivl,
    /// The arcs of the pairs `(u1, u2)`, `(u1, u3)`, `(u2, u3)`.
    pub arcs: [usize; 3],
}

/// The double curve of a ruled sheet over its whole ordered parameter triangle.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DoubleCurve {
    /// The arcs of in-range meets.
    pub arcs: Vec<Arc>,
    /// Their ends.
    pub events: Vec<Event>,
    /// The triple points.
    pub triples: Vec<TriplePoint>,
    /// The boxes left undecided at the float floor; empty where the cover is complete.
    pub unresolved: Vec<Unresolved>,
}

impl DoubleCurve {
    /// Every box of the triangle decided.
    pub fn is_complete(&self) -> bool {
        self.unresolved.is_empty()
    }
}

/// The double curve of `surface`, a net of degree 1 in `v` (module docs).
///
/// Each box of the cover charges one unit of `budget`.
///
/// # Errors
///
/// [`RuledError`]: not a ruled net, a weight not positive, a rail unread, the budget spent,
/// or `stop` set.
pub fn double_curve(
    surface: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<DoubleCurve, RuledError> {
    let rails = Rails::of(surface)?;
    let mut cover = Cover {
        rails: &rails,
        points: HashMap::new(),
        leaves: Vec::new(),
        events: Vec::new(),
        unresolved: Vec::new(),
    };
    let mut todo = Vec::new();
    for (i, p) in rails.pieces.iter().enumerate() {
        for q in rails.pieces.iter().skip(i) {
            todo.push(Cell {
                u: Ivl::new(p.lo, p.hi),
                w: Ivl::new(q.lo, q.hi),
                diag: q.lo == p.lo,
                why: Reason::NotRegular,
            });
        }
    }
    while let Some(cell) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        match cover.classify(&cell) {
            Split::Done(leaf) => cover.leaves.push((cell, Some(leaf))),
            Split::Empty => cover.leaves.push((cell, None)),
            Split::Again(why) => {
                if let Some(children) = cell.children(why, &rails.enclose(cell.u, cell.w)) {
                    todo.extend(children);
                } else {
                    let reason = cover.floor_reason(&cell, why);
                    cover.unresolved.push(Unresolved {
                        at: cell.at(),
                        reason,
                    });
                    cover.leaves.push((cell, None));
                }
            }
        }
    }
    let mut curve = cover.stitch();
    triples(&rails, &mut curve, budget, stop)?;
    Ok(curve)
}

/// One knot span of the rails.
#[derive(Debug, Clone, Copy)]
struct Piece {
    span: usize,
    lo: f64,
    hi: f64,
}

/// A rail point with its first two derivatives.
type Jet3 = [V3; 3];

/// The two rails, `A` and `B`, on one knot vector.
struct Rails {
    a: NurbsCurve<3>,
    b: NurbsCurve<3>,
    pieces: Vec<Piece>,
    lo: f64,
    hi: f64,
}

/// `A` and `D = B - A` with their first two derivatives at a station.
#[derive(Clone, Copy)]
struct Jet {
    a: Jet3,
    d: Jet3,
}

/// The divided-difference system over a box (module docs).
#[derive(Clone, Copy)]
struct Enc {
    a: V3,
    a_u: V3,
    a_w: V3,
    d: V3,
    d_u: V3,
    e: V3,
    e_u: V3,
    e_w: V3,
    delta: Ivl,
    g: Ivl,
    g_u: Ivl,
    g_w: Ivl,
}

impl Rails {
    fn of(surface: &NurbsSurface<3>) -> Result<Self, RuledError> {
        let kv = surface.knot_vector(ParamAxis::V);
        let knots = kv.breakpoints().count();
        if kv.degree() != 1 || knots != 2 {
            return Err(RuledError::NotRuled {
                degree: kv.degree(),
                knots,
            });
        }
        if let Some(w) = surface.weights() {
            let least = w.points().iter().copied().fold(f64::INFINITY, f64::min);
            if least.is_nan() || least <= 0.0 {
                return Err(RuledError::Weight { least });
            }
        }
        let (v0, v1) = kv.ends();
        let a = surface.iso(ParamAxis::V, v0).map_err(RuledError::Rail)?;
        let b = surface.iso(ParamAxis::V, v1).map_err(RuledError::Rail)?;
        let ku = a.knot_vector();
        let breaks: Vec<f64> = ku.breakpoints().map(|(t, _)| t).collect();
        let mut pieces = Vec::new();
        for pair in breaks.windows(2) {
            if let [lo, hi] = *pair {
                let span = ku
                    .span(0.5 * (lo + hi), Approach::Above)
                    .map_err(RuledError::Knots)?;
                pieces.push(Piece { span, lo, hi });
            }
        }
        let (lo, hi) = ku.ends();
        Ok(Self {
            a,
            b,
            pieces,
            lo,
            hi,
        })
    }

    /// The piece holding all of `t`.
    fn piece_of(&self, t: Ivl) -> Option<Piece> {
        self.pieces
            .iter()
            .copied()
            .find(|p| p.lo <= t.lo && t.hi <= p.hi)
    }

    /// `A`, `D` and their derivatives over `t`: one piece's polynomial where `t` is inside
    /// one, else the join of the pieces it meets.
    fn jet(&self, t: Ivl) -> Jet {
        self.jet_on(self.piece_of(t), t)
    }

    fn jet_on(&self, piece: Option<Piece>, t: Ivl) -> Jet {
        let read = |c: &NurbsCurve<3>| -> Jet3 {
            let (p, [d1, d2]) = match piece {
                Some(pc) => c
                    .jet_on_piece::<Ivl, 2>(pc.span, t)
                    .unwrap_or(([Ivl::whole(); 3], [[Ivl::whole(); 3]; 2])),
                None => c.jet_over::<Ivl, 2>(t, Approach::Above),
            };
            [p, d1, d2]
        };
        let a = read(&self.a);
        let b = read(&self.b);
        let [a0, a1, a2] = a;
        let [b0, b1, b2] = b;
        Jet {
            a,
            d: [sub(b0, a0), sub(b1, a1), sub(b2, a2)],
        }
    }

    /// The divided-difference system over `u x w` (`u <= w` where they meet).
    fn enclose(&self, u: Ivl, w: Ivl) -> Enc {
        let ju = self.jet(u);
        let jw = self.jet(w);
        let h = Ivl::new(cmin(u.lo, w.lo), cmax(u.hi, w.hi));
        let hp = self.piece_of(h);
        let jh = self.jet_on(hp, h);
        let smooth = hp.is_some();
        let sep = w.lo > u.hi;
        let delta = if sep {
            w - u
        } else {
            Ivl::new(0.0, cmax(0.0, (w - u).hi))
        };
        let divided = |fu: &Jet3, fw: &Jet3, fh: &Jet3| -> (V3, V3, V3) {
            let [_, h1, h2] = *fh;
            let mut x = h1;
            let mut xu = if smooth {
                scale(Ivl::from(0.5), h2)
            } else {
                [Ivl::whole(); 3]
            };
            let mut xw = xu;
            if smooth {
                // Taylor at `u` with the mean-value remainder: `f'(u) + δ/2 f''(ξ)`, sharp
                // where `δ` is small and the quotient loses its digits
                x = meet3(x, add(fu[1], scale(w - u, xu)));
            }
            if sep {
                x = meet3(x, div(sub(fw[0], fu[0]), delta));
                xu = meet3(xu, div(sub(x, fu[1]), delta));
                xw = meet3(xw, div(sub(fw[1], x), delta));
            }
            (x, xu, xw)
        };
        let (a, a_u, a_w) = divided(&ju.a, &jw.a, &jh.a);
        let (e, e_u, e_w) = divided(&ju.d, &jw.d, &jh.d);
        let [d, d_u, _] = ju.d;
        let g = det(a, d, e);
        let g_u = det(a_u, d, e) + det(a, d_u, e) + det(a, d, e_u);
        let g_w = det(a_w, d, e) + det(a, d, e_w);
        Enc {
            a,
            a_u,
            a_w,
            d,
            d_u,
            e,
            e_u,
            e_w,
            delta,
            g,
            g_u,
            g_w,
        }
    }

    /// The torsal function `det[A', D, D']` over `x` on each piece that holds it, joined.
    fn torsal(&self, x: Ivl) -> Ivl {
        let mut out: Option<Ivl> = None;
        for p in self.pieces.iter().filter(|p| p.lo <= x.lo && x.hi <= p.hi) {
            let j = self.jet_on(Some(*p), x);
            let t = det(j.a[1], j.d[0], j.d[1]);
            out = Some(out.map_or(t, |o| o.hull(t)));
        }
        out.unwrap_or_else(|| {
            let j = self.jet(x);
            det(j.a[1], j.d[0], j.d[1])
        })
    }
}

/// The fractions of a box's meets and whether none can be in `[0, 1]`.
struct Fractions {
    l: Ivl,
    m: Ivl,
    k: Ivl,
    out: bool,
}

impl Enc {
    fn fractions(&self) -> Fractions {
        let n = cross(self.d, self.e);
        let ad = cross(self.a, self.d);
        let ae = cross(self.a, self.e);
        let lnum = add(ad, scale(self.delta, ae));
        let (mut l, mut m, mut k) = (Ivl::whole(), Ivl::whole(), Ivl::whole());
        let mut out = false;
        for (((ni, adi), li), aei) in n.iter().zip(ad).zip(lnum).zip(ae) {
            if excludes_zero(*ni) {
                m = meet(m, adi / *ni);
                l = meet(l, li / *ni);
                k = meet(k, -aei / *ni);
            }
            // `m n_i` with `m` in [0, 1] is in the hull of 0 and `n_i`
            let reach = Ivl::new(cmin(0.0, ni.lo), cmax(0.0, ni.hi));
            out |= disjoint(adi, reach) || disjoint(li, reach);
        }
        let unit = Ivl::new(0.0, 1.0);
        out |= disjoint(l, unit) || disjoint(m, unit);
        Fractions { l, m, k, out }
    }
}

/// A box of the cover.
#[derive(Debug, Clone, Copy)]
struct Cell {
    u: Ivl,
    w: Ivl,
    /// A square on the diagonal (`u == w`), its part below the diagonal dropped.
    diag: bool,
    /// Why its parent was split.
    why: Reason,
}

/// An edge of a cell, from corner `from` to corner `to`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    Left,
    Right,
    Bottom,
    Top,
    Diagonal,
}

impl Cell {
    fn at(&self) -> PairBox {
        PairBox {
            u: self.u,
            w: self.w,
        }
    }

    fn sides(&self) -> &'static [Side] {
        if self.diag {
            &[Side::Left, Side::Top, Side::Diagonal]
        } else {
            &[Side::Left, Side::Right, Side::Bottom, Side::Top]
        }
    }

    /// The corners of `side`, in order of its own parameter.
    fn corners(&self, side: Side) -> [(f64, f64); 2] {
        let (u, w) = (self.u, self.w);
        match side {
            Side::Left => [(u.lo, w.lo), (u.lo, w.hi)],
            Side::Right => [(u.hi, w.lo), (u.hi, w.hi)],
            Side::Bottom => [(u.lo, w.lo), (u.hi, w.lo)],
            Side::Top => [(u.lo, w.hi), (u.hi, w.hi)],
            Side::Diagonal => [(u.lo, u.lo), (u.hi, u.hi)],
        }
    }

    /// The children of a split, or `None` at the float floor. Off the diagonal a cell
    /// whose arc is a graph over one parameter (`G` monotone in the other) is cut across
    /// that parameter only: cutting along it would lay new sides close to the arc where it
    /// turns, sides whose sign no float evaluation decides.
    fn children(&self, why: Reason, enc: &Enc) -> Option<Vec<Self>> {
        let halves = |x: Ivl| {
            let c = x.mid();
            (x.lo < c && c < x.hi).then(|| [Ivl::new(x.lo, c), Ivl::new(c, x.hi)])
        };
        let cell = |u, w, diag| Self { u, w, diag, why };
        if self.diag {
            let [x0, x1] = halves(self.u)?;
            return Some(vec![
                cell(x0, x0, true),
                cell(x1, x1, true),
                cell(x0, x1, false),
            ]);
        }
        let (graph_u, graph_w) = (excludes_zero(enc.g_w), excludes_zero(enc.g_u));
        let wider_u = self.u.hi - self.u.lo >= self.w.hi - self.w.lo;
        let (cut_u, cut_w) = match (graph_u, graph_w) {
            (true, false) => (true, false),
            (false, true) => (false, true),
            (true, true) => (wider_u, !wider_u),
            (false, false) => (true, true),
        };
        let hu = halves(self.u).filter(|_| cut_u);
        let hw = halves(self.w).filter(|_| cut_w);
        let (hu, hw) = if hu.is_none() && hw.is_none() {
            (halves(self.u), halves(self.w))
        } else {
            (hu, hw)
        };
        match (hu, hw) {
            (Some(us), Some(ws)) => Some(
                us.iter()
                    .flat_map(|&u| ws.iter().map(move |&w| cell(u, w, false)))
                    .collect(),
            ),
            (Some(us), None) => Some(us.iter().map(|&u| cell(u, self.w, false)).collect()),
            (None, Some(ws)) => Some(ws.iter().map(|&w| cell(self.u, w, false)).collect()),
            (None, None) => None,
        }
    }
}

/// Where a cell's arc ends before stitching.
#[derive(Debug, Clone, Copy, PartialEq)]
enum End {
    /// A crossing on the line `u = c` (`vertical`) or `w = c`, between `lo` and `hi` of the
    /// other parameter.
    Cross {
        vertical: bool,
        c: f64,
        lo: f64,
        hi: f64,
    },
    Event(usize),
}

/// A decided cell's arc.
#[derive(Debug, Clone, Copy)]
struct Leaf {
    ends: [End; 2],
    piece: ArcPiece,
}

/// A cell's end before its event is numbered.
#[derive(Debug, Clone)]
enum Pending {
    Cross(End),
    Event(Event),
}

enum Split {
    Done(Leaf),
    Empty,
    Again(Reason),
}

/// The result of Krawczyk's test on a box.
enum Proof<const N: usize> {
    Root([Ivl; N]),
    None,
    Unknown,
}

/// A node of the arcs' graph: a crossing (line, segment), an event, or an end no
/// neighbour continues.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Node {
    Cross(bool, u64, u64, u64),
    Event(usize),
    Lost(usize),
}

struct Cover<'a> {
    rails: &'a Rails,
    points: HashMap<(u64, u64), Ivl>,
    leaves: Vec<(Cell, Option<Leaf>)>,
    events: Vec<Event>,
    unresolved: Vec<Unresolved>,
}

impl Cover<'_> {
    /// `G` at the point `(u, w)`, `u <= w`; on the diagonal the torsal function, joined over
    /// the pieces either side of a knot.
    fn g_at(&mut self, u: f64, w: f64) -> Ivl {
        let rails = self.rails;
        *self
            .points
            .entry((u.to_bits(), w.to_bits()))
            .or_insert_with(|| {
                if u == w {
                    rails.torsal(Ivl::from(u))
                } else {
                    rails.enclose(Ivl::from(u), Ivl::from(w)).g
                }
            })
    }

    /// The sign of `G` at a point, `None` where its enclosure holds 0.
    fn sign_at(&mut self, (u, w): (f64, f64)) -> Option<bool> {
        let g = self.g_at(u, w);
        excludes_zero(g).then_some(g.lo > 0.0)
    }

    /// `G` over a side: zero-free (`Some(false)`), monotone (`Some(true)`) or neither.
    fn side_kind(&self, cell: &Cell, side: Side, enc: &Enc) -> Option<bool> {
        let along = match side {
            Side::Left | Side::Right => enc.g_w,
            Side::Bottom | Side::Top => enc.g_u,
            Side::Diagonal => enc.g_u + enc.g_w,
        };
        if excludes_zero(along) {
            return Some(true);
        }
        let g = match side {
            Side::Left => self.rails.enclose(Ivl::from(cell.u.lo), cell.w).g,
            Side::Right => self.rails.enclose(Ivl::from(cell.u.hi), cell.w).g,
            Side::Bottom => self.rails.enclose(cell.u, Ivl::from(cell.w.lo)).g,
            Side::Top => self.rails.enclose(cell.u, Ivl::from(cell.w.hi)).g,
            Side::Diagonal => self.rails.torsal(cell.u),
        };
        excludes_zero(g).then_some(false)
    }

    fn classify(&mut self, cell: &Cell) -> Split {
        let rails = self.rails;
        let enc = rails.enclose(cell.u, cell.w);
        if excludes_zero(enc.g) {
            return Split::Empty;
        }
        let fr = enc.fractions();
        if fr.out {
            return Split::Empty;
        }
        if !excludes_zero(enc.g_u) && !excludes_zero(enc.g_w) {
            return Split::Again(Reason::NotRegular);
        }
        let mut crossings = Vec::new();
        for &side in cell.sides() {
            match self.side_kind(cell, side, &enc) {
                None => return Split::Again(Reason::NotRegular),
                Some(false) => {}
                Some(true) => {
                    let [c0, c1] = cell.corners(side);
                    let (Some(s0), Some(s1)) = (self.sign_at(c0), self.sign_at(c1)) else {
                        return Split::Again(Reason::OnCorner);
                    };
                    if s0 != s1 {
                        crossings.push(side);
                    }
                }
            }
        }
        let sides = match crossings.as_slice() {
            [] => return Split::Empty,
            [s0, s1] => [*s0, *s1],
            _ => return Split::Again(Reason::NotRegular),
        };
        let unit = Ivl::new(0.0, 1.0);
        let inside = within(fr.l, unit) && within(fr.m, unit);
        // each end: a pinch, a station end or a crossing, and whether the arc is in range there
        let mut ends = [Pending::Cross(End::Event(0)), Pending::Cross(End::Event(0))];
        let mut status = [true; 2];
        for ((side, end), st) in sides.into_iter().zip(&mut ends).zip(&mut status) {
            if side == Side::Diagonal {
                match self.pinch(cell.u) {
                    Some(ev) => *end = Pending::Event(ev),
                    None => return Split::Again(Reason::Pinch),
                }
                continue;
            }
            let [c0, c1] = cell.corners(side);
            let vertical = matches!(side, Side::Left | Side::Right);
            let (c, lo, hi) = if vertical {
                (c0.0, c0.1, c1.1)
            } else {
                (c0.1, c0.0, c1.0)
            };
            let at = if vertical {
                PairBox {
                    u: Ivl::from(c),
                    w: Ivl::new(lo, hi),
                }
            } else {
                PairBox {
                    u: Ivl::new(lo, hi),
                    w: Ivl::from(c),
                }
            };
            let ef = rails.enclose(at.u, at.w).fractions();
            *st = if within(ef.l, unit) && within(ef.m, unit) {
                true
            } else if ef.out {
                false
            } else if inside {
                true
            } else {
                return Split::Again(Reason::Fractions);
            };
            let station =
                (side == Side::Left && c == rails.lo) || (side == Side::Top && c == rails.hi);
            *end = if station {
                Pending::Event(Event::StationEnd { at })
            } else {
                Pending::Cross(End::Cross {
                    vertical,
                    c,
                    lo,
                    hi,
                })
            };
        }
        let meets = if inside {
            None
        } else {
            match self.rail_meets(cell, &fr, status) {
                Ok(e) => e,
                Err(why) => return Split::Again(why),
            }
        };
        let piece = ArcPiece {
            at: cell.at(),
            l: fr.l,
            m: fr.m,
            k: fr.k,
        };
        let mut out = [End::Event(0); 2];
        let mut meets = meets;
        for ((o, end), st) in out.iter_mut().zip(ends).zip(status) {
            let ev = match (st, end) {
                (true, Pending::Cross(c)) => {
                    *o = c;
                    continue;
                }
                (true, Pending::Event(e)) => e,
                (false, _) => match meets.take() {
                    Some(m) => m,
                    None => return Split::Again(Reason::Fractions),
                },
            };
            self.events.push(ev);
            *o = End::Event(self.events.len() - 1);
        }
        Split::Done(Leaf { ends: out, piece })
    }

    /// The pinch in the diagonal square over `x` (module docs), or `None` unproved.
    fn pinch(&self, x: Ivl) -> Option<Event> {
        let rails = self.rails;
        // `A' + l D' + k D = 0` is linear in `(k, l)`: it has a solution exactly where the
        // torsal function `det[A', D, D']` is 0 and, with `D x D'` nonzero, just one. So the
        // root is proved in `u` alone and the fractions follow by Cramer.
        let f = |x: &[Ivl; 1]| -> [Ivl; 1] {
            let j = rails.jet(x[0]);
            [det(j.a[1], j.d[0], j.d[1])]
        };
        let jac = |x: &[Ivl; 1]| -> [[Ivl; 1]; 1] {
            let j = rails.jet(x[0]);
            [[det(j.a[2], j.d[0], j.d[1]) + det(j.a[1], j.d[0], j.d[2])]]
        };
        let Proof::Root([u]) = krawczyk(&[x], f, jac) else {
            return None;
        };
        let j = rails.jet(u);
        let [_, a1, _] = j.a;
        let [d0, d1, _] = j.d;
        let n = cross(d0, d1);
        let ad = cross(a1, d0);
        let ad1 = cross(a1, d1);
        let (mut l, mut k) = (Ivl::whole(), Ivl::whole());
        for ((ni, adi), bi) in n.iter().zip(ad).zip(ad1) {
            if excludes_zero(*ni) {
                l = meet(l, adi / *ni);
                k = meet(k, -bi / *ni);
            }
        }
        if !(l.is_finite() && k.is_finite() && within(l, Ivl::new(0.0, 1.0))) {
            return None;
        }
        let suu = add(j.a[2], scale(l, j.d[2]));
        let cross_cap = det(j.d[0], j.d[1], add(suu, scale(Ivl::from(2.0) * k, j.d[1])));
        excludes_zero(cross_cap).then_some(Event::Pinch { u, l, k, cross_cap })
    }

    /// The rail meets of an arc whose fractions reach a bound in `cell` (module docs):
    /// `Ok(Some)` with every reached bound proved, one crossing in range and one out;
    /// `Ok(None)` where every reached bound is proved absent and both crossings are in range.
    fn rail_meets(
        &self,
        cell: &Cell,
        fr: &Fractions,
        status: [bool; 2],
    ) -> Result<Option<Event>, Reason> {
        let rails = self.rails;
        if !(fr.l.is_finite() && fr.m.is_finite()) || cell.w.lo <= cell.u.hi {
            return Err(Reason::Fractions);
        }
        let mut meets = Vec::new();
        for bound in [
            Bound::First(0),
            Bound::First(1),
            Bound::Second(0),
            Bound::Second(1),
        ] {
            let (f, c) = match bound {
                Bound::First(c) => (fr.l, f64::from(c)),
                Bound::Second(c) => (fr.m, f64::from(c)),
            };
            if !(f.lo <= c && c <= f.hi) {
                continue;
            }
            // the rail point at the bound on the other ruling: unknowns (u, w, other)
            let second = matches!(bound, Bound::Second(_));
            let other = if second { fr.l } else { fr.m };
            let cc = Ivl::from(c);
            let f = |x: &[Ivl; 3]| -> [Ivl; 3] {
                let [u, w, t] = *x;
                let (ju, jw) = (rails.jet(u), rails.jet(w));
                if second {
                    sub(
                        add(ju.a[0], scale(t, ju.d[0])),
                        add(jw.a[0], scale(cc, jw.d[0])),
                    )
                } else {
                    sub(
                        add(jw.a[0], scale(t, jw.d[0])),
                        add(ju.a[0], scale(cc, ju.d[0])),
                    )
                }
            };
            let jac = |x: &[Ivl; 3]| -> [[Ivl; 3]; 3] {
                let [u, w, t] = *x;
                let (ju, jw) = (rails.jet(u), rails.jet(w));
                if second {
                    rows([
                        add(ju.a[1], scale(t, ju.d[1])),
                        neg(add(jw.a[1], scale(cc, jw.d[1]))),
                        ju.d[0],
                    ])
                } else {
                    rows([
                        neg(add(ju.a[1], scale(cc, ju.d[1]))),
                        add(jw.a[1], scale(t, jw.d[1])),
                        jw.d[0],
                    ])
                }
            };
            match krawczyk(&[cell.u, cell.w, other], f, jac) {
                Proof::Root([u, w, t]) => meets.push(RailMeet {
                    bound,
                    at: PairBox { u, w },
                    fraction: t,
                }),
                Proof::None => {}
                Proof::Unknown => return Err(Reason::Fractions),
            }
        }
        match (meets.is_empty(), status) {
            (true, [true, true]) => Ok(None),
            (false, [true, false] | [false, true]) => Ok(Some(Event::RailMeets {
                at: cell.at(),
                meets,
            })),
            _ => Err(Reason::Fractions),
        }
    }

    /// The name of a cell left at the float floor: a degenerate configuration where the
    /// enclosures admit it, else why it was split.
    fn floor_reason(&self, cell: &Cell, why: Reason) -> Reason {
        let enc = self.rails.enclose(cell.u, cell.w);
        let jw = self.rails.jet(cell.w);
        let zero = |v: V3| v.iter().all(|x| !excludes_zero(*x));
        if zero(enc.d) || zero(jw.d[0]) {
            Reason::DegenerateRuling
        } else if zero(cross(enc.d, enc.e)) {
            if zero(cross(enc.a, enc.d)) {
                Reason::CoincidentRulings
            } else {
                Reason::ParallelRulings
            }
        } else if why == Reason::NotRegular {
            cell.why
        } else {
            why
        }
    }

    /// The arcs: crossings matched through the points every leaf puts on each line.
    fn stitch(mut self) -> DoubleCurve {
        let mut lines: HashMap<(bool, u64), Vec<f64>> = HashMap::new();
        for (_, leaf) in &self.leaves {
            for end in leaf.iter().flat_map(|l| l.ends) {
                if let End::Cross { vertical, c, .. } = end {
                    lines.entry((vertical, c.to_bits())).or_default();
                }
            }
        }
        for (cell, _) in &self.leaves {
            let mut corners = vec![(cell.u.lo, cell.w.lo), (cell.u.lo, cell.w.hi)];
            corners.push((cell.u.hi, cell.w.hi));
            if !cell.diag {
                corners.push((cell.u.hi, cell.w.lo));
            }
            for (u, w) in corners {
                if let Some(v) = lines.get_mut(&(true, u.to_bits())) {
                    v.push(w);
                }
                if let Some(v) = lines.get_mut(&(false, w.to_bits())) {
                    v.push(u);
                }
            }
        }
        for v in lines.values_mut() {
            v.sort_by(f64::total_cmp);
            v.dedup();
        }
        let mut pieces: Vec<([Node; 2], ArcPiece)> = Vec::new();
        let mut lost = 0;
        let leaves = std::mem::take(&mut self.leaves);
        for (cell, leaf) in leaves {
            let Some(leaf) = leaf else { continue };
            let mut nodes = [Node::Lost(0); 2];
            for (node, end) in nodes.iter_mut().zip(leaf.ends) {
                *node = match end {
                    End::Event(i) => Node::Event(i),
                    End::Cross {
                        vertical,
                        c,
                        lo,
                        hi,
                    } => {
                        let pts: Vec<f64> = lines
                            .get(&(vertical, c.to_bits()))
                            .map_or_else(Vec::new, |v| {
                                v.iter().copied().filter(|&t| lo <= t && t <= hi).collect()
                            });
                        let mut signs = Vec::with_capacity(pts.len());
                        for &t in &pts {
                            let p = if vertical { (c, t) } else { (t, c) };
                            signs.push(self.sign_at(p));
                        }
                        let seg =
                            pts.windows(2)
                                .zip(signs.windows(2))
                                .find_map(|(p, s)| match (p, s) {
                                    ([a, b], [Some(x), Some(y)]) if x != y => Some((*a, *b)),
                                    _ => None,
                                });
                        if let (Some((a, b)), true) = (seg, signs.iter().all(Option::is_some)) {
                            Node::Cross(vertical, c.to_bits(), a.to_bits(), b.to_bits())
                        } else {
                            self.unresolved.push(Unresolved {
                                at: cell.at(),
                                reason: Reason::OnCorner,
                            });
                            lost += 1;
                            Node::Lost(lost)
                        }
                    }
                };
            }
            pieces.push((nodes, leaf.piece));
        }
        let mut at: HashMap<Node, Vec<usize>> = HashMap::new();
        for (i, (nodes, _)) in pieces.iter().enumerate() {
            for n in nodes {
                at.entry(*n).or_default().push(i);
            }
        }
        let mut used = vec![false; pieces.len()];
        let mut arcs = Vec::new();
        let end_of = |n: Node, at: &HashMap<Node, Vec<usize>>| match n {
            Node::Event(i) => Some(ArcEnd::Event(i)),
            _ if at.get(&n).is_some_and(|v| v.len() == 1) => Some(ArcEnd::Open),
            _ => None,
        };
        // paths from each terminal, then the loops
        let order: Vec<usize> = (0..pieces.len())
            .filter(|&i| {
                pieces
                    .get(i)
                    .is_some_and(|(ns, _)| ns.iter().any(|n| end_of(*n, &at).is_some()))
            })
            .chain(0..pieces.len())
            .collect();
        for start in order {
            if used.get(start).copied().unwrap_or(true) {
                continue;
            }
            let Some((nodes, _)) = pieces.get(start) else {
                continue;
            };
            let [n0, n1] = *nodes;
            let (first, mut next) = if end_of(n0, &at).is_some() {
                (n0, n1)
            } else {
                (n1, n0)
            };
            let mut chain = vec![start];
            if let Some(u) = used.get_mut(start) {
                *u = true;
            }
            let mut last = start;
            loop {
                let more = at.get(&next).and_then(|v| {
                    v.iter()
                        .copied()
                        .find(|&j| j != last && !used.get(j).copied().unwrap_or(true))
                });
                let Some(j) = more else { break };
                if let Some(u) = used.get_mut(j) {
                    *u = true;
                }
                chain.push(j);
                last = j;
                let Some(([m0, m1], _)) = pieces.get(j) else {
                    break;
                };
                next = if *m0 == next { *m1 } else { *m0 };
            }
            let closed = next == first && end_of(first, &at).is_none();
            let ends = if closed {
                None
            } else {
                Some([
                    end_of(first, &at).unwrap_or(ArcEnd::Open),
                    end_of(next, &at).unwrap_or(ArcEnd::Open),
                ])
            };
            arcs.push(Arc {
                pieces: chain
                    .iter()
                    .filter_map(|&i| pieces.get(i).map(|p| p.1))
                    .collect(),
                ends,
                triples: Vec::new(),
            });
        }
        DoubleCurve {
            arcs,
            events: self.events,
            triples: Vec::new(),
            unresolved: self.unresolved,
        }
    }
}
/// The triple points: the ordered station cube, cut until each box is dropped (a pair
/// proved not to meet in range, or no triple possible) or Krawczyk's test decides it
/// (module docs).
fn triples(
    rails: &Rails,
    curve: &mut DoubleCurve,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), RuledError> {
    let mut todo = Vec::new();
    for (i, p) in rails.pieces.iter().enumerate() {
        for (j, q) in rails.pieces.iter().enumerate().skip(i) {
            for r in rails.pieces.iter().skip(j) {
                todo.push([
                    Ivl::new(p.lo, p.hi),
                    Ivl::new(q.lo, q.hi),
                    Ivl::new(r.lo, r.hi),
                ]);
            }
        }
    }
    let mut proved: Vec<([Ivl; 3], [Ivl; 3])> = Vec::new();
    while let Some(x) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        let [u1, u2, u3] = x;
        let (e12, e23, e13) = (
            rails.enclose(u1, u2),
            rails.enclose(u2, u3),
            rails.enclose(u1, u3),
        );
        let (f12, f23, f13) = (e12.fractions(), e23.fractions(), e13.fractions());
        let apart = [(&e12, &f12), (&e23, &f23), (&e13, &f13)]
            .iter()
            .any(|(e, f)| excludes_zero(e.g) || f.out);
        // the three meets are one point: the same fraction along each ruling from both of
        // its pairs (rulings in one plane meet in pairs at three points)
        let split = disjoint(f12.l, f13.l) || disjoint(f12.m, f23.l) || disjoint(f13.m, f23.m);
        if apart || split || !triple_possible(rails, &x) {
            continue;
        }
        if proved.iter().any(|(b, _)| inside3(&x, b)) {
            continue;
        }
        let floor = |curve: &mut DoubleCurve| {
            curve.unresolved.push(Unresolved {
                at: PairBox { u: u1, w: u3 },
                reason: Reason::Triple,
            });
        };
        match triple_proof(rails, &x) {
            Proof::Root(r) => {
                // a root is unique in its box: one inside an earlier box, or an earlier one
                // inside this box, is that root
                if proved.iter().any(|(b, q)| inside3(&r, b) || inside3(q, &x)) {
                    continue;
                }
                match triple_at(rails, curve, &r) {
                    Triple::Point(t) => {
                        proved.push((x, r));
                        let id = curve.triples.len();
                        for a in t.arcs {
                            if let Some(arc) = curve.arcs.get_mut(a)
                                && !arc.triples.contains(&id)
                            {
                                arc.triples.push(id);
                            }
                        }
                        curve.triples.push(t);
                    }
                    Triple::Out => proved.push((x, r)),
                    Triple::Unknown => floor(curve),
                }
            }
            Proof::None => {}
            Proof::Unknown => match split3(&x) {
                Some([a, b]) => {
                    todo.push(a);
                    todo.push(b);
                }
                None => floor(curve),
            },
        }
    }
    Ok(())
}

/// Whether the box `(u1, u2, u3)` can hold a triple point: its stations can be ordered, and
/// neither ruling `u1` nor ruling `u3` is met only once. Two meets on ruling `u1` need `G`
/// to vanish twice along `u = u1`, which it cannot where `G_w` is zero-free between them;
/// likewise on `u3` with `G_u`. This drops the boxes about a pinch, where `u1 = u2 = u3`
/// solves the system.
fn triple_possible(rails: &Rails, x: &[Ivl; 3]) -> bool {
    let [u1, u2, u3] = *x;
    u1.lo < u2.hi
        && u2.lo < u3.hi
        && !excludes_zero(rails.enclose(u1, u2.hull(u3)).g_w)
        && !excludes_zero(rails.enclose(u1.hull(u2), u3).g_u)
}

/// What a proved root box of the triple system is.
enum Triple {
    /// Ordered stations, fractions in `[0, 1]` and an arc through each pair.
    Point(TriplePoint),
    /// Fractions proved out of range.
    Out,
    /// Neither decided.
    Unknown,
}

/// The triple point of a proved root box (see [`Triple`]).
fn triple_at(rails: &Rails, curve: &DoubleCurve, r: &[Ivl; 3]) -> Triple {
    let [u1, u2, u3] = *r;
    let (j1, j2, j3) = (rails.jet(u1), rails.jet(u2), rails.jet(u3));
    if !(u1.hi < u2.lo && u2.hi < u3.lo) {
        return Triple::Unknown;
    }
    let (f12, f13) = (
        rails.enclose(u1, u2).fractions(),
        rails.enclose(u1, u3).fractions(),
    );
    let l = [meet(f12.l, f13.l), f12.m, f13.m];
    let range = Ivl::new(0.0, 1.0);
    if l.iter().any(|t| disjoint(*t, range)) {
        return Triple::Out;
    }
    if !l.iter().all(|t| t.is_finite() && within(*t, range)) {
        return Triple::Unknown;
    }
    let arc_at = |u: Ivl, w: Ivl| {
        let hits =
            |b: &PairBox| b.u.lo <= u.hi && u.lo <= b.u.hi && b.w.lo <= w.hi && w.lo <= b.w.hi;
        curve
            .arcs
            .iter()
            .position(|a| a.pieces.iter().any(|p| hits(&p.at)))
    };
    let (Some(a12), Some(a13), Some(a23)) = (arc_at(u1, u2), arc_at(u1, u3), arc_at(u2, u3)) else {
        return Triple::Unknown;
    };
    let arcs = [a12, a13, a23];
    let [l1, l2, l3] = l;
    let point = add(j3.a[0], scale(l3, j3.d[0]));
    let normal = |j: &Jet, l: Ivl| unit(cross(add(j.a[1], scale(l, j.d[1])), j.d[0]));
    let normals = det(normal(&j1, l1), normal(&j2, l2), normal(&j3, l3));
    Triple::Point(TriplePoint {
        u: [u1, u2, u3],
        l,
        point,
        normals,
        arcs,
    })
}

/// Krawczyk's test for a triple point over `x = (u1, u2, u3)` (module docs): rulings `u1`
/// and `u2` meet, `u2` and `u3` meet, and at one point of ruling `u2`,
/// `G(u1, u2) = G(u2, u3) = m(u1, u2) - l(u2, u3) = 0`. `None` from the fraction's
/// component `i` where no component of `D x D[u, w]` is zero-free over the box.
fn triple_proof(rails: &Rails, x: &[Ivl; 3]) -> Proof<3> {
    let [u1, u2, u3] = *x;
    let pick = |e: &Enc| {
        let n = cross(e.d, e.e);
        (0..3)
            .filter(|&i| n.get(i).is_some_and(|t| excludes_zero(*t)))
            .max_by(|&i, &j| mig(n.get(i)).total_cmp(&mig(n.get(j))))
    };
    let (Some(i), Some(j)) = (pick(&rails.enclose(u1, u2)), pick(&rails.enclose(u2, u3))) else {
        return Proof::Unknown;
    };
    let f = |x: &[Ivl; 3]| -> [Ivl; 3] {
        let [u1, u2, u3] = *x;
        let (e12, e23) = (rails.enclose(u1, u2), rails.enclose(u2, u3));
        let (m, _, _) = second(&e12, i);
        let (l, _, _) = first(&e23, u3 - u2, j);
        [e12.g, e23.g, m - l]
    };
    let jac = |x: &[Ivl; 3]| -> [[Ivl; 3]; 3] {
        let [u1, u2, u3] = *x;
        let (e12, e23) = (rails.enclose(u1, u2), rails.enclose(u2, u3));
        let (_, m_u, m_w) = second(&e12, i);
        let (_, l_u, l_w) = first(&e23, u3 - u2, j);
        let z = Ivl::from(0.0);
        [
            [e12.g_u, e12.g_w, z],
            [z, e23.g_u, e23.g_w],
            [m_u, m_w - l_u, -l_w],
        ]
    };
    krawczyk(x, f, jac)
}

/// The fraction `m` on ruling `w` of a pair's meet, from component `i` of
/// `m (D x D[u, w]) = A[u, w] x D`, with its partials in `u` and `w`.
fn second(e: &Enc, i: usize) -> (Ivl, Ivl, Ivl) {
    let n = cross(e.d, e.e);
    let n_u = add(cross(e.d_u, e.e), cross(e.d, e.e_u));
    let n_w = cross(e.d, e.e_w);
    let p = cross(e.a, e.d);
    let p_u = add(cross(e.a_u, e.d), cross(e.a, e.d_u));
    let p_w = cross(e.a_w, e.d);
    quotient(i, p, p_u, p_w, n, n_u, n_w)
}

/// The fraction `l = m - δ k` on ruling `u` of a pair's meet, `δ = w - u`, from component
/// `i` of `l (D x D[u, w]) = A[u, w] x D + δ A[u, w] x D[u, w]`, with its partials.
fn first(e: &Enc, delta: Ivl, i: usize) -> (Ivl, Ivl, Ivl) {
    let n = cross(e.d, e.e);
    let n_u = add(cross(e.d_u, e.e), cross(e.d, e.e_u));
    let n_w = cross(e.d, e.e_w);
    let ae = cross(e.a, e.e);
    let p = add(cross(e.a, e.d), scale(delta, ae));
    let ae_u = add(cross(e.a_u, e.e), cross(e.a, e.e_u));
    let ae_w = add(cross(e.a_w, e.e), cross(e.a, e.e_w));
    let p_u = add(
        add(cross(e.a_u, e.d), cross(e.a, e.d_u)),
        sub(scale(delta, ae_u), ae),
    );
    let p_w = add(add(cross(e.a_w, e.d), ae), scale(delta, ae_w));
    quotient(i, p, p_u, p_w, n, n_u, n_w)
}

/// Component `i` of `p / n` with its partials.
fn quotient(i: usize, p: V3, p_u: V3, p_w: V3, n: V3, n_u: V3, n_w: V3) -> (Ivl, Ivl, Ivl) {
    let at = |v: V3| v.get(i).copied().unwrap_or_else(Ivl::whole);
    let (p, n) = (at(p), at(n));
    let n2 = n * n;
    (
        p / n,
        (at(p_u) * n - p * at(n_u)) / n2,
        (at(p_w) * n - p * at(n_w)) / n2,
    )
}

/// The least magnitude over an interval, 0 where it holds 0.
fn mig(t: Option<&Ivl>) -> f64 {
    t.map_or(0.0, |t| {
        if excludes_zero(*t) {
            t.lo.abs().min(t.hi.abs())
        } else {
            0.0
        }
    })
}

/// Krawczyk's test on the box `x` for `f` (at a point box) with partials `jac` (rows) over
/// a box: a root unique in `x` (`K` strictly inside, or inside with a contraction below 1),
/// none (`K` misses `x`), or neither.
fn krawczyk<const N: usize>(
    x: &[Ivl; N],
    f: impl Fn(&[Ivl; N]) -> [Ivl; N],
    jac: impl Fn(&[Ivl; N]) -> [[Ivl; N]; N],
) -> Proof<N>
where
    [[f64; N]; N]: Invert,
{
    let Some((k, q)) = k_box(x, &f, &jac) else {
        return Proof::Unknown;
    };
    if k.iter().zip(x).any(|(k, x)| disjoint(*k, *x)) {
        return Proof::None;
    }
    if !k.iter().all(|t| t.is_finite()) {
        return Proof::Unknown;
    }
    let strict = k.iter().zip(x).all(|(k, x)| k.lo > x.lo && k.hi < x.hi);
    let held = k.iter().zip(x).all(|(k, x)| k.lo >= x.lo && k.hi <= x.hi);
    if !(strict || (held && q < 1.0)) {
        return Proof::Unknown;
    }
    // the root is unique in `x` and inside every `K`: narrow until `K` stops narrowing
    let mut r = *x;
    for (r, k) in r.iter_mut().zip(k) {
        *r = meet(k, *r);
    }
    while let Some((k, _)) = k_box(&r, &f, &jac) {
        let mut next = r;
        for (n, k) in next.iter_mut().zip(k) {
            *n = meet(*n, k);
        }
        if next == r {
            break;
        }
        r = next;
    }
    Proof::Root(r)
}

/// Krawczyk's operator `K` over `x` and the contraction bound of `I - Y J(x)`, `None` where
/// the midpoint Jacobian is singular.
fn k_box<const N: usize>(
    x: &[Ivl; N],
    f: &impl Fn(&[Ivl; N]) -> [Ivl; N],
    jac: &impl Fn(&[Ivl; N]) -> [[Ivl; N]; N],
) -> Option<([Ivl; N], f64)>
where
    [[f64; N]; N]: Invert,
{
    if !x.iter().all(|t| t.is_finite()) {
        return None;
    }
    let mid = x.map(Ivl::mid);
    let j = jac(x);
    let mut cols = [[0.0; N]; N];
    for (i, row) in j.iter().enumerate() {
        for (jj, v) in row.iter().enumerate() {
            if let Some(slot) = cols.get_mut(jj).and_then(|c| c.get_mut(i)) {
                *slot = v.mid();
            }
        }
    }
    let y = cols.inverse_of_columns()?;
    let g = f(&mid.map(Ivl::from));
    let (c, q) = contraction(&y, &j);
    Some((k_operator(&mid, &y, &g, &c, x), q))
}

/// `x` inside `b`.
fn inside3(x: &[Ivl; 3], b: &[Ivl; 3]) -> bool {
    x.iter().zip(b).all(|(x, b)| b.lo <= x.lo && x.hi <= b.hi)
}

/// `x` halved across its widest station, `None` at the float floor.
fn split3(x: &[Ivl; 3]) -> Option<[[Ivl; 3]; 2]> {
    let (i, t) = x
        .iter()
        .enumerate()
        .max_by(|a, b| (a.1.hi - a.1.lo).total_cmp(&(b.1.hi - b.1.lo)))?;
    let c = t.mid();
    if !(t.lo < c && c < t.hi) {
        return None;
    }
    let (mut a, mut b) = (*x, *x);
    *a.get_mut(i)? = Ivl::new(t.lo, c);
    *b.get_mut(i)? = Ivl::new(c, t.hi);
    Some([a, b])
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

fn disjoint(a: Ivl, b: Ivl) -> bool {
    a.lo > b.hi || b.lo > a.hi
}

fn within(a: Ivl, b: Ivl) -> bool {
    b.lo <= a.lo && a.hi <= b.hi
}

/// Both enclosures of one value intersected (never empty for two true enclosures; the first
/// is kept should rounding say otherwise).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (cmax(a.lo, b.lo), cmin(a.hi, b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

fn meet3(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [meet(a0, b0), meet(a1, b1), meet(a2, b2)]
}

fn add(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 + b0, a1 + b1, a2 + b2]
}

fn sub(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 - b0, a1 - b1, a2 - b2]
}

fn neg(a: V3) -> V3 {
    a.map(|x| -x)
}

fn scale(s: Ivl, a: V3) -> V3 {
    a.map(|x| s * x)
}

fn div(a: V3, s: Ivl) -> V3 {
    a.map(|x| x / s)
}

fn cross(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

fn dot(a: V3, b: V3) -> Ivl {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0 * b0 + a1 * b1 + a2 * b2
}

fn det(a: V3, b: V3, c: V3) -> Ivl {
    dot(a, cross(b, c))
}

fn unit(a: V3) -> V3 {
    let n = dot(a, a).sqrt();
    div(a, n)
}

/// Columns to rows.
fn rows(c: [V3; 3]) -> [[Ivl; 3]; 3] {
    let [[a0, a1, a2], [b0, b1, b2], [c0, c1, c2]] = c;
    [[a0, b0, c0], [a1, b1, c1], [a2, b2, c2]]
}
