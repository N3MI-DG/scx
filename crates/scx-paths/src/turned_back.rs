// Written for solidcorex. Apache-2.0.
//! Whether the walls of a profile leaning on a planar path keep clear of each other where the
//! path bends tighter than the profile reaches, so that its sections turn back (PF6369).
//!
//! A profile square to its path folds there: a point past the bend's centre stops and runs
//! back along its own track. A leaning profile's points slide sideways as their sections turn
//! back, so their tracks may stay clear of themselves and of each other. Its walls then bound a
//! solid of the carried volume, though the sections sweep a sliver past the walls.
//!
//! On a path in one plane of unit normal `B` the profile turns about `B` with the tangent `T`.
//! A profile point keeps its height `y` along `B` and its offset `w = (wx, wy)` from the path
//! along `T` and `N = B x T`: its track is `p(s) + wx T + wy N`. Its velocity per unit of path
//! has the parts `1 - kappa wy` along `T` and `kappa wx` along `N`. Two walls meet only at one
//! height. Offsets of one height lie on a line across the path, and two outline points at one
//! height and one place on the path are apart. So [`clear`] proves every pair of outline
//! parts, each over a stretch of the path, apart by one of:
//!
//! - their heights differ;
//! - boxes about their tracks lie more than the zone apart;
//! - one of them crosses every section of the stretch holding both the same way (a point then
//!   meets each section once, at its own place);
//! - the two are one stretch of outline whose height only rises or only falls, so points of
//!   one height are one point, and the track's direction over the stretch holding both stays
//!   within a half turn: it advances along some direction and never comes back.
//!
//! What none of them settles is halved. Each end's section is held clear of the walls the same
//! way, and of the other end's. Every quantity is an interval over the whole part, so no
//! sample decides. What stays unsettled at the least part, or past [`MOST_PAIRS`], is not
//! proved clear, and the sweep is refused as undecided.
//!
//! That two walls do meet is shown by bounds too (`Walls::meets`). Take a stretch `Q` of the
//! outline higher within than at both its ends (or lower). At every height just under its top
//! it has two points, one either side of the top; the points of the section between them lie
//! in the box about `Q`. Let every offset in that box cross the section at the path's start
//! forwards and the section at a tight place backwards (`Q` is narrowed round its top until
//! they do or cannot). Then the strip those points sweep
//! between the two sections keeps its sense at the one and turns it at the other. Were the two
//! tracks and the strip's two ends one simple closed curve, the strip would cover its inside
//! with one sense, so they are not: a track meets the other, or itself, or an end. The ends
//! shrink to a point as the height nears the top (or the top is flat, and its own wall is
//! folded over itself), so walls meet.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::{Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::bend::curve_of;
use crate::space_path::PathSeg;

/// The most pairs of parts looked at before the walls are given up as not proved clear.
const MOST_PAIRS: u64 = 200_000;
/// The most halvings of a part.
const MOST_HALVINGS: u32 = 40;
/// The outline is halved to this part of the profile's extent before the path is: outline
/// parts tell apart by their heights, while two halves of a path stretch still ask for its hull.
/// Under it the wider of the two in space is halved ([`Walls::outline_first`]).
const FINE_OUTLINE: f64 = 1.0 / 64.0;
/// The equal parts of each path piece whose tangent and curvature are enclosed once.
const PARTS: u32 = 16;
/// The equal steps each side of the outline is read in ([`Walls::meets`], [`Walls::along`]).
const OUTLINE_STEPS: u32 = 128;
/// The slack kept on every angle compared (radians), far over its rounding.
const ANGLE_SLACK: f64 = 1e-9;

/// A stretch of the path: `lo` to `hi` counted in pieces, with its place, its tangent's angle
/// from the start tangent and its curvature, about the plane's normal.
#[derive(Clone, Copy)]
struct Part {
    lo: f64,
    hi: f64,
    at: [Ivl; 2],
    turn: Ivl,
    bend: Ivl,
}

/// A part of the outline: a stretch of one segment's curve.
#[derive(Clone, Copy, PartialEq)]
struct Cell {
    side: usize,
    lo: f64,
    hi: f64,
}

/// What a cell encloses: its offsets from the path, its height and its height's slope.
#[derive(Clone, Copy)]
struct Held {
    w: [Ivl; 2],
    y: Ivl,
    slope: Ivl,
}

/// One segment of the outline.
struct Side {
    curve: Curve2,
    lo: f64,
    hi: f64,
    /// Whether the curve runs as the loop does.
    ahead: bool,
    /// The side that follows it round its loop.
    next: usize,
}

struct Walls {
    segs: Vec<PathSeg>,
    curves: Vec<Option<Curve>>,
    parts: Vec<Part>,
    sides: Vec<Side>,
    /// The start's place, the start tangent `U`, `B x U` and `B`.
    p0: Point3,
    axes: [Vec3; 3],
    /// A profile point's offset and height: `at + x ex + y ey`, each along the axes.
    at: [f64; 3],
    ex: [f64; 3],
    ey: [f64; 3],
    /// The angle from the tangent to the section's normal, turned to face along the path.
    lean: f64,
    zone: f64,
}

/// What [`clear`] found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Standing {
    /// No two walls meet, proved.
    Clear,
    /// Two walls meet away from their common edge, proved.
    Crosses,
    /// Neither shown.
    Undecided,
}

fn sum(a: Ivl, b: f64) -> Ivl {
    a + Ivl::from(b)
}

/// The angles of the vectors in the box `x` by `y`; `None` where it holds the zero vector or
/// is too wide to tell.
fn angle(x: Ivl, y: Ivl) -> Option<Ivl> {
    let (mx, my) = (Ivl::from(x.mid()), Ivl::from(y.mid()));
    let (along, across) = (x * mx + y * my, y * mx - x * my);
    if !along.is_positive() || !along.is_finite() || !across.is_finite() {
        return None;
    }
    let least = fmath::atan2(across.lo, if across.lo < 0.0 { along.lo } else { along.hi });
    let most = fmath::atan2(across.hi, if across.hi > 0.0 { along.lo } else { along.hi });
    let mid = fmath::atan2(y.mid(), x.mid());
    Some(Ivl::new(
        mid + least - ANGLE_SLACK,
        mid + most + ANGLE_SLACK,
    ))
}

/// `a` by the whole turns that bring it nearest `to`.
fn lifted(a: Ivl, to: f64) -> Ivl {
    let turns = ((to - a.mid()) / TAU).round() * TAU;
    Ivl::new(a.lo + turns - ANGLE_SLACK, a.hi + turns + ANGLE_SLACK)
}

/// The cosine and the sine over the angles `a`.
fn turned(a: Ivl) -> [Ivl; 2] {
    let (mid, half) = (a.mid(), 0.5 * (a.hi - a.lo) + ANGLE_SLACK);
    let about = |v: f64| Ivl::new((v - half).max(-1.0), (v + half).min(1.0));
    [about(fmath::cos(mid)), about(fmath::sin(mid))]
}

fn apart(a: [Ivl; 2], b: [Ivl; 2], by: f64) -> bool {
    let [ax, ay] = a;
    let [bx, by_] = b;
    let gap = |p: Ivl, q: Ivl| (q.lo - p.hi).max(p.lo - q.hi);
    gap(ax, bx).max(gap(ay, by_)) > by
}

impl Walls {
    fn new(
        segs: &[PathSeg],
        loops: &[&[Segment]],
        plane: &Frame,
        normal: Vec3,
        (p0, t0): (Point3, Vec3),
        zone: f64,
    ) -> Option<Self> {
        let axes = [t0, normal.cross(t0), normal];
        let read = |v: Vec3| axes.map(|a| a.dot(v));
        let n = read(plane.z().as_vec());
        let [nu, nv, _] = if n[0] < 0.0 { n.map(|c| -c) } else { n };
        let mut sides: Vec<Side> = Vec::new();
        for chain in loops {
            let first = sides.len();
            for (i, s) in chain.iter().enumerate() {
                let (curve, over) = s.to_curve().ok()?;
                let from = curve.point(over.min());
                let ahead = from.distance(s.start()) <= from.distance(s.end());
                sides.push(Side {
                    curve,
                    lo: over.min(),
                    hi: over.max(),
                    ahead,
                    next: first + (i + 1) % chain.len(),
                });
            }
        }
        let mut walls = Self {
            segs: segs.to_vec(),
            curves: segs
                .iter()
                .map(|s| match s {
                    PathSeg::Bezier(b) => curve_of(b.ctrl()),
                    _ => None,
                })
                .collect(),
            parts: Vec::new(),
            sides,
            p0,
            axes,
            at: read(plane.origin() - p0),
            ex: read(plane.x().as_vec()),
            ey: read(plane.y().as_vec()),
            lean: fmath::atan2(nv, nu),
            zone,
        };
        let mut near = 0.0;
        for piece in 0..segs.len() {
            for k in 0..PARTS {
                let at = |k: u32| piece as f64 + f64::from(k) / f64::from(PARTS);
                let part = walls.part(at(k), at(k + 1), near)?;
                near = part.turn.mid();
                walls.parts.push(part);
            }
        }
        Some(walls)
    }

    /// The path over `lo` to `hi`, within one piece, its tangent's angle lifted near `near`.
    fn part(&self, lo: f64, hi: f64, near: f64) -> Option<Part> {
        let piece = (lo.floor() as usize).min(self.segs.len().checked_sub(1)?);
        let (a, b) = (lo - piece as f64, hi - piece as f64);
        let [u, v, _] = self.axes;
        let spot = |p: Point3| {
            let d = p - self.p0;
            [d.dot(u), d.dot(v)]
        };
        let (at, turn, bend) = match *self.segs.get(piece)? {
            PathSeg::Line { a: from, b: to } => {
                let d = to - from;
                let (p, q) = (spot(from.lerp(to, a)), spot(from.lerp(to, b)));
                let over = |i: usize| -> Option<Ivl> {
                    let (p, q) = (*p.get(i)?, *q.get(i)?);
                    Some(Ivl::checked(p.min(q), p.max(q)))
                };
                let turn = angle(Ivl::from(d.dot(u)), Ivl::from(d.dot(v)))?;
                ([over(0)?, over(1)?], turn, Ivl::from(0.0))
            }
            PathSeg::Arc {
                a: from,
                centre,
                axis,
                angle: sweep,
            } => {
                let [_, _, n] = self.axes;
                let sweep = if axis.dot(n) < 0.0 { -sweep } else { sweep };
                let [cu, cv] = spot(centre);
                let d = from - centre;
                let radius = fmath::hypot(d.dot(u), d.dot(v));
                let start = fmath::atan2(d.dot(v), d.dot(u));
                let (e, f) = (start + sweep * a, start + sweep * b);
                let round = Ivl::new(e.min(f) - ANGLE_SLACK, e.max(f) + ANGLE_SLACK);
                let r = Ivl::checked(radius, radius);
                let [c, s] = turned(round);
                let quarter = if sweep < 0.0 { -FRAC_PI_2 } else { FRAC_PI_2 };
                let bend = Ivl::from(1.0) / r;
                let bend = if sweep < 0.0 {
                    Ivl::new(-bend.hi, -bend.lo)
                } else {
                    bend
                };
                ([sum(r * c, cu), sum(r * s, cv)], sum(round, quarter), bend)
            }
            PathSeg::Bezier(_) => {
                let curve = self.curves.get(piece)?.as_ref()?;
                // the second derivative centred on the third: its plain hull is the whole span's,
                // which reads a bend's tightest curvature all along the span
                let jet = curve.enclose_jet2_hull_centred(Ivl::new(a, b));
                let along = |x: Vec3, d: [Ivl; 3]| {
                    let [dx, dy, dz] = d;
                    dx * Ivl::from(x.x) + dy * Ivl::from(x.y) + dz * Ivl::from(x.z)
                };
                let p = [
                    sum(jet.point.x, -self.p0.x),
                    sum(jet.point.y, -self.p0.y),
                    sum(jet.point.z, -self.p0.z),
                ];
                let [d1, d2] = jet.d.map(|d| [d.x, d.y, d.z]);
                let (x1, y1) = (along(u, d1), along(v, d1));
                let (x2, y2) = (along(u, d2), along(v, d2));
                let speed = (x1.square() + y1.square()).sqrt();
                if !speed.is_positive() {
                    return None;
                }
                let bend = (x1 * y2 - y1 * x2) / (speed * speed * speed);
                ([along(u, p), along(v, p)], angle(x1, y1)?, bend)
            }
            PathSeg::Helix { .. } => return None,
        };
        bend.is_finite().then_some(Part {
            lo,
            hi,
            at,
            turn: lifted(turn, near),
            bend,
        })
    }

    /// The parts that cover the path from `lo` to `hi`.
    fn over(&self, lo: f64, hi: f64) -> Option<Vec<Part>> {
        let mut out = Vec::new();
        for p in &self.parts {
            let (a, b) = (lo.max(p.lo), hi.min(p.hi));
            if a == p.lo && b == p.hi {
                out.push(*p);
            } else if a < b || (a == b && lo == hi && out.is_empty()) {
                out.push(self.part_in(a, b, p)?);
            }
        }
        (!out.is_empty()).then_some(out)
    }

    /// The path over `a` to `b` within `p`; a point at a piece's end is read on that piece.
    fn part_in(&self, a: f64, b: f64, p: &Part) -> Option<Part> {
        if a < b {
            return self.part(a, b, p.turn.mid());
        }
        // a point: the enclosures want a width
        let width = 1e-9;
        let (from, to) = if a - width >= p.lo {
            (a - width, a)
        } else {
            (a, a + width)
        };
        self.part(from, to, p.turn.mid())
    }

    fn held(&self, c: Cell) -> Option<Held> {
        let side = self.sides.get(c.side)?;
        let jet = side.curve.enclose_jet_over(c.lo, c.hi);
        let [d] = jet.d;
        let read = |i: usize, x: Ivl, y: Ivl, from: bool| -> Option<Ivl> {
            let r = x * Ivl::from(*self.ex.get(i)?) + y * Ivl::from(*self.ey.get(i)?);
            Some(if from { sum(r, *self.at.get(i)?) } else { r })
        };
        let (x, y) = (jet.point.x, jet.point.y);
        Some(Held {
            w: [read(0, x, y, true)?, read(1, x, y, true)?],
            y: read(2, x, y, true)?,
            slope: read(2, d.x, d.y, false)?,
        })
    }

    /// The outline from `a` to `b` where they are one stretch of it whose height only rises or
    /// only falls.
    fn one_way_up(&self, a: Cell, b: Cell) -> Option<[Ivl; 2]> {
        let steady = |h: &Held| h.slope.lo > 0.0 || h.slope.hi < 0.0;
        if a.side == b.side {
            let h = self.held(Cell {
                side: a.side,
                lo: a.lo.min(b.lo),
                hi: a.hi.max(b.hi),
            })?;
            if steady(&h) {
                return Some(h.w);
            }
        }
        for (a, b) in [(a, b), (b, a)] {
            let (s, t) = (self.sides.get(a.side)?, self.sides.get(b.side)?);
            if s.next != b.side || (a.side == b.side && a == b) {
                continue;
            }
            // `a` on to its side's end, `b` back to its side's start
            let (mut a, mut b) = (a, b);
            if s.ahead {
                a.hi = s.hi;
            } else {
                a.lo = s.lo;
            }
            if t.ahead {
                b.lo = t.lo;
            } else {
                b.hi = t.hi;
            }
            let (h, k) = (self.held(a)?, self.held(b)?);
            let up = |h: &Held, ahead: bool| (h.slope.lo > 0.0) == ahead;
            if steady(&h) && steady(&k) && up(&h, s.ahead) == up(&k, t.ahead) {
                let ([hx, hy], [kx, ky]) = (h.w, k.w);
                return Some([hx.hull(kx), hy.hull(ky)]);
            }
        }
        None
    }

    /// The directions of the tracks of the offsets `w` over `parts`, from the start tangent.
    fn directions(&self, w: [Ivl; 2], parts: &[Part]) -> Option<Ivl> {
        let [wx, wy] = w;
        let mut near = self.lean;
        let mut all: Option<Ivl> = None;
        for p in parts {
            let a = lifted(angle(Ivl::from(1.0) - p.bend * wy, p.bend * wx)?, near);
            near = a.mid();
            let a = a + p.turn;
            all = Some(all.map_or(a, |b| b.hull(a)));
        }
        all
    }

    /// Whether the offsets `w` cross every section over `parts` the way the path does.
    fn crosses_one_way(&self, w: [Ivl; 2], parts: &[Part]) -> bool {
        let turn = parts.iter().map(|p| p.turn).reduce(Ivl::hull);
        let (Some(turn), Some(d)) = (turn, self.directions(w, parts)) else {
            return false;
        };
        let normal = sum(turn, self.lean);
        d.hi < normal.lo + FRAC_PI_2 - ANGLE_SLACK && d.lo > normal.hi - FRAC_PI_2 + ANGLE_SLACK
    }

    /// A box about the tracks of the offsets `w` over `parts`.
    fn track(w: [Ivl; 2], parts: &[Part]) -> Option<[Ivl; 2]> {
        let [wx, wy] = w;
        parts
            .iter()
            .map(|p| {
                let ([c, s], [x, y]) = (turned(p.turn), p.at);
                [x + wx * c - wy * s, y + wx * s + wy * c]
            })
            .reduce(|[a, b], [c, d]| [a.hull(c), b.hull(d)])
    }

    fn pair_clear(&self, (a, b): (Cell, Cell), (s, t): ([f64; 2], [f64; 2])) -> Option<bool> {
        let (h, k) = (self.held(a)?, self.held(b)?);
        if h.y.hi < k.y.lo || k.y.hi < h.y.lo {
            return Some(true);
        }
        let ([s0, s1], [t0, t1]) = (s, t);
        let near = Self::track(h.w, &self.over(s0, s1)?)?;
        if apart(near, Self::track(k.w, &self.over(t0, t1)?)?, self.zone) {
            return Some(true);
        }
        let both = self.over(s0.min(t0), s1.max(t1))?;
        if self.crosses_one_way(h.w, &both) || self.crosses_one_way(k.w, &both) {
            return Some(true);
        }
        Some(self.one_way_up(a, b).is_some_and(|w| {
            self.directions(w, &both)
                .is_some_and(|d| d.hi - d.lo < PI - ANGLE_SLACK)
        }))
    }

    /// Whether the outline part `c` over the stretch `s` keeps clear of the section at the
    /// path's start, or of the one at its `end`; `along` is [`Self::along`].
    fn cap_clear(&self, c: Cell, s: [f64; 2], end: bool, along: Ivl) -> Option<bool> {
        let w = self.held(c)?.w;
        let [s0, s1] = s;
        let last = self.segs.len() as f64;
        let cap = self.over(if end { last } else { 0.0 }, if end { last } else { 0.0 })?;
        let [a, b] = if end { [s0, last] } else { [0.0, s1] };
        if self.crosses_one_way(w, &self.over(a, b)?) {
            return Some(true);
        }
        let walls = Self::track(w, &self.over(s0, s1)?)?;
        Some(self.off_section(walls, Self::track(w, &cap)?, &cap, along))
    }

    /// Whether everything in `walls` keeps more than the zone off the section `cap` holds: off
    /// its plane, on either side (a ring's end comes back behind its start), or past the
    /// profile's ends along it. `own` is the same offsets at that section: its points at one
    /// height lie on a line square to its normal's part in the path's plane, and lie `along` it
    /// from the path.
    fn off_section(&self, walls: [Ivl; 2], own: [Ivl; 2], cap: &[Part], along: Ivl) -> bool {
        let Some((turn, at)) = cap.first().map(|p| (sum(p.turn, self.lean), p.at)) else {
            return false;
        };
        let ([c, s], [x, y], [ox, oy], [px, py]) = (turned(turn), walls, own, at);
        let off = |v: Ivl, from: Ivl| v.lo > from.hi + self.zone || v.hi < from.lo - self.zone;
        off((x - ox) * c + (y - oy) * s, Ivl::from(0.0)) || off((y - py) * c - (x - px) * s, along)
    }

    /// How far the profile's points lie along a section's line from the path
    /// ([`Self::off_section`]), read over its outline's steps.
    fn along(&self) -> Option<Ivl> {
        let [c, s] = turned(Ivl::from(self.lean));
        let mut all: Option<Ivl> = None;
        for side in 0..self.sides.len() {
            for k in 0..OUTLINE_STEPS {
                let [x, y] = self.held(self.step(side, k)?)?.w;
                let here = y * c - x * s;
                all = Some(all.map_or(here, |a| a.hull(here)));
            }
        }
        all
    }

    /// Whether one of `cells` is still wider than [`FINE_OUTLINE`] of the `outline`, or than
    /// the farthest a point of it moves over one of `stretches`: halving the stretches alone
    /// would leave the boxes as wide as the cell.
    fn outline_first(
        &self,
        cells: &[Cell],
        stretches: &[[f64; 2]],
        outline: &[Ivl; 2],
    ) -> Option<bool> {
        let extent = |w: &[Ivl; 2]| w.iter().map(|i| i.hi - i.lo).fold(0.0, f64::max);
        let far = |i: &Ivl| i.lo.abs().max(i.hi.abs());
        let (mut widest, mut arm) = (0.0_f64, 0.0_f64);
        for &c in cells {
            let w = self.held(c)?.w;
            widest = widest.max(extent(&w));
            arm = arm.max(w.iter().map(far).sum());
        }
        if widest > FINE_OUTLINE * extent(outline) {
            return Some(true);
        }
        let mut moved = 0.0_f64;
        for &[a, b] in stretches {
            let hull = self
                .over(a, b)?
                .into_iter()
                .map(|p| (p.at, p.turn))
                .reduce(|([x, y], t), ([u, v], r)| ([x.hull(u), y.hull(v)], t.hull(r)))?;
            moved = moved.max(extent(&hull.0) + arm * (hull.1.hi - hull.1.lo));
        }
        Some(widest > moved)
    }

    fn clear(&self, budget: &mut Budget) -> Option<bool> {
        let whole = [0.0, self.segs.len() as f64];
        let cells: Vec<Cell> = self
            .sides
            .iter()
            .enumerate()
            .map(|(side, s)| Cell {
                side,
                lo: s.lo,
                hi: s.hi,
            })
            .collect();
        let mut outline: Option<[Ivl; 2]> = None;
        for &c in &cells {
            let [x, y] = self.held(c)?.w;
            outline = Some(outline.map_or([x, y], |[a, b]| [a.hull(x), b.hull(y)]));
        }
        let outline = outline?;
        let along = self.along()?;
        let mut seen = 0_u64;
        let mut count = |budget: &mut Budget| -> Option<()> {
            seen += 1;
            (seen <= MOST_PAIRS && budget.charge(1).is_ok()).then_some(())
        };
        // the end sections keep clear of the walls
        for end in [false, true] {
            let mut todo: Vec<_> = cells.iter().map(|&c| (c, whole, 0)).collect();
            while let Some((c, s, depth)) = todo.pop() {
                count(budget)?;
                if self.cap_clear(c, s, end, along)? {
                    continue;
                }
                if depth == MOST_HALVINGS {
                    return Some(false);
                }
                if self.outline_first(&[c], &[s], &outline)? {
                    todo.extend(halves(c).map(|c| (c, s, depth + 1)));
                } else {
                    todo.extend(halved(s).map(|s| (c, s, depth + 1)));
                }
            }
        }
        // and of each other: every point of one off the other
        let [start, stop] = whole.map(|x| self.over(x, x));
        let (start, stop) = (start?, stop?);
        let mut todo: Vec<_> = cells.iter().map(|&c| (c, 0)).collect();
        while let Some((c, depth)) = todo.pop() {
            count(budget)?;
            let w = self.held(c)?.w;
            let (first, last) = (Self::track(w, &start)?, Self::track(w, &stop)?);
            if self.off_section(last, first, &start, along) {
                continue;
            }
            if depth == MOST_HALVINGS {
                return Some(false);
            }
            todo.extend(halves(c).map(|c| (c, depth + 1)));
        }
        // every two parts of the walls
        let mut todo = Vec::new();
        for (i, &a) in cells.iter().enumerate() {
            for &b in cells.iter().skip(i) {
                todo.push(((a, b), (whole, whole), 0));
            }
        }
        while let Some(((a, b), (s, t), depth)) = todo.pop() {
            count(budget)?;
            if self.pair_clear((a, b), (s, t))? {
                continue;
            }
            if depth == MOST_HALVINGS {
                return Some(false);
            }
            let outline_first = self.outline_first(&[a, b], &[s, t], &outline)?;
            // a part against itself: the two mixed halves are one pair
            let own = a == b && s == t;
            for i in 0..2 {
                for j in 0..2 {
                    if own && i > j {
                        continue;
                    }
                    let next = if outline_first {
                        let (p, q) = (*halves(a).get(i)?, *halves(b).get(j)?);
                        ((p, q), (s, t))
                    } else {
                        ((a, b), (*halved(s).get(i)?, *halved(t).get(j)?))
                    };
                    todo.push((next.0, next.1, depth + 1));
                }
            }
        }
        Some(true)
    }

    /// Whether two walls are shown to meet: some stretch of the outline, higher (or lower)
    /// within than at both its ends, crosses the section at the path's start forwards and the
    /// one at `at` backwards, all of it (module docs).
    fn meets(&self, at: f64) -> bool {
        let (Some(start), Some(tight)) = (self.over(0.0, 0.0), self.over(at, at)) else {
            return false;
        };
        // how fast the offsets `w` cross the section: the sign is the path's own at the start
        let (cos, sin) = (fmath::cos(self.lean), fmath::sin(self.lean));
        let rounded = Ivl::new(-ANGLE_SLACK, ANGLE_SLACK);
        let speed = |[wx, wy]: [Ivl; 2], p: &Part| {
            (Ivl::from(1.0) - p.bend * wy) * (Ivl::from(cos) + rounded)
                + p.bend * wx * (Ivl::from(sin) + rounded)
        };
        let turns_back = |w: [Ivl; 2]| {
            start.iter().all(|p| speed(w, p).lo > 0.0) && tight.iter().all(|p| speed(w, p).hi < 0.0)
        };
        // whether the outline's height is more half way over the stretch than at its ends, or less
        let peaks = |side: usize, [a, b]: [f64; 2]| {
            let height = |x: f64| self.held(self.place(side, x)?).map(|h| h.y);
            let (Some(from), Some(mid), Some(to)) = (height(a), height(0.5 * (a + b)), height(b))
            else {
                return false;
            };
            mid.lo > from.hi.max(to.hi) || mid.hi < from.lo.min(to.lo)
        };
        let shown = |side: usize, mut over: [f64; 2]| {
            for _ in 0..MOST_HALVINGS {
                let Some(w) = self.stretch(side, over) else {
                    return false;
                };
                if turns_back(w) {
                    return true;
                }
                if tight.iter().any(|p| speed(w, p).lo > 0.0) {
                    return false;
                }
                // the half of it round the same extreme: five of them, so that one has it well
                // inside its middle
                let [a, b] = over;
                let (eighth, half) = (0.125 * (b - a), 0.5 * (b - a));
                let Some(next) = (0..=4_u32)
                    .map(|j| a + f64::from(j) * eighth)
                    .map(|a| [a, a + half])
                    .find(|&w| peaks(side, w))
                else {
                    return false;
                };
                over = next;
            }
            false
        };
        // stretches of six steps, one from every step: an extreme lies well inside one
        let steps = f64::from(OUTLINE_STEPS);
        (0..self.sides.len()).any(|side| {
            (0..OUTLINE_STEPS).any(|k| {
                let over = [f64::from(k) / steps, f64::from(k + 6) / steps];
                peaks(side, over) && shown(side, over)
            })
        })
    }

    /// The point of the outline at `x` along `side`, as its loop runs, as a part of the whole
    /// side; past 1 on the side that follows.
    fn place(&self, side: usize, x: f64) -> Option<Cell> {
        let s = self.sides.get(side)?;
        if x > 1.0 {
            return self.place(s.next, x - 1.0);
        }
        let x = if s.ahead { x } else { 1.0 - x };
        let at = (s.lo + (s.hi - s.lo) * x).clamp(s.lo, s.hi);
        Some(Cell {
            side,
            lo: at,
            hi: at,
        })
    }

    /// The offsets of the outline from `a` to `b` along `side`, as [`Self::place`] reads them.
    fn stretch(&self, side: usize, [a, b]: [f64; 2]) -> Option<[Ivl; 2]> {
        let within = |a: f64, b: f64, side: usize| {
            let (p, q) = (self.place(side, a)?, self.place(side, b)?);
            let (lo, hi) = (p.lo.min(q.lo), p.hi.max(q.hi));
            self.held(Cell { side, lo, hi }).map(|h| h.w)
        };
        let next = self.sides.get(side)?.next;
        if a >= 1.0 {
            return self.stretch(next, [a - 1.0, b - 1.0]);
        }
        if b <= 1.0 {
            return within(a, b, side);
        }
        let ([x, y], [u, v]) = (within(a, 1.0, side)?, within(0.0, b - 1.0, next)?);
        Some([x.hull(u), y.hull(v)])
    }

    /// The `k`-th of the [`OUTLINE_STEPS`] equal steps along `side`, as its loop runs, and past
    /// its end those of the side that follows.
    fn step(&self, side: usize, k: u32) -> Option<Cell> {
        let s = self.sides.get(side)?;
        if k >= OUTLINE_STEPS {
            return self.step(s.next, k - OUTLINE_STEPS);
        }
        let k = if s.ahead { k } else { OUTLINE_STEPS - 1 - k };
        let at = |k: u32| s.lo + (s.hi - s.lo) * (f64::from(k) / f64::from(OUTLINE_STEPS));
        Some(Cell {
            side,
            lo: at(k),
            hi: at(k + 1),
        })
    }
}

fn halved([a, b]: [f64; 2]) -> [[f64; 2]; 2] {
    let mid = 0.5 * (a + b);
    [[a, mid], [mid, b]]
}

fn halves(c: Cell) -> [Cell; 2] {
    halved([c.lo, c.hi]).map(|[lo, hi]| Cell { lo, hi, ..c })
}

/// Whether the walls the outline `loops` on `plane` sweeps along `segs`, an open run without
/// corners in the plane of unit normal `normal`, keep clear of each other (module docs).
/// `tight` is the place, a piece and its parameter, where the sections turn back.
pub(crate) fn clear(
    segs: &[PathSeg],
    (loops, plane): (&[&[Segment]], &Frame),
    normal: Vec3,
    start: (Point3, Vec3),
    tight: (usize, f64),
    zone: f64,
    budget: &mut Budget,
) -> Standing {
    let Some(walls) = Walls::new(segs, loops, plane, normal, start, zone) else {
        return Standing::Undecided;
    };
    let (piece, x) = tight;
    if walls.meets(piece as f64 + x) {
        return Standing::Crosses;
    }
    match walls.clear(budget) {
        Some(true) => Standing::Clear,
        _ => Standing::Undecided,
    }
}
