// Written for solidcorex. Apache-2.0.
//! A circle or ellipse seen edge-on is one line on paper (the pin's `join_edge_on`,
//! `hlr.rs`, #19078).
//!
//! Its image is a segment the curve runs along and back: each point of the segment is the
//! image of two points of the curve, one on each half turn, and it is drawn as the more
//! visible of them. Its drawn spans come out of the cuts and [`super::Cover`] as they lie
//! along the curve: one each side of its seam, and the far half's lying over the near
//! half's. So the line's drawn spans are laid on the segment as intervals, joined per
//! visibility (seen over uncertain over hidden, each less the ones above it, runs closer than
//! the drawing's coincidence joined), and each run is drawn as one span: on the half turn of
//! the span that lies most along it, the run's points there (past the seam of a closed curve
//! where the run crosses it). The parts of the old drawn spans (and of those it already
//! covered itself) no run takes lie under the runs on the sheet: [`super::Cover::Under`] this
//! line. A line whose drawn spans are not all
//! seen, hidden or uncertain (one waits), or whose run lies on no half turn of the curve
//! drawn, is left as it is, as the pin leaves a line that is not one straight segment.
//!
//! The segment's coordinate is `g(t) = cos(t - base)` for the image `c + L g(t) u`
//! ([`Map::EdgeOn`]): `t = base + m pi + acos(+-g)` on the half turn `m`.

use core::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_planar::Curve2;

use super::{Cover, Drawn, Span, Visibility, Work};
use crate::project::Map;

/// A drawn span on the segment: its `g` range, its rank (0 seen, 1 uncertain, 2 hidden) and
/// its place in the line's spans.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OnLine {
    pub(super) lo: f64,
    pub(super) hi: f64,
    pub(super) rank: u8,
    pub(super) span: usize,
}

/// The runs the line is drawn as: each rank's union (runs closer than `tol` joined, each with
/// the span that lies most along it) less the runs of the ranks above it, parts no longer
/// than `tol` dropped. In rank order, then along the segment.
pub(super) fn join(list: &[OnLine], tol: f64) -> Vec<OnLine> {
    let mut above: Vec<OnLine> = Vec::new();
    for rank in 0..3 {
        let mut mine: Vec<OnLine> = list.iter().filter(|s| s.rank == rank).copied().collect();
        mine.sort_by(|x, y| x.lo.total_cmp(&y.lo));
        // the union, each run keeping the longest span it holds
        let mut runs: Vec<(OnLine, f64)> = Vec::new();
        for s in mine {
            match runs.last_mut() {
                Some((run, best)) if s.lo <= run.hi + tol => {
                    if s.hi - s.lo > *best {
                        run.span = s.span;
                        *best = s.hi - s.lo;
                    }
                    run.hi = run.hi.max(s.hi);
                }
                _ => runs.push((s, s.hi - s.lo)),
            }
        }
        // less every run above
        let mut out = Vec::new();
        for (run, _) in runs {
            let mut rest = vec![(run.lo, run.hi)];
            for a in &above {
                rest = rest
                    .into_iter()
                    .flat_map(|(l, h)| {
                        if a.hi <= l || a.lo >= h {
                            vec![(l, h)]
                        } else {
                            vec![(l, a.lo.max(l)), (a.hi.min(h), h)]
                        }
                    })
                    .filter(|(l, h)| h - l > tol)
                    .collect();
            }
            out.extend(rest.into_iter().map(|(lo, hi)| OnLine { lo, hi, ..run }));
        }
        above.extend(out);
    }
    above
}

/// The rank a drawn span's visibility joins under; `None` for one that waits.
fn rank(v: Visibility) -> Option<u8> {
    match v {
        Visibility::Visible => Some(0),
        Visibility::Uncertain => Some(1),
        Visibility::Hidden { .. } => Some(2),
        Visibility::Pending(_) => None,
    }
}

/// `[lo, hi]` less every range of `cut` (each also a period either side when `period` is
/// given), parts whose `g` extent is within `tol` dropped.
fn less_ranges(
    lo: f64,
    hi: f64,
    cut: &[[f64; 2]],
    period: Option<f64>,
    g_extent: &dyn Fn(f64, f64) -> f64,
    tol: f64,
) -> Vec<[f64; 2]> {
    let shifts: &[f64] = if period.is_some() {
        &[-1.0, 0.0, 1.0]
    } else {
        &[0.0]
    };
    let p = period.unwrap_or(0.0);
    let mut rest = vec![[lo, hi]];
    for c in cut {
        for k in shifts {
            let (a, b) = (c[0] + k * p, c[1] + k * p);
            rest = rest
                .into_iter()
                .flat_map(|[l, h]| {
                    if b <= l || a >= h {
                        vec![[l, h]]
                    } else {
                        vec![[l, a.max(l)], [b.min(h), h]]
                    }
                })
                .filter(|&[l, h]| h > l && g_extent(l, h) > tol)
                .collect();
        }
    }
    rest
}

impl Work<'_, '_> {
    /// Line `n`'s spans with an edge-on circle's or ellipse's drawn spans joined into one
    /// span per run on its segment (the module notes); other lines as they are.
    pub(super) fn join_edge_on(&self, n: usize, spans: &mut Vec<Span>) {
        let Some(item) = self.items.get(n) else {
            return;
        };
        if !matches!(
            item.curve,
            Some(Drawn::Curve(Curve::Circle(_) | Curve::Ellipse(_)))
        ) {
            return;
        }
        // every piece on the segment, `g = cos(t - base)`, and the image's half length
        let mut base = None;
        let mut half = 0.0_f64;
        for p in &item.pieces {
            let (
                Map::EdgeOn {
                    base: b, g0, g1, ..
                },
                Curve2::Line { start, end },
            ) = (p.map, &p.image)
            else {
                return;
            };
            base.get_or_insert(b);
            let dg = (g1 - g0).abs();
            if dg > 0.5 {
                half = half.max((*end - *start).length() / dg);
            }
        }
        let Some(base) = base else {
            return;
        };
        if half.is_nan() || half <= 0.0 {
            return;
        }
        let tol = self.sheet_pad() / half;
        let g = |t: f64| fmath::cos(t - base);
        // `g`'s range over `[a, b]`: its ends and the turns `base + k pi` inside
        let extent = |a: f64, b: f64| -> (f64, f64) {
            let (mut lo, mut hi) = (g(a).min(g(b)), g(a).max(g(b)));
            let mut k = ((a - base) / PI).ceil();
            while base + k * PI < b {
                let v = if (k.rem_euclid(2.0)) == 0.0 {
                    1.0
                } else {
                    -1.0
                };
                lo = lo.min(v);
                hi = hi.max(v);
                k += 1.0;
            }
            (lo, hi)
        };
        let mut list = Vec::new();
        for (k, s) in spans.iter().enumerate() {
            if s.cover != Cover::Drawn {
                continue;
            }
            let Some(rank) = rank(s.visibility) else {
                return;
            };
            let (lo, hi) = extent(s.t.min(), s.t.max());
            list.push(OnLine {
                lo,
                hi,
                rank,
                span: k,
            });
        }
        if list.len() < 2 {
            return;
        }
        // the curve's drawn parameters: a closed curve's whole turn wraps
        let (r0, r1) = item
            .ranges
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), r| {
                (a.min(r[0]), b.max(r[1]))
            });
        let closed = item.ranges.len() == 1 && r1 - r0 >= TAU * (1.0 - 1e-12);
        let slack = 1e-12 * (1.0 + r0.abs().max(r1.abs()));
        let runs = join(&list, tol);
        let mut drawn: Vec<Span> = Vec::with_capacity(runs.len());
        for run in &runs {
            let Some(rep) = spans.get(run.span) else {
                return;
            };
            // the half turn of the span that lies most along the run, and the run's points on it
            let m = ((rep.t.mid() - base) / PI).floor();
            let sign = if m.rem_euclid(2.0) == 0.0 { 1.0 } else { -1.0 };
            let at = |x: f64| base + m * PI + fmath::acos((sign * x).clamp(-1.0, 1.0));
            let (a, b) = (at(run.lo), at(run.hi));
            let (mut lo, mut hi) = (a.min(b), a.max(b));
            if closed {
                // the copy that starts inside the turn
                let k = ((lo - r0) / TAU).floor();
                lo -= k * TAU;
                hi -= k * TAU;
            } else if lo < r0 - slack || hi > r1 + slack {
                return;
            }
            let Some(t) = Extent1d::new(lo, hi) else {
                return;
            };
            drawn.push(Span {
                t,
                visibility: rep.visibility,
                cover: Cover::Drawn,
            });
        }
        let cut: Vec<[f64; 2]> = drawn.iter().map(|s| [s.t.min(), s.t.max()]).collect();
        let period = closed.then_some(TAU);
        // a run must not lie over a span another line covers
        let own = |c: Cover| c == Cover::Drawn || c == Cover::Under { line: n };
        for s in spans.iter().filter(|s| !own(s.cover)) {
            let left = less_ranges(s.t.min(), s.t.max(), &cut, period, &|_, _| 1.0, 0.0);
            if left.len() != 1 || left.first() != Some(&[s.t.min(), s.t.max()]) {
                return;
            }
        }
        let g_len = |a: f64, b: f64| {
            let (lo, hi) = extent(a, b);
            hi - lo
        };
        let mut out: Vec<Span> = Vec::with_capacity(spans.len() + drawn.len());
        for s in spans.iter() {
            if !own(s.cover) {
                out.push(*s);
                continue;
            }
            for [l, h] in less_ranges(s.t.min(), s.t.max(), &cut, period, &g_len, tol) {
                if let Some(t) = Extent1d::new(l, h) {
                    out.push(Span {
                        t,
                        visibility: s.visibility,
                        cover: Cover::Under { line: n },
                    });
                }
            }
        }
        out.extend(drawn);
        out.sort_by(|x, y| x.t.min().total_cmp(&y.t.min()));
        // adjacent spans of one visibility and one cover as one
        let mut merged: Vec<Span> = Vec::with_capacity(out.len());
        for s in out {
            match merged.last_mut() {
                Some(last)
                    if last.visibility == s.visibility
                        && last.cover == s.cover
                        && last.t.max() == s.t.min() =>
                {
                    if let Some(m) = Extent1d::new(last.t.min(), s.t.max()) {
                        last.t = m;
                    }
                }
                _ => merged.push(s),
            }
        }
        *spans = merged;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn on(lo: f64, hi: f64, rank: u8, span: usize) -> OnLine {
        OnLine { lo, hi, rank, span }
    }

    fn ranges(runs: &[OnLine]) -> Vec<(u8, f64, f64)> {
        let mut out: Vec<(u8, f64, f64)> = runs.iter().map(|r| (r.rank, r.lo, r.hi)).collect();
        out.sort_by(|x, y| x.1.total_cmp(&y.1));
        out
    }

    /// Ported from the pin (`an_edge_on_lines_visible_run_wins_over_what_lies_under_it`): a
    /// point of an edge-on line is the image of two points of the curve, and it is drawn as
    /// the more visible of them: a hidden far half under a visible near half is drawn only
    /// where nothing more visible lies, and an uncertain stretch only where nothing visible
    /// does. (Covered spans take no part: the caller leaves them out.)
    #[test]
    fn an_edge_on_lines_visible_run_wins_over_what_lies_under_it() {
        let (v, u, h) = (0, 1, 2);
        assert_eq!(
            ranges(&join(&[on(-5.0, 5.0, v, 0), on(-10.0, 10.0, h, 1)], 1e-9)),
            [(h, -10.0, -5.0), (v, -5.0, 5.0), (h, 5.0, 10.0)],
        );
        assert_eq!(
            ranges(&join(
                &[
                    on(-10.0, 0.0, u, 0),
                    on(-2.0, 3.0, v, 1),
                    on(-10.0, 10.0, h, 2)
                ],
                1e-9
            )),
            [(u, -10.0, -2.0), (v, -2.0, 3.0), (h, 3.0, 10.0)],
        );
        assert_eq!(
            ranges(&join(&[on(-5.0, 5.0, v, 0)], 1e-9)),
            [(v, -5.0, 5.0)]
        );
    }

    /// Runs closer than the tolerance are one, and keep the span that lies most along them.
    #[test]
    fn close_runs_join_and_keep_their_longest_span() {
        let runs = join(&[on(0.0, 1.0, 0, 0), on(1.0 + 1e-10, 4.0, 0, 1)], 1e-9);
        assert_eq!(runs.len(), 1);
        assert_eq!(runs[0].span, 1);
        assert!((runs[0].lo - 0.0).abs() < 1e-15 && (runs[0].hi - 4.0).abs() < 1e-15);
    }

    /// A range less others, wrapping by a period, drops parts within the tolerance.
    #[test]
    fn ranges_less_others_wrap_by_the_period() {
        let len = |a: f64, b: f64| b - a;
        assert_eq!(
            less_ranges(0.0, 4.0, &[[1.0, 2.0]], None, &len, 1e-9),
            [[0.0, 1.0], [2.0, 4.0]]
        );
        assert!(less_ranges(0.0, 1.0, &[[5.0, 7.0]], Some(6.0), &len, 1e-9).is_empty());
        assert_eq!(
            less_ranges(0.0, 2.0, &[[5.5, 7.0]], Some(6.0), &len, 1e-9),
            [[1.0, 2.0]]
        );
        assert!(less_ranges(0.0, 1.0, &[[1e-12, 1.0]], None, &len, 1e-9).is_empty());
    }
}
