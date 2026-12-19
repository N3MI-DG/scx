// Written for solidcorex. Apache-2.0.
//! What a run found, read back from its scans: the regions of each signature along each
//! scan, a map (text and SVG), which parameters each signature's edges depend on, and the
//! proposals for the triage inbox (one per failure signature, never one per value).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use super::{Edge, Line, format};
use crate::case::{Point, Value};
use crate::json::Json;

/// The signature of a point every kernel builds and agrees on.
pub const AGREE: &str = "agree";

/// A run of one signature along a scan: from `from` to `to` (the edges' midpoints bound it,
/// the scan's ends bound the outer ones).
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    /// Where it starts.
    pub from: f64,
    /// Where it ends.
    pub to: f64,
    /// Its failure signature.
    pub sig: String,
}

fn mid(e: &Edge) -> f64 {
    e.lo + (e.hi - e.lo) / 2.0
}

/// The regions along a scan, in order.
#[must_use]
pub fn regions(line: &Line) -> Vec<Region> {
    let (Some(first), Some(last)) = (line.samples.first(), line.samples.last()) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let (mut from, mut sig) = (first.0, first.1.failure.clone());
    for e in &line.edges {
        out.push(Region {
            from,
            to: mid(e),
            sig: sig.clone(),
        });
        from = mid(e);
        sig.clone_from(&e.hi_sig);
    }
    out.push(Region {
        from,
        to: last.0,
        sig,
    });
    out
}

/// Whether a signature is a failure the kernels are asked to fix, rather than agreement or
/// the case's own refusal of a point outside its domain.
#[must_use]
pub fn is_failure(sig: &str) -> bool {
    sig != AGREE && !sig.starts_with("domain:")
}

/// The parameters of `p` that differ from `base`, as `k=v` text (`defaults` for none),
/// leaving out `axis`.
#[must_use]
pub fn label(p: &Point, base: &Point, axis: &str) -> String {
    let d: Vec<String> = p
        .iter()
        .filter(|(k, v)| k.as_str() != axis && base.get(*k) != Some(*v))
        .map(|(k, v)| format!("{k}={}", v.text()))
        .collect();
    if d.is_empty() {
        "defaults".to_string()
    } else {
        d.join(" ")
    }
}

/// How an edge's position moves with one parameter.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Moves {
    /// Pairs of scans, differing in this parameter alone, with the edge in both at the same
    /// place (within the resolution).
    pub fixed: usize,
    /// Pairs with the edge in both, at different places.
    pub moved: usize,
    /// The largest shift in position per unit of the parameter, over the pairs that moved.
    pub slope: f64,
    /// The largest shift, in the axis' unit.
    pub shift: f64,
    /// Pairs where the edge (or the signature's region) exists in one scan and not the other.
    pub presence: usize,
}

impl Moves {
    /// The verdict in one word.
    #[must_use]
    pub fn word(&self) -> &'static str {
        if self.fixed + self.moved + self.presence == 0 {
            "untested"
        } else if self.moved > 0 && self.presence > 0 {
            "moves+presence"
        } else if self.moved > 0 {
            "moves"
        } else if self.presence > 0 {
            "presence"
        } else {
            "fixed"
        }
    }
}

/// An edge's identity within a scan: its transition and which occurrence of it.
type EdgeKey = (String, String, usize);

fn edge_keys(line: &Line) -> BTreeMap<EdgeKey, &Edge> {
    let mut seen: BTreeMap<(String, String), usize> = BTreeMap::new();
    let mut out = BTreeMap::new();
    for e in &line.edges {
        let n = seen
            .entry((e.lo_sig.clone(), e.hi_sig.clone()))
            .or_insert(0);
        out.insert((e.lo_sig.clone(), e.hi_sig.clone(), *n), e);
        *n += 1;
    }
    out
}

/// The one parameter two scans' points differ in (other than the axis), when it is one.
fn differ(a: &Line, b: &Line) -> Option<(String, Value, Value)> {
    let mut found = None;
    let keys: BTreeSet<&String> = a.point.keys().chain(b.point.keys()).collect();
    for k in keys {
        if *k == a.axis {
            continue;
        }
        let (x, y) = (a.point.get(k)?, b.point.get(k)?);
        if x != y {
            if found.is_some() {
                return None;
            }
            found = Some((k.clone(), x.clone(), y.clone()));
        }
    }
    found
}

/// What the scans found for each failure signature.
#[derive(Debug, Clone, Default)]
pub struct Summary {
    /// The scans, as given.
    pub lines: Vec<Line>,
    /// Per signature: the scans it appears in, its regions and its edges.
    pub sigs: BTreeMap<String, SigInfo>,
}

/// One signature's totals and dependence.
#[derive(Debug, Clone, Default)]
pub struct SigInfo {
    /// The fine signature of the first sample seen.
    pub fine: String,
    /// Scans it appears in.
    pub scans: usize,
    /// Regions of it, over all scans.
    pub regions: usize,
    /// Edges with it on a side.
    pub edges: usize,
    /// Per parameter, how its edges move.
    pub depends: BTreeMap<String, Moves>,
}

/// Reads the scans' edges and regions into a summary: per signature the dependence of its
/// edges on each context parameter, from every pair of scans (on one axis) whose contexts
/// differ in that parameter alone.
#[must_use]
pub fn summarize(lines: Vec<Line>) -> Summary {
    let mut sigs: BTreeMap<String, SigInfo> = BTreeMap::new();
    for l in &lines {
        for (_, s) in &l.samples {
            sigs.entry(s.failure.clone()).or_insert_with(|| SigInfo {
                fine: s.fine.clone(),
                ..SigInfo::default()
            });
        }
        let present: BTreeSet<&str> = l.samples.iter().map(|(_, s)| s.failure.as_str()).collect();
        for s in present {
            if let Some(i) = sigs.get_mut(s) {
                i.scans += 1;
            }
        }
        for r in regions(l) {
            if let Some(i) = sigs.get_mut(&r.sig) {
                i.regions += 1;
            }
        }
        for e in &l.edges {
            for s in [&e.lo_sig, &e.hi_sig] {
                if let Some(i) = sigs.get_mut(s) {
                    i.edges += 1;
                }
            }
        }
    }
    for (ai, a) in lines.iter().enumerate() {
        for b in lines.iter().skip(ai + 1) {
            if a.axis != b.axis {
                continue;
            }
            let Some((param, x, y)) = differ(a, b) else {
                continue;
            };
            let dp = match (&x, &y) {
                (Value::Num(p), Value::Num(q)) => (p - q).abs(),
                _ => 0.0,
            };
            let (ka, kb) = (edge_keys(a), edge_keys(b));
            let all: BTreeSet<&EdgeKey> = ka.keys().chain(kb.keys()).collect();
            let mut note = |sig: &str, f: &mut dyn FnMut(&mut Moves)| {
                if let Some(i) = sigs.get_mut(sig).filter(|_| is_failure(sig)) {
                    f(i.depends.entry(param.clone()).or_default());
                }
            };
            for k in all {
                let touched = [&k.0, &k.1];
                match (ka.get(k), kb.get(k)) {
                    (Some(p), Some(q)) => {
                        let shift = (mid(p) - mid(q)).abs();
                        let slack = (p.hi - p.lo) + (q.hi - q.lo);
                        for s in touched {
                            note(s, &mut |m| {
                                if shift > slack {
                                    m.moved += 1;
                                    m.shift = m.shift.max(shift);
                                    if dp > 0.0 {
                                        m.slope = m.slope.max(shift / dp);
                                    }
                                } else {
                                    m.fixed += 1;
                                }
                            });
                        }
                    }
                    _ => {
                        for s in touched {
                            note(s, &mut |m| m.presence += 1);
                        }
                    }
                }
            }
            // a signature present in one scan's samples and not the other's (no edge needed)
            let pa: BTreeSet<&str> = a.samples.iter().map(|(_, s)| s.failure.as_str()).collect();
            let pb: BTreeSet<&str> = b.samples.iter().map(|(_, s)| s.failure.as_str()).collect();
            for s in pa.symmetric_difference(&pb) {
                note(s, &mut |m| m.presence += 1);
            }
        }
    }
    Summary { lines, sigs }
}

fn short(sig: &str) -> String {
    let n = sig.chars().count();
    if n > 110 {
        let head: String = sig.chars().take(107).collect();
        format!("{head}...")
    } else {
        sig.to_string()
    }
}

fn num(x: f64) -> String {
    let t = format!("{x:.3}");
    t.trim_end_matches('0').trim_end_matches('.').to_string()
}

impl Summary {
    /// The signatures in a fixed order: agreement first, then by name.
    fn order(&self) -> Vec<&String> {
        let mut v: Vec<&String> = self.sigs.keys().collect();
        v.sort_by_key(|s| (s.as_str() != AGREE, s.as_str()));
        v
    }

    /// The map and the dependence tables as Markdown.
    #[must_use]
    pub fn text(&self, case: &str) -> String {
        let mut o = String::new();
        let _ = writeln!(o, "# Failure edges of {case}\n");
        let axes: BTreeSet<&String> = self.lines.iter().map(|l| &l.axis).collect();
        let _ = writeln!(
            o,
            "{} scans over {} axis(es); {} signatures, {} edges.\n",
            self.lines.len(),
            axes.len(),
            self.sigs.len(),
            self.lines.iter().map(|l| l.edges.len()).sum::<usize>()
        );
        let ids: BTreeMap<&String, usize> = self
            .order()
            .into_iter()
            .enumerate()
            .map(|(i, s)| (s, i))
            .collect();
        let _ = writeln!(o, "## Signatures\n");
        for s in self.order() {
            let Some(i) = self.sigs.get(s) else { continue };
            let _ = writeln!(
                o,
                "- S{}: `{}`: in {} scans, {} regions, {} edges",
                ids.get(s).copied().unwrap_or(0),
                short(s),
                i.scans,
                i.regions,
                i.edges
            );
        }
        let base = self
            .lines
            .first()
            .map_or_else(Point::new, |l| l.point.clone());
        let _ = writeln!(o, "\n## Regions along each scan\n");
        for l in &self.lines {
            let rs: Vec<String> = regions(l)
                .iter()
                .map(|r| {
                    format!(
                        "{}..{} S{}",
                        num(r.from),
                        num(r.to),
                        ids.get(&r.sig).copied().unwrap_or(0)
                    )
                })
                .collect();
            let _ = writeln!(
                o,
                "- {} [{}]: {}",
                label(&l.point, &base, &l.axis),
                l.axis,
                rs.join(" | ")
            );
        }
        let _ = writeln!(o, "\n## Edges\n");
        for l in &self.lines {
            for e in &l.edges {
                let _ = writeln!(
                    o,
                    "- {} [{}]: S{} -> S{} between {} and {}",
                    label(&l.point, &base, &l.axis),
                    l.axis,
                    ids.get(&e.lo_sig).copied().unwrap_or(0),
                    ids.get(&e.hi_sig).copied().unwrap_or(0),
                    num(e.lo),
                    num(e.hi)
                );
            }
        }
        let _ = writeln!(o, "\n## Which parameters each failure's edges depend on\n");
        let _ = writeln!(
            o,
            "Per signature and context parameter, from every pair of scans differing in that parameter alone: `fixed` (edge at the same place), `moves` (shift, slope per unit of the parameter), `presence` (the edge or region exists in one scan and not the other).\n"
        );
        for s in self.order() {
            let Some(i) = self.sigs.get(s) else { continue };
            if !is_failure(s) {
                continue;
            }
            let _ = writeln!(o, "S{} `{}`", ids.get(s).copied().unwrap_or(0), short(s));
            if i.depends.is_empty() {
                let _ = writeln!(o, "  - no pair of scans differing in one parameter alone");
            }
            for (p, m) in &i.depends {
                let _ = writeln!(
                    o,
                    "  - {p}: {} (fixed {}, moved {}{}, presence {})",
                    m.word(),
                    m.fixed,
                    m.moved,
                    if m.moved > 0 {
                        format!(", up to {} at {}/unit", num(m.shift), num(m.slope))
                    } else {
                        String::new()
                    },
                    m.presence
                );
            }
        }
        o
    }

    /// The map as SVG: one row per scan, colour by signature, edges ticked.
    #[must_use]
    pub fn svg(&self) -> String {
        const PALETTE: [&str; 10] = [
            "#c9a227", "#d1495b", "#00798c", "#8e5572", "#edae49", "#30638e", "#6b4226", "#b5179e",
            "#3a86ff", "#ff7b00",
        ];
        let order = self.order();
        let colour = |s: &str| -> &'static str {
            if s == AGREE {
                return "#6aa84f";
            }
            if s.starts_with("domain:") {
                return "#bdbdbd";
            }
            let i = order.iter().position(|o| o.as_str() == s).unwrap_or(0);
            PALETTE.get(i % PALETTE.len()).copied().unwrap_or("#000")
        };
        let base = self
            .lines
            .first()
            .map_or_else(Point::new, |l| l.point.clone());
        let (left, width, row) = (250.0_f64, 900.0_f64, 16.0_f64);
        let legend = order.len() as f64 * 15.0 + 20.0;
        let h = 50.0 + self.lines.len() as f64 * row + legend;
        let mut o = String::new();
        let _ = writeln!(
            o,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{}\" height=\"{h}\" font-family=\"monospace\" font-size=\"11\">",
            left + width + 20.0
        );
        let _ = writeln!(o, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>");
        let mut y = 30.0;
        for l in &self.lines {
            let (lo, hi) = (
                l.samples.first().map_or(0.0, |s| s.0),
                l.samples.last().map_or(1.0, |s| s.0),
            );
            let sx = |x: f64| left + (x - lo) / (hi - lo).max(f64::MIN_POSITIVE) * width;
            let _ = writeln!(
                o,
                "<text x=\"4\" y=\"{}\">{} [{}]</text>",
                y + 11.0,
                esc(&label(&l.point, &base, &l.axis)),
                esc(&l.axis)
            );
            for r in regions(l) {
                let _ = writeln!(
                    o,
                    "<rect x=\"{:.1}\" y=\"{y}\" width=\"{:.1}\" height=\"{}\" fill=\"{}\"><title>{}</title></rect>",
                    sx(r.from),
                    (sx(r.to) - sx(r.from)).max(1.0),
                    row - 3.0,
                    colour(&r.sig),
                    esc(&format!("{}..{} {}", num(r.from), num(r.to), r.sig))
                );
            }
            for e in &l.edges {
                let _ = writeln!(
                    o,
                    "<line x1=\"{x:.1}\" x2=\"{x:.1}\" y1=\"{y}\" y2=\"{}\" stroke=\"black\" stroke-width=\"1\"/>",
                    y + row - 3.0,
                    x = sx(mid(e))
                );
            }
            y += row;
        }
        let axis = self.lines.first().map_or("", |l| l.axis.as_str());
        if let Some(l) = self.lines.first() {
            let (lo, hi) = (
                l.samples.first().map_or(0.0, |s| s.0),
                l.samples.last().map_or(0.0, |s| s.0),
            );
            let _ = writeln!(
                o,
                "<text x=\"{left}\" y=\"16\">{} from {} to {}</text>",
                esc(axis),
                num(lo),
                num(hi)
            );
        }
        y += 14.0;
        for (i, s) in order.iter().enumerate() {
            let _ = writeln!(
                o,
                "<rect x=\"4\" y=\"{}\" width=\"11\" height=\"11\" fill=\"{}\"/><text x=\"20\" y=\"{}\">S{i} {}</text>",
                y - 10.0,
                colour(s),
                y,
                esc(&short(s))
            );
            y += 15.0;
        }
        let _ = writeln!(o, "</svg>");
        o
    }

    /// The proposals for the triage inbox: one per failure signature, each with the two
    /// points either side of up to two edges (the first, and the one farthest from it
    /// over the contexts) and the interior of the widest region.
    #[must_use]
    pub fn proposals(&self, case: &str, run: &str, mode: &str, pin: &str) -> Vec<Json> {
        let mut out = Vec::new();
        for (sig, info) in &self.sigs {
            if !is_failure(sig) {
                continue;
            }
            let mut mine: Vec<(&Line, &Edge)> = self
                .lines
                .iter()
                .flat_map(|l| l.edges.iter().map(move |e| (l, e)))
                .filter(|(_, e)| &e.lo_sig == sig || &e.hi_sig == sig)
                .collect();
            mine.sort_by(|a, b| {
                (a.0.ctx, a.1.lo)
                    .partial_cmp(&(b.0.ctx, b.1.lo))
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            let mut chosen: Vec<(&Line, &Edge)> = Vec::new();
            if let Some(f) = mine.first() {
                chosen.push(*f);
                // the edge of the same transition farthest from the first
                if let Some(far) = mine
                    .iter()
                    .filter(|(_, e)| {
                        (e.lo_sig.as_str(), e.hi_sig.as_str())
                            == (f.1.lo_sig.as_str(), f.1.hi_sig.as_str())
                    })
                    .max_by(|a, b| {
                        (mid(a.1) - mid(f.1))
                            .abs()
                            .total_cmp(&(mid(b.1) - mid(f.1)).abs())
                    })
                    .filter(|far| (mid(far.1) - mid(f.1)).abs() > far.1.hi - far.1.lo)
                {
                    chosen.push(*far);
                }
            }
            let mut points: Vec<Json> = Vec::new();
            for (l, e) in &chosen {
                for (role, x, s) in [
                    ("edge_lo", e.lo, &e.lo_sample),
                    ("edge_hi", e.hi, &e.hi_sample),
                ] {
                    points.push(format::point(role, l, x, s));
                }
            }
            // the interior of the widest region of this signature
            let widest = self
                .lines
                .iter()
                .flat_map(|l| regions(l).into_iter().map(move |r| (l, r)))
                .filter(|(_, r)| &r.sig == sig)
                .max_by(|a, b| (a.1.to - a.1.from).total_cmp(&(b.1.to - b.1.from)));
            if let Some((l, r)) = widest {
                let target = r.from + (r.to - r.from) / 2.0;
                if let Some((x, s)) = l
                    .samples
                    .iter()
                    .filter(|(_, s)| &s.failure == sig)
                    .min_by(|a, b| (a.0 - target).abs().total_cmp(&(b.0 - target).abs()))
                {
                    points.push(format::point("interior", l, *x, s));
                }
            }
            out.push(format::proposal(&format::Proposal {
                case,
                run,
                mode,
                pin,
                signature: sig,
                fine: &info.fine,
                scans: info.scans,
                regions: info.regions,
                edges: info.edges,
                depends: &info.depends,
                points,
            }));
        }
        out
    }
}

/// A short stable hash of a signature, for a report's id (FNV-1a, 64 bits, 10 hex digits).
#[must_use]
pub fn fnv(s: &str) -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    format!("{:010x}", h >> 24)
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}
