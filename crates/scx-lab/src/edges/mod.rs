// Written for solidcorex. Apache-2.0.
//! Failure-edge sweeps (PF5897): for a case, a coarse grid along chosen parameters (the scan
//! axes), then bisection between neighbouring points whose outcome signatures differ
//! ([`signature`]) until each edge is located to a set resolution, the two points just either
//! side of it kept. The other parameters are held at the points of a design (the contexts:
//! one at a time from the defaults, a full grid, or a stratified random sample), so the same
//! edge is found in each context and a later report ([`report`]) can say which parameters
//! its position depends on.
//!
//! This module is the pure part: it does no file access and no kernel work. A caller gives it
//! an [`Evaluator`] (the lab's `scx-lab-pin` binary builds a point on both kernels and reads
//! its [`signature`]; a test gives a closed-form map) and a cache of what was already
//! evaluated, which makes a run resumable: every evaluation is looked up by the point's
//! full key first, and a new one is handed to the caller's sink as it is made.

pub mod format;
pub mod report;
pub mod signature;

use std::collections::{BTreeMap, HashMap};

use crate::case::{Param, Point, Range, Value};
use crate::json::Json;
use crate::sweep::key;

pub use signature::Signature;

/// What an evaluation of one point gave.
#[derive(Debug, Clone, PartialEq)]
pub struct Sample {
    /// The failure-grain signature (edges are located on it).
    pub failure: String,
    /// The fine-grain signature.
    pub fine: String,
    /// A few numbers for the record (volumes, work, outcomes), as the evaluator chooses.
    pub note: Json,
}

impl Sample {
    /// The sample of a signature, with `note`.
    #[must_use]
    pub fn new(s: Signature, note: Json) -> Self {
        Self {
            failure: s.failure,
            fine: s.fine,
            note,
        }
    }

    /// As one JSON object, keyed by the point (the cache's line).
    #[must_use]
    pub fn json(&self, key: &str) -> Json {
        Json::obj()
            .with("key", key)
            .with("failure", self.failure.as_str())
            .with("fine", self.fine.as_str())
            .with("note", self.note.clone())
    }

    /// The sample a cache line holds, with its key.
    #[must_use]
    pub fn from_json(j: &Json) -> Option<(String, Self)> {
        Some((
            j.get("key")?.text()?.to_string(),
            Self {
                failure: j.get("failure")?.text()?.to_string(),
                fine: j.get("fine")?.text()?.to_string(),
                note: j.get("note").cloned().unwrap_or(Json::Null),
            },
        ))
    }
}

/// Builds a point and says what stands out about it.
pub trait Evaluator {
    /// The sample at `point` (every parameter's value given).
    ///
    /// # Errors
    ///
    /// A message when the evaluation itself could not run; it becomes the point's signature
    /// (`eval_error:...`), so a crashing point is an edge like any other.
    fn eval(&mut self, point: &Point) -> Result<Sample, String>;
}

/// A scan axis: a numeric parameter, its range and how finely its edges are located.
#[derive(Debug, Clone, PartialEq)]
pub struct Axis {
    /// The parameter.
    pub name: String,
    /// The first coarse value.
    pub lo: f64,
    /// The last coarse value.
    pub hi: f64,
    /// The number of coarse values (at least 2).
    pub n: usize,
    /// An edge is located to an interval no wider than this.
    pub res: f64,
}

impl Axis {
    /// The coarse values.
    #[must_use]
    pub fn coarse(&self) -> Vec<f64> {
        let steps = (self.n - 1) as f64;
        (0..self.n)
            .map(|i| {
                if i + 1 == self.n {
                    self.hi
                } else {
                    self.lo + (self.hi - self.lo) * (i as f64) / steps
                }
            })
            .collect()
    }

    /// Reads `NAME=LO:HI:N` or `NAME=LO:HI:N:RES`; without `RES`, the resolution is a 64th of
    /// the coarse step.
    ///
    /// # Errors
    ///
    /// What is wrong with the text.
    pub fn parse(text: &str) -> Result<Self, String> {
        let (name, rest) = text.split_once('=').ok_or("--scan: NAME=LO:HI:N[:RES]")?;
        let parts: Vec<Option<f64>> = rest
            .split(':')
            .map(|s| s.parse::<f64>().ok().filter(|x| x.is_finite()))
            .collect();
        let bad = || {
            format!(
                "--scan {name}: NAME=LO:HI:N[:RES], numbers, LO < HI, N a whole number from 2 to 10000"
            )
        };
        let (Some(Some(lo)), Some(Some(hi)), Some(Some(n))) =
            (parts.first(), parts.get(1), parts.get(2))
        else {
            return Err(bad());
        };
        if parts.len() > 4 || hi <= lo || *n < 2.0 || *n > 10_000.0 || n.fract() != 0.0 {
            return Err(bad());
        }
        let res = match parts.get(3) {
            Some(Some(r)) if *r > 0.0 => *r,
            Some(_) => return Err(bad()),
            None => (hi - lo) / (n - 1.0) / 64.0,
        };
        Ok(Self {
            name: name.to_string(),
            lo: *lo,
            hi: *hi,
            n: *n as usize,
            res,
        })
    }
}

/// How the contexts are chosen from the context parameters' values.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Design {
    /// The defaults, then each context parameter alone at each of its other values.
    OneAtATime,
    /// Every combination of the listed values.
    Grid,
    /// `count` contexts, each context parameter stratified over its values or range, from a
    /// generator seeded with `seed` (the same seed, the same contexts, on any machine).
    Sample {
        /// How many contexts.
        count: usize,
        /// The generator's seed.
        seed: u64,
    },
}

/// A context parameter: the values it takes (or a range, for [`Design::Sample`]).
#[derive(Debug, Clone, PartialEq)]
pub enum Ctx {
    /// Listed values.
    List(Vec<Value>),
    /// A numeric range.
    Range(f64, f64),
}

/// Reads `NAME=V1,V2,..` (numbers or option names) or `NAME=LO:HI`.
///
/// # Errors
///
/// What is wrong with the text.
pub fn parse_ctx(text: &str) -> Result<(String, Ctx), String> {
    let (name, rest) = text
        .split_once('=')
        .ok_or("--ctx: NAME=V1,V2 or NAME=LO:HI")?;
    if let Some((a, b)) = rest.split_once(':') {
        let (a, b) = (a.parse::<f64>(), b.parse::<f64>());
        return match (a, b) {
            (Ok(a), Ok(b)) if a < b => Ok((name.to_string(), Ctx::Range(a, b))),
            _ => Err(format!("--ctx {name}: LO:HI with LO < HI")),
        };
    }
    let values: Vec<Value> = rest
        .split(',')
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse::<f64>()
                .map_or_else(|_| Value::Text(s.to_string()), Value::Num)
        })
        .collect();
    if values.is_empty() {
        return Err(format!("--ctx {name}: no values"));
    }
    Ok((name.to_string(), Ctx::List(values)))
}

/// A small deterministic generator (`SplitMix64`), the same on every machine.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// In `[0, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// The contexts of `design`: partial points over the context parameters, the first being the
/// defaults (empty), none repeating.
///
/// # Errors
///
/// A [`Design::Sample`] parameter that lists no number where it needs a range, or a count of 0.
pub fn contexts(
    defaults: &Point,
    ctx: &[(String, Ctx)],
    design: &Design,
) -> Result<Vec<Point>, String> {
    let mut out: Vec<Point> = vec![Point::new()];
    match design {
        Design::OneAtATime => {
            for (name, c) in ctx {
                let Ctx::List(vs) = c else {
                    return Err(format!(
                        "--ctx {name}: a range needs --design sample:N:SEED"
                    ));
                };
                for v in vs {
                    if defaults.get(name) != Some(v) {
                        out.push(Point::from([(name.clone(), v.clone())]));
                    }
                }
            }
        }
        Design::Grid => {
            for (name, c) in ctx {
                let Ctx::List(vs) = c else {
                    return Err(format!(
                        "--ctx {name}: a range needs --design sample:N:SEED"
                    ));
                };
                out = out
                    .iter()
                    .flat_map(|p| {
                        vs.iter().map(move |v| {
                            let mut q = p.clone();
                            q.insert(name.clone(), v.clone());
                            q
                        })
                    })
                    .collect();
            }
        }
        Design::Sample { count, seed } => {
            if *count == 0 {
                return Err("--design sample: a count above 0".to_string());
            }
            let mut rng = Rng(*seed);
            let mut cols: Vec<(&String, Vec<Value>)> = Vec::new();
            for (name, c) in ctx {
                // stratified: one value per stratum, the strata shuffled
                let mut col: Vec<Value> = (0..*count)
                    .map(|i| match c {
                        Ctx::Range(a, b) => {
                            Value::Num(a + (b - a) * (i as f64 + rng.unit()) / *count as f64)
                        }
                        Ctx::List(vs) => vs
                            .get(i * vs.len() / count)
                            .cloned()
                            .unwrap_or(Value::Num(0.0)),
                    })
                    .collect();
                for i in (1..col.len()).rev() {
                    let j = (rng.next() % (i as u64 + 1)) as usize;
                    col.swap(i, j);
                }
                cols.push((name, col));
            }
            out = (0..*count)
                .map(|i| {
                    cols.iter()
                        .filter_map(|(n, col)| Some(((*n).clone(), col.get(i)?.clone())))
                        .collect()
                })
                .collect();
        }
    }
    let mut seen = Vec::new();
    out.retain(|p| {
        let k = key(p);
        let new = !seen.contains(&k);
        seen.push(k);
        new
    });
    Ok(out)
}

/// What a run is asked: the scan axes and the contexts they are scanned in.
#[derive(Debug, Clone)]
pub struct Spec {
    /// The case's parameters at their defaults.
    pub defaults: Point,
    /// The scan axes.
    pub axes: Vec<Axis>,
    /// The contexts (partial points over the other parameters).
    pub contexts: Vec<Point>,
}

/// The values of `point` outside the axes' own parameters must be parameters the case has,
/// and each axis a numeric parameter whose range holds its values.
///
/// # Errors
///
/// What is wrong with the spec.
pub fn check_spec(spec: &Spec, params: &[Param]) -> Result<(), String> {
    let find = |n: &str| params.iter().find(|p| p.name == n);
    for a in &spec.axes {
        let Some(p) = find(&a.name) else {
            return Err(format!("no parameter {} to scan", a.name));
        };
        match &p.range {
            Range::Number { whole: true, .. } => {
                return Err(format!(
                    "scan {}: whole numbers only, nothing between them to scan",
                    a.name
                ));
            }
            Range::Number { min, max, .. } if *min <= a.lo && a.hi <= *max => {}
            Range::Number { min, max, .. } => {
                return Err(format!(
                    "scan {}: {}..{} lies outside the parameter's range {min}..{max}",
                    a.name, a.lo, a.hi
                ));
            }
            Range::Choice(_) => return Err(format!("scan {}: a choice, not a number", a.name)),
        }
    }
    for c in &spec.contexts {
        for (k, v) in c {
            let Some(p) = find(k) else {
                return Err(format!("no parameter {k} in a context"));
            };
            if spec.axes.iter().any(|a| &a.name == k) {
                return Err(format!("{k} is both scanned and a context parameter"));
            }
            if !p.admits(v) {
                return Err(format!(
                    "context {k}={}: not a value the parameter takes",
                    v.text()
                ));
            }
        }
    }
    Ok(())
}

/// One located edge: the two points just either side along the axis.
#[derive(Debug, Clone, PartialEq)]
pub struct Edge {
    /// The lower value (its signature is `lo_sig`).
    pub lo: f64,
    /// The higher value.
    pub hi: f64,
    /// The failure signature at `lo`.
    pub lo_sig: String,
    /// The failure signature at `hi`.
    pub hi_sig: String,
    /// The sample at `lo`.
    pub lo_sample: Sample,
    /// The sample at `hi`.
    pub hi_sample: Sample,
}

/// One scan: an axis in one context, every point evaluated along it and its edges.
#[derive(Debug, Clone, PartialEq)]
pub struct Line {
    /// The context's index in the spec.
    pub ctx: usize,
    /// The axis' parameter.
    pub axis: String,
    /// The point at the axis' first value: every parameter's value, the axis' own included.
    pub point: Point,
    /// Every value evaluated, ascending, with its sample.
    pub samples: Vec<(f64, Sample)>,
    /// The edges, ascending.
    pub edges: Vec<Edge>,
}

/// What was evaluated before, by point key; a run reads it and the caller keeps it.
pub type Cache = HashMap<String, Sample>;

/// Runs one scan: the coarse values, then bisection wherever neighbours' failure signatures
/// differ, until the interval is no wider than the axis' resolution.
///
/// `sink` is called with each sample evaluated now (not those found in `cache`), so a caller
/// can append it to a file before the next point starts. `stop` is polled before each
/// evaluation; once it says stop, the scan ends early (`None`): nothing partial is returned,
/// and what was evaluated is already in the cache for the next run.
pub fn scan(
    ev: &mut dyn Evaluator,
    cache: &mut Cache,
    sink: &mut dyn FnMut(&str, &Sample),
    stop: &dyn Fn() -> bool,
    spec: &Spec,
    ctx: usize,
    axis: &Axis,
) -> Option<Line> {
    let mut base = spec.defaults.clone();
    if let Some(c) = spec.contexts.get(ctx) {
        base.extend(c.iter().map(|(k, v)| (k.clone(), v.clone())));
    }
    let mut at = |x: f64, cache: &mut Cache| -> Option<Sample> {
        if stop() {
            return None;
        }
        let mut p = base.clone();
        p.insert(axis.name.clone(), Value::Num(x));
        let k = key(&p);
        if let Some(s) = cache.get(&k) {
            return Some(s.clone());
        }
        let s = ev.eval(&p).unwrap_or_else(|m| {
            Sample::new(signature::eval_error(&m), Json::obj().with("error", m))
        });
        sink(&k, &s);
        cache.insert(k, s.clone());
        Some(s)
    };
    let mut samples: Vec<(f64, Sample)> = Vec::new();
    for x in axis.coarse() {
        samples.push((x, at(x, cache)?));
    }
    let mut edges = Vec::new();
    // pairs to look at, refined depth first so the cache fills in order
    let mut work: Vec<((f64, Sample), (f64, Sample))> = samples
        .windows(2)
        .rev()
        .filter_map(|w| Some((w.first()?.clone(), w.get(1)?.clone())))
        .collect();
    while let Some((a, b)) = work.pop() {
        if a.1.failure == b.1.failure {
            continue;
        }
        if b.0 - a.0 <= axis.res {
            edges.push(Edge {
                lo: a.0,
                hi: b.0,
                lo_sig: a.1.failure.clone(),
                hi_sig: b.1.failure.clone(),
                lo_sample: a.1,
                hi_sample: b.1,
            });
            continue;
        }
        let mid = a.0 + (b.0 - a.0) / 2.0;
        let m = (mid, at(mid, cache)?);
        samples.push(m.clone());
        work.push((m.clone(), b));
        work.push((a, m));
    }
    samples.sort_by(|x, y| x.0.total_cmp(&y.0));
    edges.sort_by(|x, y| x.lo.total_cmp(&y.lo));
    let mut point = base;
    point.insert(axis.name.clone(), Value::Num(axis.lo));
    Some(Line {
        ctx,
        axis: axis.name.clone(),
        point,
        samples,
        edges,
    })
}

/// Every scan of the spec this shard owns (scan `i` of the contexts-by-axes list, taken when
/// `i % of == shard`), in order, each handed to `done` as it finishes. Stops early when `stop`
/// says so. Returns how many scans finished.
pub fn run(
    ev: &mut dyn Evaluator,
    cache: &mut Cache,
    sink: &mut dyn FnMut(&str, &Sample),
    stop: &dyn Fn() -> bool,
    spec: &Spec,
    shard: (usize, usize),
    done: &mut dyn FnMut(&Line),
) -> usize {
    let mut finished = 0;
    let mut i = 0;
    for ctx in 0..spec.contexts.len() {
        for axis in &spec.axes {
            let mine = i % shard.1.max(1) == shard.0;
            i += 1;
            if !mine {
                continue;
            }
            match scan(ev, cache, sink, stop, spec, ctx, axis) {
                Some(l) => {
                    done(&l);
                    finished += 1;
                }
                None => return finished,
            }
        }
    }
    finished
}

impl Line {
    /// As one JSON object.
    #[must_use]
    pub fn json(&self) -> Json {
        let pt = |p: &Point| {
            Json::Obj(
                p.iter()
                    .map(|(k, v)| {
                        let j = match v {
                            Value::Num(x) => Json::Num(*x),
                            Value::Text(s) => Json::Str(s.clone()),
                        };
                        (k.clone(), j)
                    })
                    .collect::<BTreeMap<_, _>>(),
            )
        };
        let sample = |x: f64, s: &Sample| {
            Json::obj()
                .with("x", x)
                .with("failure", s.failure.as_str())
                .with("fine", s.fine.as_str())
                .with("note", s.note.clone())
        };
        Json::obj()
            .with("ctx", self.ctx)
            .with("axis", self.axis.as_str())
            .with("point", pt(&self.point))
            .with(
                "samples",
                self.samples
                    .iter()
                    .map(|(x, s)| sample(*x, s))
                    .collect::<Vec<_>>(),
            )
            .with(
                "edges",
                self.edges
                    .iter()
                    .map(|e| {
                        Json::obj()
                            .with("lo", sample(e.lo, &e.lo_sample))
                            .with("hi", sample(e.hi, &e.hi_sample))
                    })
                    .collect::<Vec<_>>(),
            )
    }

    /// The scan a line of [`Line::json`] holds.
    #[must_use]
    pub fn from_json(j: &Json) -> Option<Self> {
        fn sample(j: &Json) -> Option<(f64, Sample)> {
            Some((
                j.get("x")?.num()?,
                Sample {
                    failure: j.get("failure")?.text()?.to_string(),
                    fine: j.get("fine")?.text()?.to_string(),
                    note: j.get("note").cloned().unwrap_or(Json::Null),
                },
            ))
        }
        let Json::Obj(point) = j.get("point")? else {
            return None;
        };
        let point = point
            .iter()
            .map(|(k, v)| {
                let v = match v {
                    Json::Str(s) => Value::Text(s.clone()),
                    other => Value::Num(other.num()?),
                };
                Some((k.clone(), v))
            })
            .collect::<Option<Point>>()?;
        let samples = j
            .get("samples")?
            .items()
            .iter()
            .map(sample)
            .collect::<Option<Vec<_>>>()?;
        let edges = j
            .get("edges")?
            .items()
            .iter()
            .map(|e| {
                let (lo, lo_sample) = sample(e.get("lo")?)?;
                let (hi, hi_sample) = sample(e.get("hi")?)?;
                Some(Edge {
                    lo,
                    hi,
                    lo_sig: lo_sample.failure.clone(),
                    hi_sig: hi_sample.failure.clone(),
                    lo_sample,
                    hi_sample,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Self {
            ctx: j.get("ctx")?.count()?,
            axis: j.get("axis")?.text()?.to_string(),
            point,
            samples,
            edges,
        })
    }
}
