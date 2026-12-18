// Written for solidcorex. Apache-2.0.
//! The form-twin pass (row PF4726): a corpus call rerun on the NURBS twins of its input
//! bodies ([`scx_bodyq::nurbs_twin`]: every analytic and procedural face rewritten as its
//! exact NURBS image, in the same uv), judged against the call on the bodies as recorded.
//!
//! A twin is the same point set, so the operation should give the same result. Each call
//! the base run builds lands one line in its corpus's count file, `key outcome detail`:
//!
//! - `held`: the twin's result builds, checks as the base's does (Full check, and the
//!   contract for a solid), and its volume and area agree with the base's within the bands
//!   of the two bodies' recorded accuracy ([`relations::agree`], no slack);
//! - `held faces <a>-><b>` (or `edges`): the same, with another face or edge count; a count
//!   change is recorded, never failed;
//! - `differs <what>`: built and valid, but the volume or area is off the base's;
//! - `invalid <finding>`: the twin's result fails the Full check or the contract where the
//!   base's passes;
//! - `refuses <cause>`: the twin's call refuses (or fails, or panics) where the base builds;
//! - `unmade <cause>`: no twin of an input could be made.
//!
//! Calls the base run does not build are not lines: nothing to compare. The test fails when
//! a call lands at a lower rank than its count line records (`held` 4, `differs` 2,
//! `invalid` 1, `refuses` and `unmade` 0); a call with no line yet is taken as `held`, so a new
//! failure fails. `SCX_BLESS_FORM_TWIN=1` rewrites the files (a whole pass only). Each pass
//! reruns every built call twice over (base and twin), so CI runs them in an opt-in job of
//! their own (`form-twin`, on branches with `form-twin` in the name), each in parts
//! (`SCX_FORM_TWIN_SHARD=i/n`). A call past [`CALL_LIMIT`] of wall time is stopped and lands
//! `stopped` (rank 0), so one call that will not end cannot hold a pass.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch};
use scx_num::budget::Stop;
use scx_testkit::relations;

/// The bless switch of every form-twin count file.
pub const BLESS: &str = "SCX_BLESS_FORM_TWIN";

/// The NURBS twins of `bodies`, in order, and the face counts rewritten and kept, or why
/// one could not be made.
///
/// # Errors
///
/// The first twin's refusal, as text.
pub fn twins(bodies: &[Brep]) -> Result<(Vec<Brep>, usize, usize), String> {
    let mut out = Vec::with_capacity(bodies.len());
    let (mut rewritten, mut kept) = (0, 0);
    for b in bodies {
        let t = scx_bodyq::nurbs_twin(b, &[]).map_err(|e| e.to_string())?;
        rewritten += t.rewritten.len();
        kept += t
            .kept
            .iter()
            .filter(|(_, k)| *k != scx_bodyq::Kept::Nurbs)
            .count();
        out.push(t.body);
    }
    Ok((out, rewritten, kept))
}

/// Whether `body` passes the Full check under Prove with no finding and nothing undecided,
/// and, with a solid region, the contract.
///
/// # Errors
///
/// The first finding, as text.
pub fn full(body: &Brep, stop: &Stop) -> Result<(), String> {
    if body.faces().next().is_none() {
        return Ok(());
    }
    let doc = scx_brep::Document::with_resolution(body.resolution());
    let settings = crate::proofs::settings(u64::MAX).with_proofs(Proofs::Prove);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let f = scx_check::check(body, &mut cx, scx_check::Scope::Full)
        .map_err(|e| format!("check {e:?}"))?;
    if let Some(x) = f.list.first() {
        return Err(format!("{} findings, first {x:?}", f.list.len()));
    }
    if let Some(x) = f.undecided.first() {
        return Err(format!("{} undecided, first {x:?}", f.undecided.len()));
    }
    if body.regions().any(scx_brep::Region::is_solid) {
        scx_check::contract(body, &mut cx, scx_check::Contacts::Radial)
            .map_err(|e| format!("contract {e:?}"))?;
    }
    Ok(())
}

/// One call's line: its outcome and detail, and its rank.
#[derive(Debug, Clone)]
pub struct Line {
    /// `outcome detail`.
    pub text: String,
    /// Higher is better (module docs).
    pub rank: u8,
}

fn line(rank: u8, text: String) -> Line {
    Line {
        text: one_line(&text),
        rank,
    }
}

/// `s` on one line, cut to a readable length.
fn one_line(s: &str) -> String {
    let s: String = s.split_whitespace().collect::<Vec<_>>().join(" ");
    if s.chars().count() > 200 {
        s.chars().take(200).collect::<String>() + "..."
    } else {
        s
    }
}

/// `f`, or its panic as an `Err`.
pub fn guarded<T>(f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    catch_unwind(AssertUnwindSafe(f)).unwrap_or_else(|p| {
        Err(format!(
            "panicked: {}",
            p.downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default()
        ))
    })
}

/// The line of the call `key` on `inputs`, with `run` the call on any inputs under a stop
/// flag (module docs): the base run on `inputs`, then the run on their twins. `None` where
/// the base does not build. Both runs and their checks share one flag, which `watch` sets
/// when the call outlives its limit; such a call lands `stopped`.
#[allow(clippy::disallowed_types)] // the wall clock only stops a call that will not end (`stopped`, never a result) and times the log line
pub fn judge(
    key: &str,
    inputs: &[Brep],
    run: impl Fn(&[Brep], &Stop) -> Result<Brep, String>,
    watch: &Watch,
) -> Option<Line> {
    let stop = watch.start(key);
    let started = Instant::now();
    let l = judge_under(inputs, &run, &stop);
    watch.end(&stop);
    let l = if stop.is_set() {
        Some(line(
            0,
            format!("stopped after {} s (wall limit)", watch.limit.as_secs()),
        ))
    } else {
        l
    };
    if let Some(l) = &l {
        eprintln!(
            "form twin {key} {} [{} ms]",
            l.text,
            started.elapsed().as_millis()
        );
    }
    l
}

fn judge_under(
    inputs: &[Brep],
    run: &impl Fn(&[Brep], &Stop) -> Result<Brep, String>,
    stop: &Stop,
) -> Option<Line> {
    let base = guarded(|| run(inputs, stop)).ok()?;
    let (twin_inputs, rewritten, kept) = match guarded(|| twins(inputs)) {
        Ok(t) => t,
        Err(e) => return Some(line(0, format!("unmade {e}"))),
    };
    if rewritten == 0 {
        return Some(line(
            4,
            format!("held nothing to rewrite (kept {kept} faces)"),
        ));
    }
    let twin = match guarded(|| run(&twin_inputs, stop)) {
        Ok(b) => b,
        Err(e) => return Some(line(0, format!("refuses {e}"))),
    };
    let base_full = guarded(|| full(&base, stop));
    let twin_full = guarded(|| full(&twin, stop));
    if let (Ok(()), Err(e)) = (&base_full, &twin_full) {
        return Some(line(1, format!("invalid {e}")));
    }
    let counts = |b: &Brep| (b.faces().len(), b.edges().len());
    let ((fa, ea), (fb, eb)) = (counts(&base), counts(&twin));
    let mut note = String::new();
    if fa != fb {
        write!(note, " faces {fa}->{fb}").ok();
    }
    if ea != eb {
        write!(note, " edges {ea}->{eb}").ok();
    }
    if kept > 0 {
        write!(note, " (kept {kept} faces)").ok();
    }
    if base_full.is_err() {
        note.push_str(" (base not Full-clean)");
    }
    let measured = guarded(|| Ok((relations::measure(&base)?, relations::measure(&twin)?)));
    match measured {
        Ok((ma, mb)) => match relations::agree(&ma, &mb, 0.0, false) {
            Ok(()) => Some(line(4, format!("held{note}"))),
            Err(e) => Some(line(2, format!("differs {e}{note}"))),
        },
        // base not Full-clean, so its measure refused too: the counts are all there is
        Err(e) if base_full.is_err() => Some(line(4, format!("held unmeasured {e}{note}"))),
        Err(e) => Some(line(2, format!("differs unmeasured {e}{note}"))),
    }
}

/// The calls in flight and their stop flags: [`Watch::run`] sets the flag of a call that
/// outlives the limit, so one call that will not end cannot hold a whole pass (it lands
/// `stopped`, a wall-clock outcome to be fixed or listed, never a result).
#[allow(clippy::disallowed_types)] // the wall clock only stops a call that will not end (`stopped`, never a result) and times the log line
pub struct Watch {
    limit: Duration,
    live: Mutex<Vec<(String, Instant, Arc<Stop>)>>,
    done: AtomicBool,
}

#[allow(clippy::disallowed_types)] // the wall clock only stops a call that will not end (`stopped`, never a result) and times the log line
impl Watch {
    /// A watch over calls of at most `limit` each.
    #[must_use]
    pub fn new(limit: Duration) -> Self {
        Self {
            limit,
            live: Mutex::new(Vec::new()),
            done: AtomicBool::new(false),
        }
    }

    /// The flag of a call starting now.
    pub fn start(&self, key: &str) -> Arc<Stop> {
        let stop = Arc::new(Stop::new());
        self.live
            .lock()
            .unwrap()
            .push((key.to_owned(), Instant::now(), Arc::clone(&stop)));
        stop
    }

    /// The call of `stop` has ended.
    pub fn end(&self, stop: &Arc<Stop>) {
        self.live
            .lock()
            .unwrap()
            .retain(|(_, _, s)| !Arc::ptr_eq(s, stop));
    }

    /// Sets the flag of every call past the limit, once a second, until [`Watch::finish`].
    pub fn run(&self) {
        while !self.done.load(Ordering::Relaxed) {
            std::thread::sleep(Duration::from_secs(1));
            for (k, t, s) in self.live.lock().unwrap().iter() {
                if !s.is_set() && t.elapsed() > self.limit {
                    eprintln!(
                        "form twin {k}: past {} s, stopping it",
                        self.limit.as_secs()
                    );
                    s.set();
                }
            }
        }
    }

    /// Ends [`Watch::run`].
    pub fn finish(&self) {
        self.done.store(true, Ordering::Relaxed);
    }
}

/// This run's shard `(i, n)` of a pass, from `SCX_FORM_TWIN_SHARD=i/n` (CI runs each pass in
/// parts); `(0, 1)`, the whole pass, when unset.
///
/// # Panics
///
/// On a value that is not `i/n` with `i < n`.
#[must_use]
pub fn shard() -> (usize, usize) {
    let Ok(v) = std::env::var("SCX_FORM_TWIN_SHARD") else {
        return (0, 1);
    };
    let parsed: Option<(usize, usize)> = v
        .split_once('/')
        .and_then(|(i, n)| Some((i.parse().ok()?, n.parse().ok()?)));
    assert!(
        matches!(parsed, Some((i, n)) if i < n),
        "SCX_FORM_TWIN_SHARD {v}: not i/n with i < n"
    );
    let (i, n) = parsed.unwrap_or((0, 1));
    (i, n)
}

/// The items of `keyed` in this run's [`shard`]: every n-th, from the i-th, in key order;
/// only the keys `SCX_FORM_TWIN_KEYS` lists (comma-separated) where it is set, to read one
/// call's line alone.
pub fn in_shard<T>(mut keyed: Vec<(String, T)>) -> Vec<(String, T)> {
    let (i, n) = shard();
    let only = std::env::var("SCX_FORM_TWIN_KEYS").ok();
    let only: Option<Vec<&str>> = only.as_deref().map(|v| v.split(',').collect());
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    keyed
        .into_iter()
        .enumerate()
        .filter(|(j, _)| j % n == i)
        .map(|(_, x)| x)
        .filter(|(k, _)| only.as_ref().is_none_or(|o| o.contains(&k.as_str())))
        .collect()
}

/// The wall limit of one call (base and twin, with their checks) in a pass.
pub const CALL_LIMIT: Duration = Duration::from_secs(300);

/// Runs `one` on every item of `items` on all cores, with a [`Watch`] of [`CALL_LIMIT`];
/// the lines, by key.
pub fn pass<T: Sync>(
    items: &[(String, T)],
    one: impl Fn(&str, &T, &Watch) -> Option<Line> + Sync,
) -> BTreeMap<String, Line> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let rows: Mutex<BTreeMap<String, Line>> = Mutex::new(BTreeMap::new());
    let watch = Watch::new(CALL_LIMIT);
    let workers = std::thread::available_parallelism().map_or(4, std::num::NonZero::get);
    std::thread::scope(|s| {
        let w = s.spawn(|| watch.run());
        let mut ws = Vec::new();
        for _ in 0..workers {
            ws.push(
                std::thread::Builder::new()
                    .stack_size(256 << 20)
                    .spawn_scoped(s, || {
                        while let Some((key, item)) =
                            items.get(next.fetch_add(1, Ordering::Relaxed))
                        {
                            if let Some(l) = one(key, item, &watch) {
                                rows.lock().unwrap().insert(key.clone(), l);
                            }
                        }
                    })
                    .unwrap(),
            );
        }
        for h in ws {
            h.join().unwrap();
        }
        watch.finish();
        w.join().unwrap();
    });
    rows.into_inner().unwrap()
}

/// The count lines of `rows` (key, line), sorted by key.
fn count_text(rows: &BTreeMap<String, Line>) -> String {
    let mut s = String::new();
    for (k, l) in rows {
        writeln!(s, "{k} {}", l.text).ok();
    }
    s
}

/// The rank a count file's outcome text gives.
fn rank_of(text: &str) -> u8 {
    match text.split_whitespace().next().unwrap_or("") {
        "held" => 4,
        "differs" => 2,
        "invalid" => 1,
        _ => 0,
    }
}

/// The gate (module docs): `rows` against the count file `recorded` (its text) at `file`,
/// rewritten under [`BLESS`]; the summary of the run, by outcome, then every line that is
/// not `held`.
///
/// # Panics
///
/// When a call lands lower than its recorded line.
pub fn gate(name: &str, rows: &BTreeMap<String, Line>, recorded: &str, file: &str) -> String {
    let mut by: BTreeMap<&str, usize> = BTreeMap::new();
    let mut counts_moved = 0;
    for l in rows.values() {
        *by.entry(l.text.split_whitespace().next().unwrap_or(""))
            .or_default() += 1;
        if l.text.contains(" faces ") || l.text.contains(" edges ") {
            counts_moved += 1;
        }
    }
    let mut report = format!(
        "form twin {name}: {} calls built on the recorded bodies; {by:?}; {counts_moved} with a face or edge count changed",
        rows.len()
    );
    for (k, l) in rows {
        if l.rank < 4 || l.text.contains(" faces ") {
            write!(report, "\n  {k} {}", l.text).ok();
        }
    }
    if std::env::var(BLESS).is_ok() {
        assert!(
            shard().1 == 1 && std::env::var("SCX_FORM_TWIN_KEYS").is_err(),
            "bless a whole pass, not a shard or chosen keys"
        );
        std::fs::write(file, count_text(rows)).unwrap();
        return report;
    }
    let old: BTreeMap<&str, &str> = recorded.lines().filter_map(|l| l.split_once(' ')).collect();
    let mut worse = Vec::new();
    for (k, l) in rows {
        // a call with no line yet is taken as held: a new failure fails
        let o = old.get(k.as_str()).copied().unwrap_or("held");
        if l.rank < rank_of(o) {
            worse.push(format!("{k}: {o} -> {}", l.text));
        }
    }
    assert!(
        worse.is_empty(),
        "{report}\nworse than {file}:\n{}",
        worse.join("\n")
    );
    report
}
