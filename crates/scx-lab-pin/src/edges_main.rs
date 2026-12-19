// Written for solidcorex. Apache-2.0.
//! `scx-lab-edges`: failure-edge sweeps of a case-lab case (PF5897), each point built on scx and
//! on the pinned solidcore.
//!
//! ```text
//! scx-lab-edges run CASE.rhai --out DIR --scan NAME=LO:HI:N[:RES] [--scan ...]
//!               [--ctx NAME=V1,V2 | NAME=LO:HI ...] [--design oat|grid|sample:COUNT:SEED]
//!               [--mode sample|prove] [--shard I/N] [--max-seconds S] [--fresh] [--tag TEXT]
//! scx-lab-edges report DIR [--inbox DIR]
//! ```
//!
//! `run` scans each axis in each context: N coarse values, then bisection between neighbours
//! whose outcome signatures differ (the failure grain of [`scx_lab::edges::signature`]) until
//! the interval is no wider than RES (default a 64th of the coarse step). Every point built
//! is appended to `DIR/cache.I.jsonl` as it finishes, so a run stopped by `--max-seconds`, a
//! kill or a crash resumes by running the same command again; its scans are written to
//! `DIR/lines.I.jsonl`. `--shard I/N` takes every Nth scan, for N processes on one `DIR`.
//! `DIR/meta.json` records what the cache was made with: a different case script, mode, axes,
//! contexts or `--tag` (name the build and pin the cache comes from) is refused unless `--fresh`
//! empties the directory's caches first (a repin or a kernel change makes a cache stale: use a
//! new `--tag`).
//!
//! `report` reads every scan under `DIR` and writes `map.md`, `map.svg` and `proposals.jsonl`
//! (one proposal per failure signature, source "sweep"), and with `--inbox DIR` one JSON file
//! per proposal there, unless the inbox already holds a report of that case and signature.

use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use scx_lab::edges::{
    self, Axis, Cache, Ctx, Design, Evaluator, Sample, Spec, check_spec, contexts, parse_ctx,
    report, signature,
};
use scx_lab::json::Json;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point, load};
use scx_lab_pin::compare_point;

/// Wall seconds since the program's first read: the sweep's clock (a point's note holds its
/// time; the signature never depends on it).
#[allow(clippy::disallowed_types)]
fn seconds() -> f64 {
    static START: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();
    START
        .get_or_init(std::time::Instant::now)
        .elapsed()
        .as_secs_f64()
}

struct Real<'a> {
    source: &'a str,
    mode: Mode,
}

impl Evaluator for Real<'_> {
    fn eval(&mut self, point: &Point) -> Result<Sample, String> {
        let t = seconds();
        let side = match compare_point(self.source, point, self.mode, Scope::Full, &seconds) {
            Ok(s) => s,
            Err(e) => {
                return Ok(Sample::new(
                    signature::domain(&e.message),
                    Json::obj().with("script", e.message.as_str()),
                ));
            }
        };
        let line = side.json(false);
        let sig = signature::of(&line);
        let pick = |side: &str, k: &str| {
            line.get(side)
                .and_then(|s| s.get(k))
                .cloned()
                .unwrap_or(Json::Null)
        };
        let note = Json::obj()
            .with("scx_outcome", pick("scx", "outcome"))
            .with("pin_outcome", pick("pin", "outcome"))
            .with("scx_volume", pick("scx", "volume"))
            .with("pin_volume", pick("pin", "volume"))
            .with("scx_work", pick("scx", "work"))
            .with(
                "standing",
                line.get("pin_vs_scx").cloned().unwrap_or(Json::Null),
            )
            .with("seconds", seconds() - t);
        Ok(Sample::new(sig, note))
    }
}

struct Args {
    case: PathBuf,
    out: PathBuf,
    scans: Vec<String>,
    ctx: Vec<String>,
    design: String,
    mode: Mode,
    shard: (usize, usize),
    max_seconds: Option<f64>,
    fresh: bool,
    tag: String,
    inbox: Option<PathBuf>,
}

fn args(cmd: &str, a: &[String]) -> Result<Args, String> {
    let mut it = a.iter();
    let first = it
        .next()
        .ok_or_else(|| format!("{cmd}: a case file (run) or a directory (report)"))?;
    let mut o = Args {
        case: PathBuf::from(first),
        out: PathBuf::from(first),
        scans: Vec::new(),
        ctx: Vec::new(),
        design: "oat".to_string(),
        mode: Mode::Sample,
        shard: (0, 1),
        max_seconds: None,
        fresh: false,
        tag: "dev".to_string(),
        inbox: None,
    };
    while let Some(k) = it.next() {
        let mut val = |what: &str| it.next().cloned().ok_or_else(|| format!("{what}: a value"));
        match (cmd, k.as_str()) {
            ("run", "--out") => o.out = PathBuf::from(val("--out")?),
            ("run", "--scan") => o.scans.push(val("--scan")?),
            ("run", "--ctx") => o.ctx.push(val("--ctx")?),
            ("run", "--design") => o.design = val("--design")?,
            ("run", "--mode") => {
                let m = val("--mode")?;
                o.mode = Mode::named(&m).ok_or_else(|| format!("--mode: {m}"))?;
            }
            ("run", "--shard") => {
                let s = val("--shard")?;
                let (i, n) = s.split_once('/').ok_or("--shard: I/N")?;
                let (i, n) = (
                    i.parse::<usize>().map_err(|e| e.to_string())?,
                    n.parse::<usize>().map_err(|e| e.to_string())?,
                );
                if n == 0 || i >= n {
                    return Err("--shard: I/N with I < N".to_string());
                }
                o.shard = (i, n);
            }
            ("run", "--max-seconds") => {
                o.max_seconds = Some(
                    val("--max-seconds")?
                        .parse::<f64>()
                        .map_err(|e| e.to_string())?,
                );
            }
            ("run", "--fresh") => o.fresh = true,
            ("run", "--tag") => o.tag = val("--tag")?,
            ("report", "--inbox") => o.inbox = Some(PathBuf::from(val("--inbox")?)),
            _ => return Err(format!("{cmd}: {k} is not an option of it")),
        }
    }
    Ok(o)
}

fn design(text: &str) -> Result<Design, String> {
    match text {
        "oat" => Ok(Design::OneAtATime),
        "grid" => Ok(Design::Grid),
        t => {
            let mut p = t
                .strip_prefix("sample:")
                .ok_or("--design: oat, grid or sample:COUNT:SEED")?
                .split(':');
            let count = p
                .next()
                .and_then(|c| c.parse().ok())
                .ok_or("--design sample: COUNT")?;
            let seed = p
                .next()
                .and_then(|c| c.parse().ok())
                .ok_or("--design sample: SEED")?;
            Ok(Design::Sample { count, seed })
        }
    }
}

fn read_cache(dir: &Path) -> Result<Cache, String> {
    let mut cache = Cache::new();
    for f in lines_of(dir, "cache.")? {
        for (n, line) in f.1.lines().enumerate() {
            let j = Json::parse(line)
                .map_err(|_| format!("{}: line {}: not JSON", f.0.display(), n + 1))?;
            if let Some((k, s)) = Sample::from_json(&j) {
                cache.insert(k, s);
            }
        }
    }
    Ok(cache)
}

/// The text of each `PREFIX*.jsonl` file under `dir`, by name.
fn lines_of(dir: &Path, prefix: &str) -> Result<Vec<(PathBuf, String)>, String> {
    let mut names: Vec<PathBuf> = fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| {
            p.file_name().and_then(|n| n.to_str()).is_some_and(|n| {
                n.starts_with(prefix)
                    && Path::new(n)
                        .extension()
                        .is_some_and(|x| x.eq_ignore_ascii_case("jsonl"))
            })
        })
        .collect();
    names.sort();
    names
        .into_iter()
        .map(|p| {
            fs::read_to_string(&p)
                .map(|t| (p.clone(), t))
                .map_err(|e| format!("{}: {e}", p.display()))
        })
        .collect()
}

fn fnv_text(s: &str) -> String {
    report::fnv(s)
}

fn pin_name() -> String {
    let link = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.scx-pin");
    fs::read_link(link)
        .ok()
        .and_then(|p| p.file_name().map(|n| n.to_string_lossy().into_owned()))
        .unwrap_or_else(|| "unknown".to_string())
}

fn run(a: &Args) -> Result<(), String> {
    let source = fs::read_to_string(&a.case).map_err(|e| format!("{}: {e}", a.case.display()))?;
    let case = load(&source, &Point::new()).map_err(|e| e.to_string())?;
    let axes = a
        .scans
        .iter()
        .map(|s| Axis::parse(s))
        .collect::<Result<Vec<_>, _>>()?;
    if axes.is_empty() {
        return Err("run: at least one --scan".to_string());
    }
    let ctx = a
        .ctx
        .iter()
        .map(|s| parse_ctx(s))
        .collect::<Result<Vec<(String, Ctx)>, _>>()?;
    let defaults = case.point.clone();
    let ctxs = contexts(&defaults, &ctx, &design(&a.design)?)?;
    let spec = Spec {
        defaults,
        axes,
        contexts: ctxs,
    };
    check_spec(&spec, &case.params)?;
    fs::create_dir_all(&a.out).map_err(|e| e.to_string())?;
    let meta = Json::obj()
        .with("case", case.name.as_str())
        .with("script", fnv_text(&source))
        .with("mode", a.mode.name())
        .with("tag", a.tag.as_str())
        .with("pin", pin_name())
        .with(
            "scans",
            a.scans
                .iter()
                .map(|s| Json::from(s.as_str()))
                .collect::<Vec<_>>(),
        )
        .with(
            "ctx",
            a.ctx
                .iter()
                .map(|s| Json::from(s.as_str()))
                .collect::<Vec<_>>(),
        )
        .with("design", a.design.as_str());
    let meta_path = a.out.join("meta.json");
    if let Ok(old) = fs::read_to_string(&meta_path) {
        let same = Json::parse(old.trim()).is_ok_and(|o| {
            ["case", "script", "mode", "tag", "scans", "ctx", "design"]
                .iter()
                .all(|k| o.get(k) == meta.get(k))
        });
        if !same && !a.fresh {
            return Err(format!(
                "{}: made with another case, mode, tag or plan; --fresh empties it",
                a.out.display()
            ));
        }
    }
    if a.fresh {
        for pre in ["cache.", "lines."] {
            for (p, _) in lines_of(&a.out, pre)? {
                fs::remove_file(p).map_err(|e| e.to_string())?;
            }
        }
    }
    fs::write(&meta_path, format!("{}\n", meta.line())).map_err(|e| e.to_string())?;
    let mut cache = read_cache(&a.out)?;
    let before = cache.len();
    let (i, n) = a.shard;
    let mut cache_file = fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(a.out.join(format!("cache.{i}.jsonl")))
        .map_err(|e| e.to_string())?;
    let lines_path = a.out.join(format!("lines.{i}.jsonl"));
    let mut lines_file = fs::File::create(&lines_path).map_err(|e| e.to_string())?;
    seconds();
    let stop = || a.max_seconds.is_some_and(|d| seconds() >= d);
    let mut ev = Real {
        source: &source,
        mode: a.mode,
    };
    let mut err: Option<String> = None;
    let mut made = 0_usize;
    let finished = {
        let mut sink = |k: &str, s: &Sample| {
            made += 1;
            if let Err(e) =
                writeln!(cache_file, "{}", s.json(k).line()).and_then(|()| cache_file.flush())
            {
                err = Some(e.to_string());
            }
        };
        let mut done = |l: &edges::Line| {
            let _ = writeln!(lines_file, "{}", l.json().line());
            let _ = lines_file.flush();
        };
        edges::run(
            &mut ev,
            &mut cache,
            &mut sink,
            &stop,
            &spec,
            (i, n),
            &mut done,
        )
    };
    if let Some(e) = err {
        return Err(format!("cache write: {e}"));
    }
    let total = spec.contexts.len() * spec.axes.len();
    let mine = (0..total).filter(|k| k % n == i).count();
    eprintln!(
        "shard {i}/{n}: {finished}/{mine} scans finished, {made} points built now, {before} found cached, {:.0}s{}",
        seconds(),
        if finished < mine {
            " (stopped: run it again to resume)"
        } else {
            ""
        }
    );
    if finished < mine {
        Err("stopped before every scan finished".to_string())
    } else {
        Ok(())
    }
}

fn report_cmd(a: &Args) -> Result<(), String> {
    let dir = &a.out;
    let meta = fs::read_to_string(dir.join("meta.json")).map_err(|e| format!("meta.json: {e}"))?;
    let meta = Json::parse(meta.trim()).map_err(|_| "meta.json: not JSON".to_string())?;
    let text = |k: &str| meta.get(k).and_then(Json::text).unwrap_or("?").to_string();
    let mut lines = Vec::new();
    for (p, t) in lines_of(dir, "lines.")? {
        for (n, l) in t.lines().enumerate() {
            let j =
                Json::parse(l).map_err(|_| format!("{}: line {}: not JSON", p.display(), n + 1))?;
            lines.push(
                edges::Line::from_json(&j)
                    .ok_or_else(|| format!("{}: line {}: not a scan", p.display(), n + 1))?,
            );
        }
    }
    lines.sort_by(|x, y| (x.axis.as_str(), x.ctx).cmp(&(y.axis.as_str(), y.ctx)));
    let summary = report::summarize(lines);
    let case = text("case");
    fs::write(dir.join("map.md"), summary.text(&case)).map_err(|e| e.to_string())?;
    fs::write(dir.join("map.svg"), summary.svg()).map_err(|e| e.to_string())?;
    let run_id = format!("{}-{}", text("tag"), text("script"));
    let props = summary.proposals(&case, &run_id, &text("mode"), &text("pin"));
    let mut all = String::new();
    for p in &props {
        all.push_str(&p.line());
        all.push('\n');
    }
    fs::write(dir.join("proposals.jsonl"), all).map_err(|e| e.to_string())?;
    let mut filed = 0;
    if let Some(inbox) = &a.inbox {
        fs::create_dir_all(inbox).map_err(|e| e.to_string())?;
        let known = known_signatures(inbox);
        for p in &props {
            let sig = p.get("signature").and_then(Json::text).unwrap_or("");
            if known.iter().any(|(c, s)| *c == case && s == sig) {
                continue;
            }
            let id = p.get("id").and_then(Json::text).unwrap_or("sweep");
            fs::write(inbox.join(format!("{id}.json")), format!("{}\n", p.line()))
                .map_err(|e| e.to_string())?;
            filed += 1;
        }
    }
    println!(
        "{} scans, {} proposals ({} new in the inbox); {}",
        summary.lines.len(),
        props.len(),
        filed,
        dir.join("map.md").display()
    );
    Ok(())
}

/// The (case, signature) of every report found in `inbox` and its subdirectories one level down.
fn known_signatures(inbox: &Path) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let mut dirs = vec![inbox.to_path_buf()];
    if let Ok(rd) = fs::read_dir(inbox) {
        dirs.extend(
            rd.filter_map(Result::ok)
                .map(|e| e.path())
                .filter(|p| p.is_dir()),
        );
    }
    for d in dirs {
        let Ok(rd) = fs::read_dir(&d) else { continue };
        for f in rd.filter_map(Result::ok).map(|e| e.path()) {
            if f.extension()
                .is_some_and(|x| x.eq_ignore_ascii_case("json"))
                && let Some(j) = fs::read_to_string(&f)
                    .ok()
                    .and_then(|t| Json::parse(t.trim()).ok())
            {
                let get = |k: &str| j.get(k).and_then(Json::text).map(str::to_string);
                if let (Some(c), Some(s)) = (get("case"), get("signature")) {
                    out.push((c, s));
                }
            }
        }
    }
    out
}

fn main() -> ExitCode {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let Some((cmd, rest)) = argv.split_first() else {
        eprintln!("usage: scx-lab-edges run|report ... (see the source's module docs)");
        return ExitCode::from(2);
    };
    let r = match cmd.as_str() {
        "run" | "report" => args(cmd, rest).and_then(|a| {
            if cmd == "run" {
                run(&a)
            } else {
                report_cmd(&a)
            }
        }),
        _ => Err(format!("{cmd}: run or report")),
    };
    match r {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("scx-lab-edges: {e}");
            ExitCode::from(2)
        }
    }
}
