// Written for solidcorex. Apache-2.0.
//! `scx-lab-pin`: the case lab's points built on scx and on the pinned solidcore, side by side.
//!
//! ```text
//! scx-lab-pin run CASE.rhai [k=v ...] [--mode M] [--bodies]   one point, one JSON line
//! scx-lab-pin sweep CASE.rhai [--sweep NAME] [--mode M]       every grid point, JSON Lines,
//!                                                             then a summary line
//! scx-lab-pin gate CASE.rhai [--mode M]                       the points proposed for pinning
//! ```
//!
//! `M` is scx's proof mode, prove (the default) or sample. `--bodies` adds both bodies' text
//! records, for a viewer. A point's `pin_vs_scx` says where the two kernels stand; the summary
//! counts the points by it. Exit 1 when some point does not agree, 2 for a usage or script
//! error.

use std::collections::BTreeMap;
use std::process::ExitCode;

use scx_lab::case::Value;
use scx_lab::json::Json;
use scx_lab::{Mode, Point, sweep};
use scx_lab_pin::{SideBySide, Standing, compare_point};

struct Options {
    mode: Mode,
    sweep: Option<String>,
    bodies: bool,
    point: Point,
}

fn options(args: &[String]) -> Result<Options, String> {
    let mut o = Options {
        mode: Mode::Prove,
        sweep: None,
        bodies: false,
        point: Point::new(),
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--mode" => {
                let m = it.next().ok_or("--mode: a value")?;
                o.mode = Mode::named(m).ok_or_else(|| format!("--mode: {m}"))?;
            }
            "--sweep" => o.sweep = Some(it.next().ok_or("--sweep: a value")?.clone()),
            "--bodies" => o.bodies = true,
            kv => {
                let (k, v) = kv.split_once('=').ok_or_else(|| format!("not k=v: {kv}"))?;
                let v = v
                    .parse::<f64>()
                    .map_or_else(|_| Value::Text(v.to_string()), Value::Num);
                o.point.insert(k.to_string(), v);
            }
        }
    }
    Ok(o)
}

/// Prints one point and counts it.
fn emit(s: &SideBySide, bodies: bool, counts: &mut BTreeMap<&'static str, usize>) {
    println!("{}", s.json(bodies).line());
    *counts.entry(s.standing.name()).or_default() += 1;
}

fn main_() -> Result<bool, String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: scx-lab-pin run|sweep|gate CASE.rhai [k=v ...] [--mode prove|sample] [--sweep NAME] [--bodies]";
    let (cmd, rest) = args.split_first().ok_or(usage)?;
    let (file, rest) = rest.split_first().ok_or(usage)?;
    let source = std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?;
    let o = options(rest)?;
    let err = |e: scx_lab::ScriptError| e.to_string();
    let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    match cmd.as_str() {
        "run" => {
            let s = compare_point(&source, &o.point, o.mode).map_err(err)?;
            emit(&s, o.bodies, &mut counts);
        }
        "sweep" => {
            let grid = sweep::grid(&source, o.sweep.as_deref()).map_err(err)?;
            for p in grid.points() {
                let s = compare_point(&source, &p, o.mode).map_err(err)?;
                emit(&s, o.bodies, &mut counts);
            }
        }
        "gate" => {
            for p in sweep::gate_points(&source).map_err(err)? {
                let s = compare_point(&source, &p, o.mode).map_err(err)?;
                emit(&s, o.bodies, &mut counts);
            }
        }
        _ => return Err(usage.to_string()),
    }
    if cmd != "run" {
        let summary = Standing::ALL
            .iter()
            .map(|s| {
                (
                    s.name().to_string(),
                    Json::from(counts.get(s.name()).copied().unwrap_or(0)),
                )
            })
            .collect::<BTreeMap<_, _>>();
        println!("{}", Json::obj().with("summary", summary).line());
    }
    let agree = counts.get(Standing::Agree.name()).copied().unwrap_or(0);
    Ok(agree == counts.values().sum::<usize>())
}

fn main() -> ExitCode {
    match main_() {
        Ok(true) => ExitCode::SUCCESS,
        // Ran, and some point does not agree: the lines say which.
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("scx-lab-pin: {e}");
            ExitCode::from(2)
        }
    }
}
