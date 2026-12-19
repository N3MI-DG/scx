// Written for solidcorex. Apache-2.0.
//! `scx-lab-pin`: the case lab's points built on scx and on the pinned solidcore, side by side.
//!
//! ```text
//! scx-lab-pin run CASE.rhai [k=v ...] [--mode M] [--check C] [--bodies]
//!                                                             one point, one JSON line
//! scx-lab-pin sweep CASE.rhai [--sweep NAME] [--mode M]       every grid point, JSON Lines,
//!                                                             then a summary line
//! scx-lab-pin gate CASE.rhai [--mode M]                       the points proposed for pinning
//! ```
//!
//! `M` is scx's proof mode, prove (the default) or sample. `C` is the scope scx's shown body is
//! checked at: full (the default) or feature, every test but the face pairs, for a viewer's
//! per-edit ask (D77; the face pairs are nearly all of Full's cost, row PF5778, and the pin
//! asks none at any level). `--bodies` adds both bodies' text
//! records, for a viewer. A point's `pin_vs_scx` says where the two kernels stand; the summary
//! counts the points by it and names the scope checked. Each command takes only its own
//! arguments: `k=v` values and `--check` belong to `run` alone (a sweep's grid and a gate's
//! points carry their own; a sweep or gate always checks Full, a pass never resting on
//! Feature), `--sweep` to `sweep`; any
//! other is a usage error, as is a sweep or gate with no point (a run of nothing is never a
//! pass). Exit 1 when some point does not agree, 2 for a usage or script error.

use std::collections::BTreeMap;
use std::process::ExitCode;

use scx_lab::case::Value;
use scx_lab::json::Json;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point, sweep};
use scx_lab_pin::{SideBySide, Standing, check_name, check_named, compare_point};

struct Options {
    mode: Mode,
    check: Scope,
    sweep: Option<String>,
    bodies: bool,
    point: Point,
}

/// The options after `CMD CASE.rhai`, those `cmd` does not take refused.
fn options(cmd: &str, args: &[String]) -> Result<Options, String> {
    let mut o = Options {
        mode: Mode::Prove,
        check: Scope::Full,
        sweep: None,
        bodies: false,
        point: Point::new(),
    };
    let (mut mode_set, mut check_set) = (false, false);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--mode" if mode_set => return Err("--mode given twice".to_string()),
            "--mode" => {
                mode_set = true;
                let m = it.next().ok_or("--mode: a value")?;
                o.mode = Mode::named(m).ok_or_else(|| format!("--mode: {m}"))?;
            }
            "--check" if check_set => return Err("--check given twice".to_string()),
            "--check" if cmd == "run" => {
                check_set = true;
                let c = it.next().ok_or("--check: a value")?;
                o.check = check_named(c).ok_or_else(|| format!("--check: {c} (full | feature)"))?;
            }
            "--sweep" if o.sweep.is_some() => return Err("--sweep given twice".to_string()),
            "--sweep" if cmd == "sweep" => {
                o.sweep = Some(it.next().ok_or("--sweep: a value")?.clone());
            }
            "--sweep" => return Err(format!("{cmd}: --sweep is sweep's alone")),
            "--bodies" => o.bodies = true,
            kv if kv.starts_with("--") => return Err(format!("{cmd}: no option {kv}")),
            kv if cmd == "run" => {
                let (k, v) = kv.split_once('=').ok_or_else(|| format!("not k=v: {kv}"))?;
                let v = v
                    .parse::<f64>()
                    .map_or_else(|_| Value::Text(v.to_string()), Value::Num);
                if o.point.insert(k.to_string(), v).is_some() {
                    return Err(format!("{k} given twice"));
                }
            }
            kv => {
                return Err(format!(
                    "{cmd}: {kv}: values are run's alone (a {cmd}'s points carry their own)"
                ));
            }
        }
    }
    Ok(o)
}

/// Visits the points `cmd` runs, one at a time as they are made (a grid is streamed, never
/// held): one for `run`, the grid for `sweep`, the proposed ones for `gate`. Returns how many
/// were visited; a sweep or gate with none is an error, not an empty pass.
fn each_point(
    cmd: &str,
    source: &str,
    o: &Options,
    mut visit: impl FnMut(&Point) -> Result<(), String>,
) -> Result<usize, String> {
    let err = |e: scx_lab::ScriptError| e.to_string();
    let mut n = 0usize;
    let mut go = |p: &Point| {
        n += 1;
        visit(p)
    };
    match cmd {
        "run" => go(&o.point)?,
        "sweep" => {
            let grid = sweep::grid(source, o.sweep.as_deref()).map_err(err)?;
            for p in grid.points() {
                go(&p)?;
            }
        }
        "gate" => {
            for p in sweep::gate_points(source).map_err(err)? {
                go(&p)?;
            }
        }
        other => return Err(format!("no command {other}")),
    }
    if n == 0 {
        return Err(match cmd {
            "gate" => "gate: the case proposes no point (no gate(...))".to_string(),
            _ => format!("{cmd}: no point to run"),
        });
    }
    Ok(n)
}

/// Prints one point and counts it.
fn emit(s: &SideBySide, bodies: bool, counts: &mut BTreeMap<&'static str, usize>) {
    println!("{}", s.json(bodies).line());
    *counts.entry(s.standing.name()).or_default() += 1;
}

fn main_() -> Result<bool, String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: scx-lab-pin run|sweep|gate CASE.rhai [k=v ...] [--mode prove|sample] [--check full|feature] [--sweep NAME] [--bodies]";
    let (cmd, rest) = args.split_first().ok_or(usage)?;
    let (file, rest) = rest.split_first().ok_or(usage)?;
    let source = std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?;
    let o = options(cmd, rest)?;
    let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    each_point(cmd, &source, &o, |p| {
        let s = compare_point(&source, p, o.mode, o.check).map_err(|e| e.to_string())?;
        emit(&s, o.bodies, &mut counts);
        Ok(())
    })?;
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
        let total = counts.values().sum::<usize>();
        println!(
            "{}",
            Json::obj()
                .with("summary", summary)
                .with("points", total)
                .with("check", check_name(o.check))
                .line()
        );
    }
    let agree = counts.get(Standing::Agree.name()).copied().unwrap_or(0);
    // never true for nothing run: `points` refuses an empty run first
    Ok(agree > 0 && agree == counts.values().sum::<usize>())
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

#[cfg(test)]
mod tests {
    use super::{Options, Scope, each_point, options};

    fn args(a: &[&str]) -> Vec<String> {
        a.iter().map(|s| (*s).to_string()).collect()
    }

    const NO_GATE: &str = "describe(\"cube\", \"a cube, no gate\");\n\
        let s = param(\"s\", 1.0, #{ min: 0.5, max: 3.0 });\n\
        sweep(\"sizes\", #{ s: [1.0, 2.0] });\n\
        show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), s, s, s));";

    #[test]
    fn each_command_takes_only_its_own_arguments() {
        // t2 1218zzDM: `sweep --sweep sizes s=3` ran the grid's 1 and 2 and dropped s=3
        assert!(options("sweep", &args(&["--sweep", "sizes", "s=3"])).is_err());
        assert!(options("gate", &args(&["s=3"])).is_err());
        assert!(options("gate", &args(&["--sweep", "sizes"])).is_err());
        assert!(options("run", &args(&["--sweep", "sizes"])).is_err());
        assert!(options("run", &args(&["--nope"])).is_err());
        assert!(options("run", &args(&["s=3", "--mode", "sample", "--bodies"])).is_ok());
        assert!(options("sweep", &args(&["--sweep", "sizes", "--bodies"])).is_ok());
        assert!(options("gate", &args(&["--mode", "prove"])).is_ok());
    }

    /// The points visited, by count.
    fn count(cmd: &str, o: &Options) -> Result<usize, String> {
        let mut seen = 0;
        let n = each_point(cmd, NO_GATE, o, |_| {
            seen += 1;
            Ok(())
        })?;
        assert_eq!(n, seen);
        Ok(n)
    }

    #[test]
    fn a_run_of_nothing_is_an_error() {
        // t2 1218zzDM: `gate` with no gate point exited 0 with every count zero
        let o = options("gate", &[]);
        let Ok(o) = o else {
            panic!("options");
        };
        let p = count("gate", &o);
        assert!(p.as_ref().is_err_and(|e| e.contains("no point")), "{p:?}");
        assert_eq!(count("sweep", &o), Ok(2));
        assert_eq!(count("run", &o), Ok(1));
        assert!(count("nope", &o).is_err());
    }

    #[test]
    fn an_option_or_value_given_twice_is_refused() {
        // t2 1218zzEG: `--sweep absent --sweep sizes` ran sizes; repeats kept the last value
        assert!(options("sweep", &args(&["--sweep", "absent", "--sweep", "sizes"])).is_err());
        assert!(options("run", &args(&["--mode", "prove", "--mode", "sample"])).is_err());
        // the check scope: full by default, feature on asking, anything else refused
        let check = |a: &[&str]| options("run", &args(a)).map(|o| o.check);
        assert_eq!(check(&[]), Ok(Scope::Full));
        assert_eq!(check(&["--check", "feature"]), Ok(Scope::Feature));
        assert_eq!(
            check(&["--check", "full", "--mode", "sample"]),
            Ok(Scope::Full)
        );
        assert!(check(&["--check", "import"]).is_err());
        assert!(check(&["--check"]).is_err());
        assert!(check(&["--check", "full", "--check", "feature"]).is_err());
        // run alone takes it: a sweep or gate checks Full, its pass never resting on Feature
        for c in ["full", "feature"] {
            assert!(options("sweep", &args(&["--check", c])).is_err(), "{c}");
            assert!(options("gate", &args(&["--check", c])).is_err(), "{c}");
        }
        assert_eq!(options("sweep", &[]).map(|o| o.check), Ok(Scope::Full));
        assert_eq!(options("gate", &[]).map(|o| o.check), Ok(Scope::Full));
        assert!(options("run", &args(&["s=1", "s=2"])).is_err());
    }
}
