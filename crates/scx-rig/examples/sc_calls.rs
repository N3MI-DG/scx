// Written for solidcorex. Apache-2.0.
//! Replays the `sc-calls` cases under a data root (row PF4309) and prints one line per case:
//! `pass` / `FAIL` / `input`, the call's own time in ms (the best of `--reps`, the call alone:
//! not the reading, the Full check or the derived masses), the case and what changed from the
//! recorded values; then the slowest calls and a summary by op. With `--time-only` only the
//! outcome is judged. The 1 s per call budget of the corpus is read from these times, in a
//! release build.
//!
//! Usage: `cargo run --release -p scx-rig --example sc_calls -- <root> [--only text]
//! [--reps n] [--time-only]`

#![allow(clippy::print_stdout, clippy::print_stderr, clippy::disallowed_types)]

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::time::Instant;

use scx_rig::calls::{self, Judge, Verdict};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let Some(root) = args.get(1).map(PathBuf::from) else {
        eprintln!("usage: sc_calls <root> [--only text] [--reps n] [--time-only]");
        std::process::exit(2);
    };
    let flag = |name: &str| {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let only = flag("--only");
    let reps: usize = flag("--reps")
        .and_then(|r| r.parse().ok())
        .unwrap_or(1)
        .max(1);
    let how = if args.iter().any(|a| a == "--time-only") {
        Judge::OutcomeOnly
    } else {
        Judge::Full
    };
    let mut tally: BTreeMap<(String, &str), (usize, f64)> = BTreeMap::new();
    let mut times = Vec::new();
    for rel in calls::cases(&root) {
        if only.as_ref().is_some_and(|o| !rel.contains(o.as_str())) {
            continue;
        }
        let (op, ms, verdict, changed) = match calls::load(&root, &rel) {
            Err(e) => (String::new(), 0.0, Verdict::Input(e.0), Vec::new()),
            Ok(loaded) => {
                let mut best = f64::INFINITY;
                let mut last = None;
                for _ in 0..reps {
                    let t = Instant::now();
                    let answered = loaded.call();
                    best = best.min(t.elapsed().as_secs_f64() * 1e3);
                    last = Some(answered);
                }
                match last {
                    Some(Ok(a)) => {
                        let j = loaded.judge(a, how);
                        (loaded.op.name().to_owned(), best, j.verdict, j.changed)
                    }
                    Some(Err(e)) => (
                        loaded.op.name().to_owned(),
                        best,
                        Verdict::Input(e.0),
                        Vec::new(),
                    ),
                    None => unreachable!("reps is at least 1"),
                }
            }
        };
        let (word, why) = match &verdict {
            Verdict::Pass => ("pass", String::new()),
            Verdict::Fail(w) => ("FAIL", format!(" -- {w}")),
            Verdict::Input(w) => ("input", format!(" -- {w}")),
        };
        let changed = if changed.is_empty() {
            String::new()
        } else {
            format!(" changed: {}", changed.join(", "))
        };
        let case = rel.trim_end_matches(".json");
        println!("{word:5} {ms:9.1} ms {case}{why}{changed}");
        let e = tally.entry((op, word)).or_default();
        e.0 += 1;
        e.1 += ms;
        times.push((ms, case.to_owned()));
    }
    times.sort_by(|a, b| b.0.total_cmp(&a.0));
    println!("\nslowest calls (ms):");
    for (ms, case) in times.iter().take(15) {
        println!("  {ms:9.1} {case}");
    }
    let total: f64 = times.iter().map(|t| t.0).sum();
    println!(
        "\nsummary (op, verdict, cases, call s); calls total {:.1} s",
        total / 1e3
    );
    for ((op, w), (n, ms)) in &tally {
        println!("  {op:20} {w:5} {n:5} {:8.2}", ms / 1e3);
    }
}
