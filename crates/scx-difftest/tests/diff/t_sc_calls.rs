// Written for solidcorex. Apache-2.0.
//! SolidCraft's scx calls as tests (row PF4309): every case of `tests/data/sc-calls/<area>/
//! <case>.json` (imported by `cargo xtask sync-sc-calls`) replayed by
//! [`scx_rig::calls::replay`]. A case fails when an expectation fails: a call that answered Ok
//! refuses, fails or no longer passes the Full check; a refusal builds or fails otherwise; a
//! derived volume relation misses. What differs from the recorded values (counts, volume,
//! area, a refusal's name) is printed as `changed`, never failed.
//!
//! The cases run in [`SHARDS`] tests (`shard_00` ...), case `i` in shard `i % SHARDS`, so the
//! test runner spreads them over its threads. `SCX_SC_CALLS_ONLY=<text>` runs only the cases
//! whose names hold `text` (in every shard). The skip list (`sc_calls_skip.txt`, `<case>
//! <row>: <why>` per line) names cases whose row is open: a call past the corpus's 1 s in
//! release (a slow-down), or an answer that changed since the capture and waits for a ruling or
//! a re-capture. They are skipped unless `SCX_SC_CALLS_SKIPPED=1` or `SCX_SC_CALLS_ONLY` names
//! them.

use std::path::PathBuf;

use scx_rig::calls::{self, Judge, Verdict};

/// How many tests the cases are dealt into.
const SHARDS: usize = 16;
const ONLY: &str = "SCX_SC_CALLS_ONLY";
const SKIPPED: &str = "SCX_SC_CALLS_SKIPPED";
const SKIP_LIST: &str = include_str!("sc_calls_skip.txt");

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/sc-calls")
}

fn on_skip_list(case: &str) -> bool {
    SKIP_LIST
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .any(|c| c == case)
}

fn shard(k: usize) {
    let root = root();
    let only = std::env::var(ONLY).ok();
    let run_skipped = std::env::var(SKIPPED).is_ok_and(|v| v == "1");
    let mut bad = Vec::new();
    let mut n = 0;
    let mut skipped = 0;
    let cases = calls::cases(&root);
    assert!(
        !cases.is_empty(),
        "no sc-calls cases under {}",
        root.display()
    );
    for rel in cases.iter().skip(k).step_by(SHARDS) {
        let name = rel.trim_end_matches(".json");
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        if only.is_none() && !run_skipped && on_skip_list(name) {
            skipped += 1;
            continue;
        }
        n += 1;
        let rep = calls::replay(&root, rel, Judge::Full);
        if !rep.judged.changed.is_empty() {
            println!("changed {}: {}", rep.case, rep.judged.changed.join(", "));
        }
        match rep.judged.verdict {
            Verdict::Pass => {}
            Verdict::Fail(w) => bad.push(format!("{} ({}): {w}", rep.case, rep.op)),
            Verdict::Input(w) => bad.push(format!("{} ({}): input: {w}", rep.case, rep.op)),
        }
    }
    println!(
        "sc-calls shard {k}: {n} cases, {} fail, {skipped} skipped",
        bad.len()
    );
    assert!(
        bad.is_empty(),
        "{} of {n} sc-calls cases fail:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

/// Every skip-list line names a case of the corpus and gives a row and a reason.
#[test]
fn skip_list_names_cases() {
    let cases = calls::cases(&root());
    for l in SKIP_LIST.lines().filter(|l| !l.trim().is_empty()) {
        let mut w = l.split_whitespace();
        let case = w.next().unwrap_or_default();
        assert!(
            cases.iter().any(|c| c.trim_end_matches(".json") == case),
            "sc_calls_skip.txt: {case} is not a case"
        );
        assert!(
            w.next().is_some(),
            "sc_calls_skip.txt: {case} gives no reason"
        );
    }
}

macro_rules! shards {
    ($($name:ident $k:literal),* $(,)?) => {
        $(
            #[test]
            fn $name() {
                shard($k);
            }
        )*
        #[test]
        fn shards_cover_every_case() {
            let ks = [$($k),*];
            assert_eq!(ks.len(), SHARDS);
            assert!(ks.iter().enumerate().all(|(i, &k)| i == k));
        }
    };
}

shards!(
    shard_00 0, shard_01 1, shard_02 2, shard_03 3, shard_04 4, shard_05 5, shard_06 6, shard_07 7,
    shard_08 8, shard_09 9, shard_10 10, shard_11 11, shard_12 12, shard_13 13, shard_14 14,
    shard_15 15,
);
