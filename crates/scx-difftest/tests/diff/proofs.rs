// Written for solidcorex. Apache-2.0.
//! The proofs the corpus drivers run their operations under. `SCX_DIFFTEST_PROOFS=sample` runs
//! every progress test's operations under [`Proofs::Sample`], SolidCraft's default call; unset
//! (or `prove`) they run under [`Proofs::Prove`], as an app's default call does. CI's `fast` job
//! is the Sample run, on main and on every merge gate (row PF6399).
//!
//! **What a Sample run is held to.** Most calls land under Sample as under Prove, so the Prove
//! count file is the expectation for both, and a suite's `<suite>_sample.txt` holds, in the count
//! file's own form, only the calls that land another way under Sample ([`Counts`]). The suite's
//! bless variable set together with `SCX_DIFFTEST_PROOFS=sample` rewrites that file and leaves
//! the count file alone. A Sampled build's line already says its volume met the truth or the
//! pin's (`sampled::passes`; `MISSED` or `differs` otherwise), so a wrong body cannot be blessed
//! unseen: a line that gets less far than Prove's is refused by [`Counts::bless`] unless the call
//! is in [`SAMPLE_KNOWN`], with the row that mends it.
//!
//! The checks the drivers judge a result by run under Prove whatever the operation's proofs
//! (`checks::checked`, t_fillets' `keeps_contract`): a check in a Sample cx takes a use recorded
//! `Basis::Deferred` as stated and lists it in `Findings::unchecked` (row PF3242), so it would
//! not prove what the Sample build skipped.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::sync::Mutex;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_import_sc::{Opened, Value};
use scx_num::budget::Stop;

/// The variable that picks the proofs.
pub const VAR: &str = "SCX_DIFFTEST_PROOFS";

/// The variable that turns on the op-only mode of the cost tooling (`coord/pin-cost.sh`), and
/// picks the proofs it runs under: `sample` (SolidCraft's default), `prove` or `defer`. Set,
/// a corpus driver's `scx_run` returns right after the operation and the volume (the booleans'
/// area too), as the pin's recorder does: no `boundaries::look_from`, no contract or forward
/// check. The run is a cost measurement, not a test: its judging against the count file may
/// fail and is not read. It wins over [`VAR`] for the operations' proofs.
pub const OP_ONLY: &str = "SCX_DIFFTEST_OPONLY";

/// The proofs of the op-only mode ([`OP_ONLY`]), or `None` where the mode is off.
///
/// # Panics
///
/// For a value other than `prove`, `defer` or `sample`.
#[must_use]
pub fn op_only() -> Option<Proofs> {
    let v = std::env::var_os(OP_ONLY)?;
    let v = v.to_str();
    assert!(
        matches!(v, Some("prove" | "defer" | "sample")),
        "{OP_ONLY} must be `prove`, `defer` or `sample`, not {v:?}"
    );
    Some(match v {
        Some("prove") => Proofs::Prove,
        Some("defer") => Proofs::Defer,
        _ => Proofs::Sample,
    })
}

/// The proofs a test asked for ([`under`]), over [`VAR`]. One per process: nextest runs
/// each test in a process of its own.
static FORCED: Mutex<Option<Proofs>> = Mutex::new(None);

/// `f`, its drivers' operations (and the records they open) under `proofs`, whatever
/// [`VAR`] says: for a test of named calls under one mode (row PF5119: the pin_tests calls
/// Sample refused while Defer built). The op-only mode ([`OP_ONLY`]) still wins.
///
/// # Panics
///
/// Where another thread panicked holding the override.
pub fn under<R>(proofs: Proofs, f: impl FnOnce() -> R) -> R {
    let was = FORCED.lock().unwrap().replace(proofs);
    let out = f();
    *FORCED.lock().unwrap() = was;
    out
}

/// The proofs the drivers' operations run under ([`VAR`]), or [`under`]'s.
///
/// # Panics
///
/// For a value other than `prove` or `sample`, so a misspelt CI step cannot pass as Prove.
#[must_use]
pub fn proofs() -> Proofs {
    if let Some(p) = op_only() {
        return p;
    }
    if let Some(p) = *FORCED.lock().unwrap() {
        return p;
    }
    let v = std::env::var_os(VAR);
    let v = v.as_ref().map(|v| v.to_str());
    assert!(
        matches!(v, None | Some(Some("prove" | "sample"))),
        "{VAR} must be `prove` or `sample`, not {v:?}"
    );
    match v {
        Some(Some("sample")) => Proofs::Sample,
        _ => Proofs::Prove,
    }
}

/// Whether the drivers run under [`Proofs::Sample`].
fn sampling() -> bool {
    matches!(proofs(), Proofs::Sample)
}

/// A call that gets further under Prove than under [`Proofs::Sample`] ([`reach`]): a gap with an open
/// row, held to exactly the line it lands on, so the Sample run goes red when the call starts to
/// pass as well as when another one stops.
struct Gap {
    /// The suite, as [`Counts::suite`] names it.
    suite: &'static str,
    /// The call's key in the suite's count file.
    key: &'static str,
    /// Its count line after the key, under Sample.
    lands: &'static str,
    /// The row filed for it.
    row: &'static str,
}

/// The known gaps under Sample.
const SAMPLE_KNOWN: &[Gap] = &[
    Gap {
        suite: "fillets",
        key: "cov-fillet-exact-cylinders-touching-at-a-point-r1#3",
        lands: "unsupported - pin=built geom_net",
        row: "PF6437",
    },
    Gap {
        suite: "rig",
        key: "fillets/cov-fillet-exact-cylinders-touching-at-a-point-r1",
        lands: "unsupported #3 blend_dropping geom_net rig=pass",
        row: "PF6437",
    },
    Gap {
        suite: "rig",
        key: "fillets/cov-fillet-exact-cylinders-touching-at-a-point-r1#3",
        lands: "blend_dropping unsupported geom_net pin=built",
        row: "PF6437",
    },
    Gap {
        suite: "rig",
        key: "shell/15513-thicken-two-span-loft-sheet-bent-seam-250",
        lands: "failed #3 thicken offset_defect rig=none",
        row: "PF6438",
    },
    Gap {
        suite: "rig",
        key: "shell/15513-thicken-two-span-loft-sheet-bent-seam-250#3",
        lands: "thicken failed offset_defect pin=built",
        row: "PF6438",
    },
    Gap {
        suite: "fillets_bt",
        key: "13682-chamfer-one-arc-of-a-square-to-circle-loft-rim-d1#0",
        lands: "failed - pin=built blend_loop",
        row: "PF6439",
    },
    Gap {
        suite: "fillets_pin_tests",
        key: "pt-9e4f424c58ab9c8a#0",
        lands: "failed - pin=built blend_loop",
        row: "PF6439",
    },
    Gap {
        suite: "fillets_pin_tests",
        key: "pt-da588ecde74236e9#0",
        lands: "unsupported - pin=built BL7n: geom_rib_needs_general",
        row: "PF6439",
    },
    // The same body as Prove's, its volume 3.5e-5 mm3 (1.4e-9 of it) off a truth held to 1e-9:
    // the net round's sampled fit. Judging a Sample value by the body's own estimate is the row.
    Gap {
        suite: "fillets_bt",
        key: "20516-fillet-slot-floor-under-a-rim-round-r2-5#10",
        lands: "built MISSED pin=built -",
        row: "PF2545",
    },
];

/// A suite's count file, blessed under Prove, and what its calls land on instead under Sample
/// (the module's note).
pub struct Counts {
    /// The suite's name in [`SAMPLE_KNOWN`] and in messages.
    pub suite: &'static str,
    /// The count file's path and its blessed text.
    pub file: &'static str,
    pub text: &'static str,
    /// The Sample file's path and its blessed text: the lines that differ from the count file's.
    pub sample_file: &'static str,
    pub sample: &'static str,
}

/// A [`Counts`] of the files `<name>_count.txt` and `<name>_sample.txt` beside this one.
macro_rules! counts {
    ($name:literal) => {
        $crate::proofs::Counts {
            suite: $name,
            file: concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/diff/",
                $name,
                "_count.txt"
            ),
            text: include_str!(concat!($name, "_count.txt")),
            sample_file: concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/diff/",
                $name,
                "_sample.txt"
            ),
            sample: include_str!(concat!($name, "_sample.txt")),
        }
    };
}
pub(crate) use counts;

/// A count file's lines by key.
fn lines(text: &str) -> BTreeMap<&str, &str> {
    text.lines().filter_map(|l| l.split_once(' ')).collect()
}

/// How far a count line (after its key) got: 2 for a build, or a refusal the truth asks for,
/// with nothing known against it; 1 for a build off its truth or the pin's, or failing the
/// check; 0 for no build.
fn reach(line: &str) -> u8 {
    let has = |ws: &[&str]| line.split(' ').any(|x| ws.contains(&x));
    if line.starts_with("refused truth") {
        2
    } else if has(&["refused", "unsupported", "failed", "input"]) {
        0
    } else if has(&["MISSED", "differs", "check-fails"]) || line.contains(" differs=") {
        1
    } else {
        2
    }
}

impl Counts {
    /// The gaps of this suite.
    fn gaps(&self) -> impl Iterator<Item = &'static Gap> {
        let suite = self.suite;
        SAMPLE_KNOWN.iter().filter(move |g| g.suite == suite)
    }

    /// The count file as this run's proofs read it: under Sample, each call of the Sample file
    /// and each known gap on its own line instead.
    #[must_use]
    pub fn expected(&self) -> Cow<'static, str> {
        if sampling() {
            Cow::Owned(self.under_sample())
        } else {
            Cow::Borrowed(self.text)
        }
    }

    fn under_sample(&self) -> String {
        let mut moved = lines(self.sample);
        moved.extend(self.gaps().map(|g| (g.key, g.lands)));
        let mut out = String::new();
        for l in self.text.lines() {
            let (key, was) = l.split_once(' ').unwrap_or((l, ""));
            let _ = writeln!(out, "{key} {}", moved.get(key).unwrap_or(&was));
        }
        out
    }

    /// The file this run's lines are blessed in, for the suite's messages.
    #[must_use]
    pub fn at(&self) -> &'static str {
        if sampling() {
            self.sample_file
        } else {
            self.file
        }
    }

    /// Under Sample, each known gap of the suite among the lines `now` (`key line`) that no
    /// longer lands as [`SAMPLE_KNOWN`] says.
    #[must_use]
    pub fn moved_gaps(&self, now: &str) -> Vec<String> {
        if !sampling() {
            return Vec::new();
        }
        let now = lines(now);
        self.gaps()
            .filter_map(|g| {
                let l = now.get(g.key)?;
                (l.trim_end() != g.lands).then(|| {
                    format!(
                        "{}: a known Sample gap ({}) lands `{l}` where proofs::SAMPLE_KNOWN \
                         records `{}`: take it off the list if it is mended",
                        g.key, g.row, g.lands
                    )
                })
            })
            .collect()
    }

    /// Blesses this run's lines `now` (`key line`): the count file under Prove; under Sample
    /// the Sample file, with the lines that differ from the count file's.
    ///
    /// # Panics
    ///
    /// Under Sample, after writing, for a call that gets less far ([`reach`]) and is not in
    /// [`SAMPLE_KNOWN`], and for one listed there that lands another way: neither is a count.
    ///
    /// `table` is the suite's outcome table (a call's key, a tab, then both sides' landings with
    /// their volumes; empty for a suite without one): under Sample its rows for the blessed
    /// lines go to stderr, to judge them by.
    pub fn bless(&self, now: &str, table: &str) {
        if !sampling() {
            super::bless::write(self.file, now);
            return;
        }
        let prove = lines(self.text);
        let gaps: BTreeSet<&str> = self.gaps().map(|g| g.key).collect();
        let mut out = String::new();
        for (key, l) in now.lines().filter_map(|l| l.split_once(' ')) {
            if !gaps.contains(key)
                && prove
                    .get(key)
                    .is_none_or(|was| was.trim_end() != l.trim_end())
            {
                let _ = writeln!(out, "{key} {l}");
            }
        }
        super::bless::write(self.sample_file, &out);
        let moved = lines(&out);
        for row in table.lines() {
            if row
                .split_once('\t')
                .is_some_and(|(k, _)| moved.contains_key(k))
            {
                eprintln!("{}: blessed under Sample: {row}", self.suite);
            }
        }
        let mut fails = lost(self.suite, self.text, &out);
        fails.extend(self.moved_gaps(now));
        assert!(fails.is_empty(), "{}", fails.join("\n"));
    }
}

/// The calls of the Sample lines `sample` that get less far ([`reach`]) than on their Prove line
/// in `prove`.
fn lost(suite: &str, prove: &str, sample: &str) -> Vec<String> {
    let prove = lines(prove);
    lines(sample)
        .into_iter()
        .filter(|(key, l)| prove.get(key).is_some_and(|was| reach(l) < reach(was)))
        .map(|(key, l)| {
            format!(
                "{suite}: {key} lands `{l}` under Sample where Prove lands `{}`: a gap, listed in \
                 proofs::SAMPLE_KNOWN with its row, not blessed",
                prove.get(key).unwrap_or(&"")
            )
        })
        .collect()
}

/// A driver's settings: a budget of `limit` units, under [`proofs`].
#[must_use]
pub fn settings(limit: u64) -> Settings {
    Settings::new().with_budget(limit).with_proofs(proofs())
}

/// A traced record (scx-import-sc's value tree) opened as `scx_rig` opens it, under [`proofs`]
/// (row PF2828): an app opening its document under Defer has its kept trims' gaps stated, as
/// an operation's are, so the dual-mode gate opens the corpora's operands so too.
///
/// # Errors
///
/// The rig's reason where the record does not open.
pub fn open_record(tree: &Value, doc: &Document) -> Result<Opened, String> {
    let (settings, stop) = (Settings::new().with_proofs(proofs()), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_rig::record::open(tree, &mut cx).map_err(|l| l.why().to_owned())
}

/// The drivers' settings carry the budget asked and the proofs [`VAR`] picks, and nothing
/// else differs from an app's default call.
#[test]
fn a_drivers_settings_are_the_default_but_budget_and_proofs() {
    let got = settings(1 << 20);
    let want = Settings::new().with_budget(1 << 20).with_proofs(proofs());
    assert_eq!(got.budget, want.budget);
    assert_eq!(got.seed, want.seed);
    assert_eq!(got.proofs, want.proofs);
}

/// The suites with a Sample file.
const SAMPLED_SUITES: &[Counts] = &[
    counts!("blend_replay"),
    counts!("booleans"),
    counts!("booleans_pin_tests"),
    counts!("fillets"),
    counts!("fillets_bt"),
    counts!("fillets_pin_tests"),
    counts!("rig"),
];

/// Each known gap names a suite and a call that gets further under Prove by its count
/// file, once, with its row, and is not blessed in the Sample file too.
#[test]
fn each_known_sample_gap_is_a_call_prove_builds_with_its_row() {
    let mut seen = BTreeSet::new();
    for g in SAMPLE_KNOWN {
        let at = format!("{}: {}", g.suite, g.key);
        let c = SAMPLED_SUITES
            .iter()
            .find(|c| c.suite == g.suite)
            .unwrap_or_else(|| panic!("{at}: no such suite"));
        assert!(g.row.starts_with("PF"), "{at}: {}", g.row);
        assert!(seen.insert((g.suite, g.key)), "{at} listed twice");
        let was = lines(c.text).get(g.key).copied();
        assert!(
            was.is_some_and(|was| reach(g.lands) < reach(was)),
            "{at}: `{}` is no gap, Prove lands {was:?}",
            g.lands
        );
        assert!(!lines(c.sample).contains_key(g.key), "{at}: blessed too");
    }
}

/// Each blessed Sample line is a call of the count file, and none gets less far than under
/// Prove: a lost build is a named gap, never a count.
#[test]
fn no_sample_line_hides_a_lost_build() {
    for c in SAMPLED_SUITES {
        let prove = lines(c.text);
        for key in lines(c.sample).keys() {
            assert!(prove.contains_key(key), "{}: {key} is no call", c.suite);
        }
        let lost = lost(c.suite, c.text, c.sample);
        assert!(lost.is_empty(), "{}", lost.join("\n"));
    }
}

/// Under Sample a call reads its Sample line or its known gap's, every other its Prove line,
/// in the count file's order; and what counts as a lost build.
#[test]
fn a_sample_run_reads_the_count_file_with_its_own_lines_over_it() {
    let c = Counts {
        suite: "selftest",
        file: "",
        text: "a built truth pin=built -\nb built pin=built -\nc refused x\n",
        sample_file: "",
        sample: "b built pin=built owed=TraceMargin\n",
    };
    assert_eq!(
        c.under_sample(),
        "a built truth pin=built -\nb built pin=built owed=TraceMargin\nc refused x\n"
    );
    let now = "a built sampled pin=built owed=PinRetry\nb unsupported x pin=built\nc refused y\n";
    let lost = lost(c.suite, c.text, now);
    assert_eq!(lost.len(), 1, "{lost:?}");
    assert!(lost[0].contains("b lands `unsupported x pin=built`"));
    for (line, want) in [
        ("built MISSED pin=built owed=PinRetry", 1),
        ("differs sampled owed=PinRetry", 1),
        ("built sampled pin=built owed=PinRetry differs=1e-4", 1),
        ("blend_dropping built pin=built", 2),
        ("blend_dropping unsupported geom_net pin=built", 0),
        ("unsupported #3 blend_dropping geom_net rig=pass", 0),
        ("check-fails #3 blend_dropping LoopsCross PF1", 1),
        ("refused truth blend_too_large", 2),
        ("refused blend_too_large pin=built", 0),
    ] {
        assert_eq!(reach(line), want, "{line}");
    }
}
