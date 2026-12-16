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
//! `invalid` 1, `refuses` and `unmade` 0); A call with no line yet is taken as `held`, so a new
//! failure fails. `SCX_BLESS_FORM_TWIN=1` rewrites the files. CI runs the pass with the
//! rest of the differential suite; it reruns every built call twice over (base and twin).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};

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
pub fn full(body: &Brep) -> Result<(), String> {
    if body.faces().next().is_none() {
        return Ok(());
    }
    let doc = scx_brep::Document::with_resolution(body.resolution());
    let settings = crate::proofs::settings(u64::MAX).with_proofs(Proofs::Prove);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

/// The line of a call whose base run built `base` from `inputs`, with `run` the call on any
/// inputs (module docs). `None` where the base was not built.
pub fn judge(
    base: Result<Brep, String>,
    inputs: &[Brep],
    run: impl FnOnce(&[Brep]) -> Result<Brep, String>,
) -> Option<Line> {
    let base = base.ok()?;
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
    let twin = match guarded(|| run(&twin_inputs)) {
        Ok(b) => b,
        Err(e) => return Some(line(0, format!("refuses {e}"))),
    };
    let base_full = full(&base);
    let twin_full = guarded(|| full(&twin));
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
