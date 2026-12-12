// Written for solidcorex. Apache-2.0.
//! The Full check of a body read from a text record, as an app's save asks it (row PF3162):
//! `SCX_CHECK_RECORD=<path> cargo nextest run -p scx-check check_record:: --run-ignored only`.
//! A cost harness, not a truth: it prints the findings and the work spent, so two builds can
//! be compared on the same record (`SCX_CHECK_LOAD_ONLY=1` reads the record and stops, for
//! the load's share of a count). Ignored: the records are an app's, not kept here.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::print_stdout,
    clippy::print_stderr
)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::Scope;
use scx_num::budget::Stop;

/// The record at `SCX_CHECK_RECORD`, checked at [`Scope::Full`] with the app's settings: a
/// budget of `2^30`, proofs deferred.
#[test]
#[ignore = "needs SCX_CHECK_RECORD, an app's body record"]
fn full_check_of_record() {
    let path = std::env::var("SCX_CHECK_RECORD").expect("SCX_CHECK_RECORD");
    let text = std::fs::read_to_string(&path).unwrap();
    let doc = Document::default();
    let body = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
    if std::env::var_os("SCX_CHECK_LOAD_ONLY").is_some() {
        println!("loaded {} faces", body.faces().count());
        return;
    }
    let settings = Settings::new()
        .with_budget(1 << 30)
        .with_proofs(Proofs::Defer);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    println!("faces {}", body.faces().count());
    println!("spent {:?}", found.spent);
    for f in &found.list {
        println!("finding {f:?}");
    }
    for u in &found.undecided {
        println!("undecided {u:?}");
    }
}
