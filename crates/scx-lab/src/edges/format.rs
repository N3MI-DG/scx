// Written for solidcorex. Apache-2.0.
//! The one place a sweep's proposal is written as JSON (the triage inbox's report, PF5894, and
//! the test point's fields, PF5896): every field name and shape is here, so aligning with
//! either format is an edit of this file (and of [`super::signature`], which makes the
//! signature text) and nothing else.

use super::report::{Moves, fnv};
use super::{Line, Sample};
use crate::case::Value;
use crate::json::Json;

/// What a proposal is made from.
pub struct Proposal<'a> {
    /// The case's name.
    pub case: &'a str,
    /// The run (its tag and script hash).
    pub run: &'a str,
    /// The proof mode scx was built under.
    pub mode: &'a str,
    /// The pin the answers come from.
    pub pin: &'a str,
    /// The failure signature.
    pub signature: &'a str,
    /// The fine signature of the first sample seen.
    pub fine: &'a str,
    /// Scans it appears in.
    pub scans: usize,
    /// Its regions.
    pub regions: usize,
    /// Its edges.
    pub edges: usize,
    /// How its edges move with each parameter.
    pub depends: &'a std::collections::BTreeMap<String, Moves>,
    /// The points: both sides of edges, an interior ([`point`]).
    pub points: Vec<Json>,
}

/// One proposed point: its role, every parameter's value, and what was found there.
#[must_use]
pub fn point(role: &str, l: &Line, x: f64, s: &Sample) -> Json {
    let mut p = l.point.clone();
    p.insert(l.axis.clone(), Value::Num(x));
    Json::obj()
        .with("role", role)
        .with("params", crate::run::point_json(&p))
        .with("failure", s.failure.as_str())
        .with("fine", s.fine.as_str())
        .with("note", s.note.clone())
}

/// A proposal as the inbox's JSON (`source` "sweep"; the id is stable for a case and
/// signature, so a second run files the same one).
#[must_use]
pub fn proposal(p: &Proposal<'_>) -> Json {
    let depends = Json::Obj(
        p.depends
            .iter()
            .map(|(k, m)| {
                (
                    k.clone(),
                    Json::obj()
                        .with("verdict", m.word())
                        .with("fixed", m.fixed)
                        .with("moved", m.moved)
                        .with("presence", m.presence)
                        .with("shift", m.shift),
                )
            })
            .collect(),
    );
    Json::obj()
        .with("source", "sweep")
        .with("id", format!("sweep-{}-{}", p.case, fnv(p.signature)))
        .with("case", p.case)
        .with("run", p.run)
        .with("mode", p.mode)
        .with("pin", p.pin)
        .with("signature", p.signature)
        .with("fine_example", p.fine)
        .with("scans", p.scans)
        .with("regions", p.regions)
        .with("edges", p.edges)
        .with("depends", depends)
        .with("points", p.points.clone())
}
