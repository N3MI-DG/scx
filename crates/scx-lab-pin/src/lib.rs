// Written for solidcorex. Apache-2.0.
//! The case lab's solidcore comparison (PF5730): each case's script built on the pinned
//! solidcore as well as on scx, and the two reported side by side.
//!
//! The same script, at the same point, declares one recipe ([`scx_lab::Case`]); scx builds it
//! as the lab does ([`scx_lab::run`]) and the pin builds it through its application operations
//! ([`side`], which maps each host call onto the pin's API). For the shown shape the report gives,
//! per side: the outcome (made or not, and why by the kernel's own error name), the kernel's
//! validity check (scx's Full check; the pin's `Body::check`, every test), the volume, the face,
//! edge and vertex counts and the faces by surface kind. Then the two bodies are compared as the
//! lab compares a rebuild with a pinned body ([`scx_lab::pin::compare`], no allowance: edge by
//! edge within the two bodies' resolutions summed), the pin's body read into scx through its
//! `SCBREP05` record. One word sums a point up ([`Standing`]), the column a sweep sorts on.
//!
//! This crate links the pin, so it is its own workspace like `scx-pin-record` (`.scx-pin`,
//! `cargo xtask link-pin`); nothing depends on it, and neither scx-lab, its CI job nor the
//! browser build ever reach the pin. A viewer shows the pin's side by reading this crate's JSON
//! (written natively), never by linking it.
//!
//! # JSON (one object per point, keys sorted, no clock)
//!
//! ```text
//! case        the case's name
//! params      the point's values
//! mode        the scx proof mode ("prove" | "sample"); the pin has one behaviour
//! scx         scx-lab's mode object (outcome, rank, findings, volume, faces/edges/vertices,
//!             surfaces, owed, warnings, not_made {node, kind, name}, ...)
//! pin         { outcome: "valid" | "invalid" | <error name>, rank: 4 | 1 | 0,
//!               not_made: {node, kind: "pin" | "refused", name} | null,
//!               valid: bool | null, failures, failed_tests: [n...], check_error,
//!               volume, volume_error, faces, edges, vertices, surfaces: {kind: n},
//!               tolerance, read: "opened" | <why the body did not read into scx> | null }
//! diff        null unless both bodies are there: scx-lab's comparison object with scx's body
//!             recorded and the pin's current (verdict "holds" | "fails" | "inconclusive",
//!             counts [[scx f, e, v], [pin f, e, v]], surfaces [scx, pin], moved / extra /
//!             unresolved: [{edge: scx edge id, nearest: pin edge id, ...}]; extra lists pin
//!             edges with scx's nearest), or {"error": ...}
//! volume_gap  |scx volume - pin volume| where both are measured
//! pin_vs_scx  the standing ([`Standing::name`])
//! bodies      only when asked: {scx, pin}, each scx-record's text record (the ids the diff names)
//! ```

pub mod side;

use scx_brep::Brep;
use scx_lab::case::Case;
use scx_lab::json::Json;
use scx_lab::pin::{Allowance, Comparison, Verdict, compare};
use scx_lab::run::{self, Mode, PointReport, point_json};

use crate::side::{PinRun, Read};

/// Where scx and the pin stand at a point, the sweep column: what was made first, then the
/// validity checks, then the bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Standing {
    /// Both made, both valid or both not, and the bodies compare as a pinned body does.
    Agree,
    /// Neither made it.
    Neither,
    /// scx made it, the pin did not.
    ScxOnly,
    /// The pin made it, scx did not.
    PinOnly,
    /// One kernel's check passes and the other's fails.
    Validity,
    /// Both made, the pin's body did not read into scx: no body comparison.
    PinUnread,
    /// Every edge of each body is proved within reach of one of the other's, one to one, and
    /// the counts are equal, but a face's surface kind differs: most often the pin's blend face,
    /// which its record carries with a NURBS form that scx reads as a NURBS surface.
    KindsDiffer,
    /// The bodies differ: an edge proved apart, an edge with no partner, or counts that differ.
    BodiesDiffer,
    /// The comparison did not decide.
    BodiesUndecided,
}

impl Standing {
    /// Every standing, in order.
    pub const ALL: [Self; 9] = [
        Self::Agree,
        Self::Neither,
        Self::ScxOnly,
        Self::PinOnly,
        Self::Validity,
        Self::PinUnread,
        Self::KindsDiffer,
        Self::BodiesDiffer,
        Self::BodiesUndecided,
    ];

    /// Its name in reports.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Agree => "agree",
            Self::Neither => "neither",
            Self::ScxOnly => "scx_only",
            Self::PinOnly => "pin_only",
            Self::Validity => "validity",
            Self::PinUnread => "pin_unread",
            Self::KindsDiffer => "kinds_differ",
            Self::BodiesDiffer => "bodies_differ",
            Self::BodiesUndecided => "bodies_undecided",
        }
    }

    /// The standing of a point: scx's rank (0 not made, 1 invalid, 2 and up made and valid),
    /// the pin's (0, 1, 4 likewise), and the bodies' comparison where both were compared
    /// (`None` where the pin's body did not read into scx, `Some(None)` where the comparison
    /// could not run).
    #[must_use]
    pub fn of(scx_rank: u8, pin_rank: u8, diff: Option<Option<&Comparison>>) -> Self {
        match (scx_rank > 0, pin_rank > 0) {
            (false, false) => return Self::Neither,
            (true, false) => return Self::ScxOnly,
            (false, true) => return Self::PinOnly,
            (true, true) => {}
        }
        if (scx_rank > 1) != (pin_rank > 1) {
            return Self::Validity;
        }
        match diff {
            None => Self::PinUnread,
            Some(None) => Self::BodiesUndecided,
            Some(Some(c)) => match c.verdict {
                Verdict::Holds => Self::Agree,
                Verdict::Inconclusive => Self::BodiesUndecided,
                Verdict::Fails
                    if c.moved.is_empty()
                        && c.extra.is_empty()
                        && c.unresolved.is_empty()
                        && c.counts[0] == c.counts[1] =>
                {
                    Self::KindsDiffer
                }
                Verdict::Fails => Self::BodiesDiffer,
            },
        }
    }
}

/// A point built on both kernels.
#[derive(Debug, Clone)]
pub struct SideBySide {
    /// The scx side: the lab's report, one mode.
    pub scx: PointReport,
    /// scx's shown body, where made.
    pub scx_body: Option<Brep>,
    /// The pin's side.
    pub pin: PinRun,
    /// The bodies compared (scx's recorded, the pin's current), where both are there.
    pub diff: Option<Result<Comparison, String>>,
    /// Where the two stand.
    pub standing: Standing,
}

/// Builds `case` on scx under `mode` and on the pin, and compares them.
///
/// scx's shown body is built a second time for the comparison (the lab's report does not keep
/// it): a lab tool's cost, twice scx's build per point.
#[must_use]
pub fn compare_case(case: &Case, mode: Mode) -> SideBySide {
    let scx = run::run(case, &[mode]);
    let scx_rank = scx.modes.first().map_or(0, |m| m.outcome.rank);
    let scx_body = if scx_rank > 0 {
        run::shown_body(case, mode).ok()
    } else {
        None
    };
    let pin = side::run(case);
    let diff = match (&scx_body, &pin.read) {
        (Some(s), Some(Read::Opened(p))) => Some(compare(s, p, Allowance::NONE).map_err(|e| e.0)),
        _ => None,
    };
    let standing = Standing::of(
        scx_rank,
        pin.outcome.rank,
        diff.as_ref().map(|d| d.as_ref().ok()),
    );
    SideBySide {
        scx,
        scx_body,
        pin,
        diff,
        standing,
    }
}

/// [`compare_case`] of `source` at `point`.
///
/// # Errors
///
/// The script's, at that point.
pub fn compare_point(
    source: &str,
    point: &scx_lab::Point,
    mode: Mode,
) -> Result<SideBySide, scx_lab::ScriptError> {
    Ok(compare_case(&scx_lab::load(source, point)?, mode))
}

fn pin_json(p: &PinRun) -> Json {
    let surfaces = p
        .surfaces
        .iter()
        .map(|(k, v)| (k.clone(), Json::from(*v)))
        .collect::<std::collections::BTreeMap<_, _>>();
    let read = p.read.as_ref().map(|r| match r {
        Read::Opened(_) => "opened".to_string(),
        Read::Refused(why) => why.clone(),
    });
    let mut j = Json::obj()
        .with("outcome", p.outcome.name.as_str())
        .with("rank", u64::from(p.outcome.rank))
        .with("valid", p.validity.as_ref().map(|v| v.failures == 0))
        .with("failures", p.validity.as_ref().map(|v| v.failures))
        .with(
            "failed_tests",
            p.validity
                .as_ref()
                .map(|v| v.tests.iter().map(|&t| u64::from(t)).collect::<Vec<_>>()),
        )
        .with("check_error", p.check_error.clone())
        .with(
            "volume",
            p.volume.as_ref().and_then(|v| v.as_ref().ok().copied()),
        )
        .with(
            "volume_error",
            p.volume.as_ref().and_then(|v| v.as_ref().err().cloned()),
        )
        .with("surfaces", surfaces)
        .with("tolerance", p.tolerance)
        .with("read", read)
        .with(
            "not_made",
            p.not_made.as_ref().map(|n| {
                Json::obj()
                    .with("node", n.node)
                    .with("kind", n.kind.as_str())
                    .with("name", n.name.as_str())
            }),
        );
    if let Some([f, e, v]) = p.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    j
}

impl SideBySide {
    /// The scx mode's volume.
    fn scx_volume(&self) -> Option<f64> {
        self.scx.modes.first().and_then(|m| m.volume).map(|v| v.0)
    }

    /// The point as one stable JSON object (module docs), the two bodies' records with it when
    /// `bodies`.
    #[must_use]
    pub fn json(&self, bodies: bool) -> Json {
        let scx = self
            .scx
            .json()
            .get("modes")
            .and_then(|m| match m {
                Json::Arr(a) => a.first().cloned(),
                _ => None,
            })
            .unwrap_or(Json::Null);
        let diff = self.diff.as_ref().map(|d| match d {
            Ok(c) => c.json(),
            Err(e) => Json::obj().with("error", e.as_str()),
        });
        let pin_volume = self
            .pin
            .volume
            .as_ref()
            .and_then(|v| v.as_ref().ok().copied());
        let gap = self
            .scx_volume()
            .zip(pin_volume)
            .map(|(a, b)| (a - b).abs());
        let mode = self.scx.modes.first().map_or("", |m| m.mode.name());
        let mut j = Json::obj()
            .with("case", self.scx.case.name.as_str())
            .with("params", point_json(&self.scx.case.point))
            .with("mode", mode)
            .with("scx", scx)
            .with("pin", pin_json(&self.pin))
            .with("diff", diff)
            .with("volume_gap", gap)
            .with("pin_vs_scx", self.standing.name());
        if bodies {
            let text = |b: Option<&Brep>| {
                b.map(|b| scx_record::write_text(b).unwrap_or_else(|e| format!("unwritten: {e:?}")))
            };
            let pin = match &self.pin.read {
                Some(Read::Opened(b)) => Some(b),
                _ => None,
            };
            j = j.with(
                "bodies",
                Json::obj()
                    .with("scx", text(self.scx_body.as_ref()))
                    .with("pin", text(pin)),
            );
        }
        j
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use scx_lab::pin::{Allowance, Comparison, EdgeDiff, Verdict};

    use super::Standing;

    fn comparison(verdict: Verdict, moved: usize, counts: [[usize; 3]; 2]) -> Comparison {
        let kinds = |k: &str| BTreeMap::from([(k.to_string(), 1)]);
        Comparison {
            verdict,
            resolutions: [1e-5; 2],
            allowance: Allowance::NONE,
            reach: 2e-5,
            counts,
            surfaces: [kinds("procedural"), kinds("nurbs")],
            moved: (0..moved)
                .map(|e| EdgeDiff {
                    edge: e as u32,
                    nearest: None,
                    distance: 1.0,
                    apart: None,
                })
                .collect(),
            extra: Vec::new(),
            unresolved: Vec::new(),
            worst: 0.0,
            work: 0,
        }
    }

    #[test]
    fn made_first_then_validity_then_bodies() {
        let same = [[1, 2, 3]; 2];
        let holds = comparison(Verdict::Holds, 0, same);
        let h = Some(Some(&holds));
        assert_eq!(Standing::of(0, 0, None), Standing::Neither);
        assert_eq!(Standing::of(4, 0, None), Standing::ScxOnly);
        assert_eq!(Standing::of(0, 4, None), Standing::PinOnly);
        // a check failing on one side outranks the bodies
        assert_eq!(Standing::of(1, 4, h), Standing::Validity);
        assert_eq!(Standing::of(3, 1, h), Standing::Validity);
        // scx's warned and differs ranks are made and valid, as the pin's valid is
        assert_eq!(Standing::of(3, 4, h), Standing::Agree);
        assert_eq!(Standing::of(2, 4, h), Standing::Agree);
        assert_eq!(Standing::of(1, 1, h), Standing::Agree);
        assert_eq!(Standing::of(4, 4, None), Standing::PinUnread);
        assert_eq!(Standing::of(4, 4, Some(None)), Standing::BodiesUndecided);
        let open = comparison(Verdict::Inconclusive, 0, same);
        assert_eq!(
            Standing::of(4, 4, Some(Some(&open))),
            Standing::BodiesUndecided
        );
        // every edge paired, the counts equal: only a kind differs
        let kinds = comparison(Verdict::Fails, 0, same);
        assert_eq!(
            Standing::of(4, 4, Some(Some(&kinds))),
            Standing::KindsDiffer
        );
        // an edge apart, or counts that differ, is a body that differs
        let moved = comparison(Verdict::Fails, 1, same);
        assert_eq!(
            Standing::of(4, 4, Some(Some(&moved))),
            Standing::BodiesDiffer
        );
        let counts = comparison(Verdict::Fails, 0, [[1, 2, 3], [1, 3, 4]]);
        assert_eq!(
            Standing::of(4, 4, Some(Some(&counts))),
            Standing::BodiesDiffer
        );
        let names: std::collections::BTreeSet<_> = Standing::ALL.iter().map(|s| s.name()).collect();
        assert_eq!(names.len(), Standing::ALL.len());
    }
}
