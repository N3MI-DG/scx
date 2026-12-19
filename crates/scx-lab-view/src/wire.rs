// Written for solidcorex. Apache-2.0.
//! The messages between the page and its check worker (the browser's Web Worker runs the
//! check off the page's thread, D77): a check asked, and the report it gave. Lines of
//! tab-separated fields, a tab, newline or backslash in a field escaped; numbers as their
//! bits, so a report reads back exactly as it was written.

use std::fmt::Write as _;

use scx_lab::run::{ModeReport, NotMade, Outcome, Scope};
use scx_lab::{Mode, Point, Value};

/// A check asked of the worker: the request's number, the scope, the case (by its index in
/// [`crate::CASES`]), the mode and the point.
#[derive(Debug, Clone, PartialEq)]
pub struct Ask {
    /// The request's number.
    pub seq: u64,
    /// The check's scope: [`Scope::Feature`] after each edit, [`Scope::Full`] on the button.
    pub scope: Scope,
    /// The case's index in [`crate::CASES`].
    pub case: usize,
    /// The proof mode.
    pub mode: Mode,
    /// The parameters' values.
    pub point: Point,
}

/// What the worker says once it listens: a message posted to it before that is lost (its
/// program is still loading).
pub const READY: &str = "ready";

/// The scope's name on the wire and in the viewer.
pub fn scope_name(scope: Scope) -> &'static str {
    match scope {
        Scope::Full => "full",
        _ => "feature",
    }
}

fn scope_named(name: &str) -> Option<Scope> {
    match name {
        "full" => Some(Scope::Full),
        "feature" => Some(Scope::Feature),
        _ => None,
    }
}

fn esc(s: &str) -> String {
    s.replace('\\', "\\\\")
        .replace('\t', "\\t")
        .replace('\n', "\\n")
}

fn unesc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == '\\' {
            match chars.next() {
                Some('t') => out.push('\t'),
                Some('n') => out.push('\n'),
                Some(o) => out.push(o),
                None => {}
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn num(x: f64) -> String {
    format!("{:x}", x.to_bits())
}

fn num_of(s: &str) -> Option<f64> {
    u64::from_str_radix(s, 16).ok().map(f64::from_bits)
}

/// The ask as a message.
pub fn ask_text(a: &Ask) -> String {
    let mut s = format!(
        "ask\t{}\t{}\t{}\t{}\n",
        a.seq,
        scope_name(a.scope),
        a.case,
        a.mode.name()
    );
    for (k, v) in &a.point {
        match v {
            Value::Num(x) => _ = writeln!(s, "n\t{}\t{}", esc(k), num(*x)),
            Value::Text(t) => _ = writeln!(s, "t\t{}\t{}", esc(k), esc(t)),
        }
    }
    s
}

/// The ask a message carries.
pub fn ask_of(text: &str) -> Option<Ask> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next()?.split('\t').collect();
    let [tag, seq, scope, case, mode] = head.as_slice() else {
        return None;
    };
    (*tag == "ask").then_some(())?;
    let mut point = Point::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        match f.as_slice() {
            ["n", k, x] => point.insert(unesc(k), Value::Num(num_of(x)?)),
            ["t", k, t] => point.insert(unesc(k), Value::Text(unesc(t))),
            _ => return None,
        };
    }
    Some(Ask {
        seq: seq.parse().ok()?,
        scope: scope_named(scope)?,
        case: case.parse().ok()?,
        mode: Mode::named(mode)?,
        point,
    })
}

/// A report as a message, for the request `seq` checked at `scope`.
pub fn report_text(seq: u64, scope: Scope, r: &ModeReport) -> String {
    let mut s = format!("report\t{seq}\t{}\t{}\n", scope_name(scope), r.mode.name());
    _ = writeln!(s, "outcome\t{}\t{}", r.outcome.rank, esc(&r.outcome.name));
    if let Some(n) = &r.not_made {
        _ = writeln!(
            s,
            "not_made\t{}\t{}\t{}",
            n.node,
            esc(&n.kind),
            esc(&n.name)
        );
    }
    _ = writeln!(s, "undecided\t{}\nwork\t{}", r.undecided, r.work);
    if let Some((v, e)) = r.volume {
        _ = writeln!(s, "volume\t{}\t{}", num(v), num(e));
    }
    if let Some([f, e, v]) = r.counts {
        _ = writeln!(s, "counts\t{f}\t{e}\t{v}");
    }
    for (k, n) in &r.surfaces {
        _ = writeln!(s, "surface\t{}\t{n}", esc(k));
    }
    for (tag, list) in [
        ("finding", &r.findings),
        ("owed", &r.owed),
        ("warning", &r.warnings),
        ("unmet", &r.unmet),
    ] {
        for x in list {
            _ = writeln!(s, "{tag}\t{}", esc(x));
        }
    }
    s
}

/// The request number, scope and report a message carries.
pub fn report_of(text: &str) -> Option<(u64, Scope, ModeReport)> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next()?.split('\t').collect();
    let [tag, seq, scope, mode] = head.as_slice() else {
        return None;
    };
    (*tag == "report").then_some(())?;
    let mut r = ModeReport {
        mode: Mode::named(mode)?,
        outcome: Outcome {
            rank: 0,
            name: String::new(),
        },
        not_made: None,
        findings: Vec::new(),
        undecided: 0,
        volume: None,
        counts: None,
        surfaces: std::collections::BTreeMap::new(),
        owed: Vec::new(),
        warnings: Vec::new(),
        unmet: Vec::new(),
        work: 0,
    };
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        match f.as_slice() {
            ["outcome", rank, name] => {
                r.outcome = Outcome {
                    rank: rank.parse().ok()?,
                    name: unesc(name),
                };
            }
            ["not_made", node, kind, name] => {
                r.not_made = Some(NotMade {
                    node: node.parse().ok()?,
                    kind: unesc(kind),
                    name: unesc(name),
                });
            }
            ["undecided", n] => r.undecided = n.parse().ok()?,
            ["work", n] => r.work = n.parse().ok()?,
            ["volume", v, e] => r.volume = Some((num_of(v)?, num_of(e)?)),
            ["counts", f, e, v] => {
                r.counts = Some([f.parse().ok()?, e.parse().ok()?, v.parse().ok()?]);
            }
            ["surface", k, n] => {
                r.surfaces.insert(unesc(k), n.parse().ok()?);
            }
            ["finding", x] => r.findings.push(unesc(x)),
            ["owed", x] => r.owed.push(unesc(x)),
            ["warning", x] => r.warnings.push(unesc(x)),
            ["unmet", x] => r.unmet.push(unesc(x)),
            _ => return None,
        }
    }
    Some((seq.parse().ok()?, scope_named(scope)?, r))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_ask_and_a_report_read_back_as_written() {
        let mut point = Point::new();
        point.insert("fillet".into(), Value::Num(0.1 + 0.2));
        point.insert("cross\tx".into(), Value::Text("corner\\n".into()));
        let a = Ask {
            seq: 7,
            scope: Scope::Feature,
            case: 1,
            mode: Mode::Prove,
            point,
        };
        assert_eq!(ask_of(&ask_text(&a)), Some(a));
        let mut surfaces = std::collections::BTreeMap::new();
        surfaces.insert("sphere".to_string(), 1);
        let r = ModeReport {
            mode: Mode::Sample,
            outcome: Outcome {
                rank: 0,
                name: "blend_trim".into(),
            },
            not_made: Some(NotMade {
                node: 3,
                kind: "defect".into(),
                name: "blend_trim".into(),
            }),
            findings: vec!["gap".into(), "a\nb".into()],
            undecided: 2,
            volume: Some((1.0 / 3.0, 1e-12)),
            counts: Some([6, 14, 9]),
            surfaces,
            owed: vec!["cross_pairs".into()],
            warnings: Vec::new(),
            unmet: vec!["3: 5 faces, expected 6".into()],
            work: 7066,
        };
        let back = report_of(&report_text(9, Scope::Full, &r));
        assert_eq!(back, Some((9, Scope::Full, r)));
    }
}
