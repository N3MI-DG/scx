// Written for solidcorex. Apache-2.0.
//! The outcome signature of a point (PF5894's idea: what stands out about an outcome, so many
//! parameter values with one cause group together): the case, the failing operation, each
//! kernel's outcome kind and refusal or failure name, which kernel is wrong, and whether the
//! volumes agree. Read from the line `scx-lab-pin run` writes.
//!
//! Two grains. The failure grain ([`Signature::failure`]) is what an edge is found on: every
//! point both kernels build, check clean and give one volume for is `agree`, however the
//! bodies' faces are split or which sampling debt (`Owed`) the build named. The fine grain
//! ([`Signature::fine`]) adds those (outcome, owed tags, counts, surface kinds, the bodies'
//! standing), for a person reading what changed inside a region.

use crate::json::Json;

/// A point's signature at both grains.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Signature {
    /// The failure grain: `agree` or what is wrong.
    pub failure: String,
    /// The fine grain: the failure grain and the details of the outcome.
    pub fine: String,
}

/// The signature of a point the script itself refuses (outside the case's own domain, such as
/// a box wider than the sphere): numbers in the script's message are dropped so every such
/// point shares one.
#[must_use]
pub fn domain(message: &str) -> Signature {
    let mut out = String::new();
    let mut digits = false;
    for c in message.chars() {
        if c.is_ascii_digit() || c == '.' && digits {
            if !digits {
                out.push('#');
            }
            digits = true;
        } else {
            digits = false;
            out.push(c);
        }
    }
    let s = format!("domain:{}", out.trim());
    Signature {
        failure: s.clone(),
        fine: s,
    }
}

/// The signature of a point whose evaluation itself failed (a crash the harness caught).
#[must_use]
pub fn eval_error(message: &str) -> Signature {
    let s = format!(
        "eval_error:{}",
        domain(message).failure.trim_start_matches("domain:")
    );
    Signature {
        failure: s.clone(),
        fine: s,
    }
}

/// One kernel's side: whether it made a valid body, and what it names.
struct Side {
    /// `ok`, or `refused:KIND:NAME` or `invalid:WHAT`.
    class: String,
    /// The failing node, where it was a refusal.
    node: Option<usize>,
    ok: bool,
}

fn names(j: Option<&Json>) -> String {
    let mut v: Vec<String> = j
        .map_or(&[][..], Json::items)
        .iter()
        .map(|x| {
            x.text()
                .map(str::to_string)
                .or_else(|| x.count().map(|n| n.to_string()))
                .unwrap_or_default()
        })
        .collect();
    v.sort();
    v.dedup();
    v.join("+")
}

fn refusal(j: Option<&Json>) -> Option<(String, Option<usize>)> {
    let n = j?;
    if matches!(n, Json::Null) {
        return None;
    }
    let kind = n.get("kind").and_then(Json::text).unwrap_or("?");
    let name = n.get("name").and_then(Json::text).unwrap_or("?");
    Some((
        format!("refused:{kind}:{name}"),
        n.get("node").and_then(Json::count),
    ))
}

fn scx_side(scx: &Json) -> Side {
    if let Some((class, node)) = refusal(scx.get("not_made")) {
        return Side {
            class,
            node,
            ok: false,
        };
    }
    let findings = names(scx.get("findings"));
    let undecided = scx.get("undecided").and_then(Json::count).unwrap_or(0);
    let mut bad = Vec::new();
    if !findings.is_empty() {
        bad.push(findings);
    }
    if undecided > 0 {
        bad.push("undecided".to_string());
    }
    if bad.is_empty() {
        Side {
            class: "ok".to_string(),
            node: None,
            ok: true,
        }
    } else {
        Side {
            class: format!("invalid:{}", bad.join("+")),
            node: None,
            ok: false,
        }
    }
}

fn pin_side(pin: &Json) -> Side {
    if let Some((class, node)) = refusal(pin.get("not_made")) {
        return Side {
            class,
            node,
            ok: false,
        };
    }
    if let Some(e) = pin.get("check_error").and_then(Json::text) {
        return Side {
            class: format!("invalid:check_error:{e}"),
            node: None,
            ok: false,
        };
    }
    let valid = pin.get("valid").and_then(Json::boolean).unwrap_or(false);
    if valid {
        Side {
            class: "ok".to_string(),
            node: None,
            ok: true,
        }
    } else {
        let tests = names(pin.get("failed_tests"));
        Side {
            class: format!("invalid:tests{tests}"),
            node: None,
            ok: false,
        }
    }
}

/// Whether two volumes agree: within ten times scx's own error estimate and a relative 1e-9
/// (the pin is asked for its volume to 1e-10 relative).
fn volumes_agree(scx: &Json, pin: &Json) -> Option<bool> {
    let a = scx.get("volume").and_then(Json::num)?;
    let b = pin.get("volume").and_then(Json::num)?;
    let err = scx.get("volume_error").and_then(Json::num).unwrap_or(0.0);
    Some((a - b).abs() <= 10.0 * err + 1e-9 * a.abs().max(b.abs()))
}

/// The signature of one point's line (`scx-lab-pin run`'s JSON).
#[must_use]
pub fn of(line: &Json) -> Signature {
    let case = line.get("case").and_then(Json::text).unwrap_or("?");
    let (Some(scx), Some(pin)) = (line.get("scx"), line.get("pin")) else {
        return eval_error("line without both sides");
    };
    let (s, p) = (scx_side(scx), pin_side(pin));
    let volumes = if s.ok && p.ok {
        volumes_agree(scx, pin)
    } else {
        None
    };
    let wrong = match (s.ok, p.ok, volumes) {
        (true, true, Some(false)) => "volume",
        (true, true, _) => "none",
        (false, true, _) => "scx",
        (true, false, _) => "pin",
        (false, false, _) => "both",
    };
    if wrong == "none" {
        let fine = format!(
            "agree|scx={}/{}|owed={}|{}|pin={}|{}",
            scx.get("outcome").and_then(Json::text).unwrap_or("?"),
            counts(scx),
            names(scx.get("owed")),
            line.get("pin_vs_scx").and_then(Json::text).unwrap_or("?"),
            counts(pin),
            kinds(scx.get("surfaces")),
        );
        return Signature {
            failure: "agree".to_string(),
            fine,
        };
    }
    let op = s
        .node
        .or(p.node)
        .map_or_else(|| "-".to_string(), |n| n.to_string());
    let vol = match volumes {
        Some(false) => "|volumes=differ",
        _ => "",
    };
    let failure = format!(
        "{case}|op={op}|scx={}|pin={}|wrong={wrong}{vol}",
        s.class, p.class
    );
    let fine = format!(
        "{failure}|scx_outcome={}|owed={}|{}",
        scx.get("outcome").and_then(Json::text).unwrap_or("?"),
        names(scx.get("owed")),
        line.get("pin_vs_scx").and_then(Json::text).unwrap_or("?"),
    );
    Signature { failure, fine }
}

fn counts(side: &Json) -> String {
    let n = |k: &str| {
        side.get(k)
            .and_then(Json::count)
            .map_or_else(|| "-".into(), |v| v.to_string())
    };
    format!("{}f{}e", n("faces"), n("edges"))
}

fn kinds(j: Option<&Json>) -> String {
    match j {
        Some(Json::Obj(m)) => m
            .iter()
            .map(|(k, v)| format!("{k}{}", v.count().unwrap_or(0)))
            .collect::<Vec<_>>()
            .join(","),
        _ => String::new(),
    }
}
