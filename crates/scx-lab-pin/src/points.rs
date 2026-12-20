// Written for solidcorex. Apache-2.0.
//! The pin's side of test points (PF5896): the pin's recorded answer at each point of a case's
//! points file, taken and refreshed here (the lab itself never links the pin), and new points
//! made from what both kernels do.
//!
//! `scx-lab-pin points refresh CASE.rhai FILE.points --pin SHA` rebuilds each point on the
//! pinned solidcore and rewrites its pin answer and the file's pin commit (after a repin),
//! saying for each `truth` point (PF6093) how far the pin's new answer is from the truth, and
//! when it reaches it, that its docs/12 entry can be retired;
//! `scx-lab-pin points add CASE.rhai FILE.points NAME [k=v ...] [--note T] [--row PFxxxx]
//! [--signature S] [--mode M] --pin SHA` appends a point at the values (the rest at their
//! defaults), its expectation what scx does against the pin's answer;
//! `scx-lab-pin points twins CASE.rhai FILE.points [--write] [--owners FILE]` builds the NURBS
//! twin (PF5997: the same values, `nurbs` on) of every point that has none on both kernels,
//! prints each kernel's twin gate ([`scx_lab::points::twin_compare`]) and, with `--write`, adds
//! the twins after their points, every mismatch owned by a row from the owners file.

use scx_lab::Point;
use scx_lab::json::Json;
use scx_lab::points::{
    Agreement, Answer, Equivalence, Expect, Kernel, PointFile, Right, TWIN_SUFFIX, TestPoint,
    TwinDiff, TwinKnown, agreement, diff_dims, diff_text, new_point, scx_run, twin_base,
    twin_compare, twin_stands, twin_values,
};
use scx_lab::run::Mode;

use crate::side::{self, PinRun};

/// The pin's answer from its run: valid is rank 4, a check that failed or could not run 1,
/// not made 0; the volume and area are the pin's own, the counts those of its own record.
#[must_use]
pub fn answer_of_pin(p: &PinRun) -> Answer {
    Answer {
        rank: p.outcome.rank,
        outcome: p.outcome.name.clone(),
        not_made: p
            .not_made
            .as_ref()
            .map(|n| (n.node, n.kind.clone(), n.name.clone())),
        volume: p.volume.as_ref().and_then(|v| v.as_ref().ok().copied()),
        area: p.area.as_ref().and_then(|a| a.as_ref().ok().copied()),
        counts: p.counts,
    }
}

/// The pin's answer for the case `source` at `values` under `mode`: "Certify geometry" on for
/// Prove, off for Sample, as the lab's run compares them (PF5984, [`side::run_asked`]).
///
/// # Errors
///
/// The script's, at those values.
pub fn pin_answer(source: &str, values: &Point, mode: Mode) -> Result<Answer, String> {
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    Ok(answer_of_pin(&pin_run(&case, mode)))
}

/// The pin's run of `case` under `mode` ([`pin_answer`]).
fn pin_run(case: &scx_lab::Case, mode: Mode) -> PinRun {
    side::run_asked(case, crate::view::Asks::NONE, mode == Mode::Prove, &|| 0.0)
}

/// `file` with every point's pin answer rebuilt on the pin, and the file's pin commit `sha`.
/// Returns the file, a line per point saying whether its answer changed and per NURBS twin
/// whether the pin's twin gate stands against its recorded `twin pin` line (or its absence),
/// and whether every twin's does.
///
/// # Errors
///
/// A point's values not fitting the case.
pub fn refresh(
    source: &str,
    file: &PointFile,
    sha: &str,
) -> Result<(PointFile, Vec<String>, bool), String> {
    let mut out = file.clone();
    out.pin_commit = sha.to_string();
    let mut lines = Vec::new();
    let mut runs = std::collections::BTreeMap::new();
    for p in &mut out.points {
        let (answer, reach, body) =
            pin_with_reach(source, &p.values, p.mode).map_err(|e| format!("{}: {e}", p.name))?;
        lines.push(format!(
            "{} {}",
            p.name,
            if answer == p.pin {
                "unchanged"
            } else {
                "changed"
            }
        ));
        lines.extend(truth_line(p, &answer));
        p.pin = answer.clone();
        runs.insert(p.name.clone(), (answer, reach, body));
    }
    // each twin's pin gate against its recorded lines, as CI's check does scx's (t2 1220zzKC:
    // the pin's exceptions are rechecked here, not only when the twin is made)
    let mut stands = true;
    for p in &out.points {
        let Some(base) = twin_base(&out, p) else {
            continue;
        };
        let (Some((a0, r0, b0)), Some((a1, r1, b1))) = (runs.get(&base.name), runs.get(&p.name))
        else {
            continue;
        };
        let gate = twin_compare((a0, b0.as_ref()), (a1, b1.as_ref()), r0 + r1);
        match twin_stands(p, Kernel::Pin, &gate) {
            Ok(()) => lines.push(format!("{} twin pin stands", p.name)),
            Err(w) => {
                stands = false;
                lines.push(format!("{} twin pin: {w}", p.name));
            }
        }
    }
    Ok((out, lines, stands))
}

/// A truth point's line at refresh (PF6093): the pin's new answer against the truth, and the
/// time to retire its docs/12 entry once it reaches it (reported, never failed). `None` for a
/// point of another expectation.
#[must_use]
pub fn truth_line(p: &TestPoint, pin: &Answer) -> Option<String> {
    let Expect::Truth(t) = &p.expect else {
        return None;
    };
    Some(format!(
        "{} the pin {}{}",
        p.name,
        t.standing(pin),
        if t.reaches(pin) {
            format!(": it reaches the truth now; retire docs/12 {}", t.bug)
        } else {
            format!(" (docs/12 {} stands)", t.bug)
        }
    ))
}

/// A new point at `values`, built on both kernels.
///
/// # Errors
///
/// As [`new_point`]; a name already in the file.
#[allow(clippy::too_many_arguments)]
pub fn add(
    source: &str,
    file: &mut PointFile,
    name: &str,
    note: &str,
    row: Option<&str>,
    signature: Option<&str>,
    mode: Mode,
    values: &Point,
    known: bool,
) -> Result<TestPoint, String> {
    if file.get(name).is_some() {
        return Err(format!("point {name} is already in the file"));
    }
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    let pin = pin_answer(source, &case.point, mode)?;
    let p = new_point(
        source, name, note, row, signature, mode, values, &pin, known,
    )?;
    file.points.push(p.clone());
    Ok(p)
}

/// One point's NURBS twin as `twins` builds it (PF5997): both kernels at the point and at its
/// twin, and each kernel's twin gate ([`scx_lab::points::twin_compare`]).
#[derive(Debug, Clone)]
pub struct TwinRun {
    /// The twin's name: the point's and [`TWIN_SUFFIX`].
    pub name: String,
    /// The point it is the twin of.
    pub base: String,
    /// scx at the point and at the twin.
    pub scx: [Answer; 2],
    /// The pin at the point and at the twin.
    pub pin: [Answer; 2],
    /// scx's twin gate: its discrepancies.
    pub scx_gate: Vec<TwinDiff>,
    /// The pin's twin gate: its discrepancies.
    pub pin_gate: Vec<TwinDiff>,
    /// scx at the twin against the pin at the twin.
    pub agreement: Agreement,
}

impl TwinRun {
    /// The run as one JSON line's object.
    #[must_use]
    pub fn json(&self) -> Json {
        let gate = |g: &Vec<TwinDiff>| {
            if g.is_empty() {
                Json::from("same")
            } else {
                Json::from(diff_text(g).as_str())
            }
        };
        Json::obj()
            .with("twin", self.name.as_str())
            .with("base", self.base.as_str())
            .with("scx_off", self.scx[0].json())
            .with("scx_on", self.scx[1].json())
            .with("pin_off", self.pin[0].json())
            .with("pin_on", self.pin[1].json())
            .with("scx_gate", gate(&self.scx_gate))
            .with("pin_gate", gate(&self.pin_gate))
            .with(
                "scx_vs_pin_on",
                match &self.agreement {
                    Agreement::Match => "match".to_string(),
                    Agreement::Ahead => "ahead".to_string(),
                    Agreement::Differ(w) => w.clone(),
                },
            )
    }
}

/// The pin's answer, its body's tolerance (0 where none was made) and its body read into scx
/// (where it read).
fn pin_with_reach(
    source: &str,
    values: &Point,
    mode: Mode,
) -> Result<(Answer, f64, Option<scx_brep::Brep>), String> {
    let case = scx_lab::load(source, values).map_err(|e| e.to_string())?;
    let run = pin_run(&case, mode);
    let body = match &run.read {
        Some(side::Read::Opened(b)) => Some(b.clone()),
        _ => None,
    };
    Ok((answer_of_pin(&run), run.tolerance.unwrap_or(0.0), body))
}

/// The NURBS twin of `p` built on both kernels, with both twin gates.
///
/// # Errors
///
/// A point whose switch is not off; the script's, at either point.
pub fn twin_run(source: &str, p: &TestPoint) -> Result<TwinRun, String> {
    let values =
        twin_values(&p.values).ok_or_else(|| format!("{}: the NURBS switch is not off", p.name))?;
    let twin = TestPoint {
        values: values.clone(),
        ..p.clone()
    };
    let (s0, b0) = scx_run(source, p)?;
    let (s1, b1) = scx_run(source, &twin)?;
    let reach = b0.as_ref().map_or(0.0, scx_lab::pin::resolution)
        + b1.as_ref().map_or(0.0, scx_lab::pin::resolution);
    let scx_gate = twin_compare((&s0, b0.as_ref()), (&s1, b1.as_ref()), reach);
    let (p0, r0, q0) = pin_with_reach(source, &p.values, p.mode)?;
    let (p1, r1, q1) = pin_with_reach(source, &values, p.mode)?;
    // the pin's bodies as read into scx, compared by scx's sampling
    let pin_gate = twin_compare((&p0, q0.as_ref()), (&p1, q1.as_ref()), r0 + r1);
    let agreement = agreement(&s1, &p1);
    Ok(TwinRun {
        name: format!("{}{TWIN_SUFFIX}", p.name),
        base: p.name.clone(),
        scx: [s0, s1],
        pin: [p0, p1],
        scx_gate,
        pin_gate,
        agreement,
    })
}

/// What owns a twin's discrepancies, from `--owners`: per twin name and what, the owner of
/// a scx-against-pin difference (`expect`: its row), of each kernel's twin-gate discrepancy
/// (`scx`, `pin`: the owner and the side that is right, as `OWNER SIDE`), and the twin's
/// equivalence (`equivalence`: `required WHY` or `explained WHY`).
pub type Owners = std::collections::BTreeMap<(String, String), String>;

/// Reads an owners file: lines `TWIN expect OWNER`, `TWIN scx|pin OWNER SIDE` (SIDE
/// analytic, nurbs, both or undecided: the side that is right) and `TWIN equivalence
/// required|explained WHY`; `#` comments.
///
/// # Errors
///
/// A line not of that form.
pub fn parse_owners(text: &str) -> Result<Owners, String> {
    let mut out = Owners::new();
    for (i, l) in text.lines().enumerate() {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let w: Vec<&str> = l.splitn(3, ' ').collect();
        let ok = match w.as_slice() {
            [_, "expect", o] => !o.contains(' '),
            [_, "scx" | "pin", o] => o
                .split_once(' ')
                .is_some_and(|(_, side)| Right::from_word(side).is_some()),
            [_, "equivalence", rest] => {
                rest.starts_with("required ") || rest.starts_with("explained ")
            }
            _ => false,
        };
        let ([name, what, owner], true) = (w.as_slice(), ok) else {
            return Err(format!(
                "owners line {}: `TWIN expect OWNER`, `TWIN scx|pin OWNER \
                 analytic|nurbs|both|undecided` or `TWIN equivalence required|explained WHY`",
                i + 1
            ));
        };
        out.insert(
            ((*name).to_string(), (*what).to_string()),
            (*owner).to_string(),
        );
    }
    Ok(out)
}

/// The twin point `t` records, its mismatches owned by `owners`: its expectation scx's
/// answer at the twin against the pin's (a difference a known failure of its `expect`
/// owner), and a `twin` line per kernel whose gate fails.
///
/// # Errors
///
/// A mismatch with no owner.
pub fn twin_point(base: &TestPoint, t: &TwinRun, owners: &Owners) -> Result<TestPoint, String> {
    let owner = |what: &str| owners.get(&(t.name.clone(), what.to_string())).cloned();
    let no_owner = |what: &str, w: &str| {
        format!(
            "{}: {what} differs ({w}): give its owner (`{} {what} OWNER` in --owners)",
            t.name, t.name
        )
    };
    let row = owner("expect");
    let expect = match (&base.expect, &t.agreement) {
        // the twin is the same solid: the same derived truth, where scx builds it there too
        (Expect::Truth(truth), _) if truth.reaches(&t.scx[1]) => base.expect.clone(),
        // scx off the truth at the twin is its failure, whatever the pin does there
        (Expect::Truth(truth), _) => {
            if row.is_none() {
                return Err(no_owner(
                    "expect",
                    &format!("scx {} at the twin", truth.standing(&t.scx[1])),
                ));
            }
            Expect::Known(t.scx[1].clone())
        }
        (_, Agreement::Match) => Expect::Match,
        (_, Agreement::Ahead) => Expect::Ahead,
        (_, Agreement::Differ(w)) => {
            if row.is_none() {
                return Err(no_owner("expect", w));
            }
            Expect::Known(t.scx[1].clone())
        }
    };
    let mut twin_known = Vec::new();
    for (kernel, gate) in [(Kernel::Scx, &t.scx_gate), (Kernel::Pin, &t.pin_gate)] {
        if !gate.is_empty() {
            let o =
                owner(kernel.word()).ok_or_else(|| no_owner(kernel.word(), &diff_text(gate)))?;
            let (o, side) = o
                .split_once(' ')
                .ok_or_else(|| format!("{}: {} owner without its side", t.name, kernel.word()))?;
            twin_known.push(TwinKnown {
                kernel,
                owner: o.to_string(),
                dims: diff_dims(gate),
                right: Right::from_word(side).unwrap_or(Right::Undecided),
            });
        }
    }
    let equivalence = if twin_known.is_empty() {
        None
    } else {
        let e = owner("equivalence").ok_or_else(|| {
            format!(
                "{}: give its equivalence (`{} equivalence required|explained WHY` in --owners)",
                t.name, t.name
            )
        })?;
        let (k, why) = e.split_once(' ').unwrap_or((&e, ""));
        Some(Equivalence {
            required: k == "required",
            why: why.to_string(),
        })
    };
    let mut note = format!("NURBS twin of {}: {}", base.name, base.note);
    if note.len() > 400 {
        let mut cut = 397;
        while !note.is_char_boundary(cut) {
            cut -= 1;
        }
        note.truncate(cut);
        note.push_str("...");
    }
    Ok(TestPoint {
        name: t.name.clone(),
        note,
        row,
        signature: None,
        mode: base.mode,
        values: twin_values(&base.values).unwrap_or_else(|| base.values.clone()),
        pin: t.pin[1].clone(),
        expect,
        twin_known,
        equivalence,
    })
}

/// `file` with the NURBS twin of every point whose switch is off and whose twin is not in the
/// file yet, each placed after its point; with `write` false nothing is added. Returns the
/// file and each twin's run.
///
/// # Errors
///
/// A run's, or (writing) a mismatch with no owner.
pub fn twins(
    source: &str,
    file: &PointFile,
    owners: &Owners,
    write: bool,
) -> Result<(PointFile, Vec<TwinRun>), String> {
    let mut out = file.clone();
    let mut runs = Vec::new();
    for p in &file.points {
        let Some(values) = twin_values(&p.values) else {
            continue;
        };
        let have = file
            .points
            .iter()
            .any(|q| q.mode == p.mode && q.values == values);
        if have {
            continue;
        }
        let t = twin_run(source, p)?;
        if write {
            let point = twin_point(p, &t, owners)?;
            if out.get(&point.name).is_some() {
                return Err(format!("{}: the name is taken", point.name));
            }
            let at = out
                .points
                .iter()
                .position(|q| q.name == p.name)
                .map_or(out.points.len(), |i| i + 1);
            out.points.insert(at, point);
        }
        runs.push(t);
    }
    Ok((out, runs))
}

#[cfg(test)]
mod tests {
    use super::{Owners, TwinRun, truth_line, twin_point};
    use scx_lab::Point;
    use scx_lab::case::Value;
    use scx_lab::points::{Agreement, Answer, Expect, TestPoint, Truth};
    use scx_lab::run::Mode;

    fn clean(volume: f64) -> Answer {
        Answer {
            rank: 4,
            outcome: "clean".to_string(),
            not_made: None,
            volume: Some(volume),
            area: Some(100.0),
            counts: Some([6, 12, 8]),
        }
    }

    fn truth_point() -> TestPoint {
        let values: Point = [
            ("d".to_string(), Value::Num(4.0)),
            ("nurbs".to_string(), Value::Text("off".to_string())),
        ]
        .into();
        TestPoint {
            name: "rim".to_string(),
            note: "a note".to_string(),
            row: None,
            signature: None,
            mode: Mode::Sample,
            values,
            pin: clean(22859.578987),
            expect: Expect::Truth(Truth {
                volume: 22845.320087,
                tol: 2e-4,
                bug: "chamfer-held-at-feet-short-on-a-round".to_string(),
            }),
            twin_known: Vec::new(),
            equivalence: None,
        }
    }

    fn twin(scx_on: f64) -> TwinRun {
        TwinRun {
            name: "rim_nurbs".to_string(),
            base: "rim".to_string(),
            scx: [clean(22845.32018), clean(scx_on)],
            pin: [clean(22859.578987), clean(22859.578987)],
            scx_gate: Vec::new(),
            pin_gate: Vec::new(),
            agreement: Agreement::Differ("volume".to_string()),
        }
    }

    #[test]
    fn a_refresh_reports_the_pins_distance_from_a_truth_and_when_it_reaches_it() {
        let p = truth_point();
        let off = truth_line(&p, &clean(22859.578987)).unwrap_or_default();
        assert!(off.contains("rim the pin off by +14.258"), "{off}");
        assert!(
            off.contains("chamfer-held-at-feet-short-on-a-round stands"),
            "{off}"
        );
        let at = truth_line(&p, &clean(22845.32)).unwrap_or_default();
        assert!(
            at.contains("reaches the truth now; retire docs/12 chamfer-held"),
            "{at}"
        );
        let other = TestPoint {
            expect: Expect::Match,
            ..truth_point()
        };
        assert_eq!(truth_line(&other, &clean(1.0)), None);
    }

    #[test]
    fn a_truth_points_twin_keeps_the_truth_only_where_scx_builds_it_there() {
        let base = truth_point();
        let owners = Owners::new();
        // scx at the truth at the twin too: the same truth, whatever the pin does
        let t = twin_point(&base, &twin(22845.32005), &owners);
        assert_eq!(t.map(|p| p.expect), Ok(base.expect.clone()));
        // scx off it at the twin: a failure that needs its row
        let r = twin_point(&base, &twin(22850.0), &owners);
        assert!(r.is_err_and(|e| e.contains("give its owner")));
        let mut owners = Owners::new();
        owners.insert(
            ("rim_nurbs".to_string(), "expect".to_string()),
            "PF6093".to_string(),
        );
        let k = twin_point(&base, &twin(22850.0), &owners);
        assert_eq!(
            k.map(|p| (p.expect, p.row)),
            Ok((Expect::Known(clean(22850.0)), Some("PF6093".to_string())))
        );
    }
}
