// Written for solidcorex. Apache-2.0.
//! `variable_fillets` (PF6354): a round's radius law in the lab, and the closed-form rails gate.
//! The simple cases of user cases 40 and 41: one box edge rounded with a constant law (the
//! constant round's volume in closed form), with case 41's 2 -> 3 -> 2 law (its rails at the
//! law), the same law on a half-cylinder's arc in one edge or two, and a gate that must fail.

use core::f64::consts::PI;

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/variable_fillets.rhai");

fn at(values: &[(&str, Value)]) -> Point {
    values
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn text(s: &str) -> Value {
    Value::Text(s.into())
}

/// scx's Sample run of the case at `values`.
fn sample(values: &[(&str, Value)]) -> Option<ModeReport> {
    let case = load(CASE, &at(values)).ok()?;
    run(&case, &[Mode::Sample]).modes.into_iter().next()
}

/// Built clean, every expectation (the rails gate among them) met; checks Sample owes are not
/// a fault.
fn clean(m: Option<&ModeReport>) -> bool {
    m.is_some_and(|m| {
        m.not_made.is_none()
            && m.unmet.is_empty()
            && m.findings.is_empty()
            && (m.outcome.rank == 4 || (m.outcome.rank == 3 && m.warnings.is_empty()))
    })
}

/// A law of one radius is the constant round: the box 40 x 20 x 10 less `(1 - pi / 4) r^2`
/// along its 40 mm edge, and its rails at `r` from the edge.
#[test]
fn a_constant_law_is_the_constant_round() {
    let m = sample(&[
        ("stations", text("two")),
        ("r0", Value::Num(2.0)),
        ("r1", Value::Num(2.0)),
    ]);
    let want = 8000.0 - (1.0 - PI / 4.0) * 4.0 * 40.0;
    assert!(clean(m.as_ref()), "{m:?}");
    assert!(
        m.as_ref()
            .and_then(|m| m.volume)
            .is_some_and(|(v, _)| (v - want).abs() < 1e-7 * want),
        "want {want}: {m:?}"
    );
}

/// Case 41's law, 2 -> 3 at the middle -> 2, on the box edge (R41c), linear and smooth: the
/// rails lie at the law's radius from the edge at every sample.
#[test]
fn case_41s_law_on_a_box_edge_meets_its_rails() {
    for law in ["linear", "smooth"] {
        let m = sample(&[("law", text(law))]);
        assert!(clean(m.as_ref()), "{law}: {m:?}");
    }
}

/// Case 41's law on the half-cylinder's arc is one body whether the arc is one edge or two
/// (cut at the law's middle), its rails at the law. The volume is the half-cylinder less what
/// no ball of the law reaches, integrated apart from both kernels (1530.6212).
#[test]
fn case_41s_arc_does_not_depend_on_its_cut() {
    let volume = |split: &str| {
        let m = sample(&[("shape", text("arc")), ("split", text(split))]);
        assert!(clean(m.as_ref()), "{split}: {m:?}");
        m.and_then(|m| m.volume).map_or(f64::NAN, |(v, _)| v)
    };
    let (two, one) = (volume("on"), volume("off"));
    assert!((two - one).abs() < 1e-8 * one, "{two} {one}");
    assert!((one - 1530.6212).abs() < 1e-3, "{one}");
}

/// The gate fails a round whose rails are not where it says: the box edge's rails held to a
/// 60 degree wedge's setback, r tan 60, and a law the round was not given.
#[test]
fn a_rails_gate_off_the_round_fails() {
    let source = r#"
        describe("rails_off", "a gate off the round");
        let wedge = param("wedge", 60.0, #{ min: 30.0, max: 150.0, unit: "deg" });
        let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 40.0, 20.0, 10.0);
        let r = round(b, between(face(b, "+z"), face(b, "-y")), 2.0, #{ law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0] });
        expect(r, #{ rails: #{ path: [#{ line: [[0.0, 0.0, 10.0], [40.0, 0.0, 10.0]] }], angle: wedge, tol: 1e-6 } });
        show(r);
    "#;
    let off = |wedge: f64| {
        let case = load(source, &at(&[("wedge", Value::Num(wedge))]))
            .unwrap_or_else(|e| unreachable!("{e}"));
        run(&case, &[Mode::Sample]).modes.into_iter().next()
    };
    let m = off(60.0);
    assert!(
        m.as_ref()
            .is_some_and(|m| m.unmet.iter().any(|u| u.contains("rails off the law"))),
        "{m:?}"
    );
    // the right angle holds
    assert!(clean(off(90.0).as_ref()), "{:?}", off(90.0));
}

/// The script refuses a law a round cannot take: on a chamfer, without a start, with
/// stations that do not rise to 1, and a rails gate on a round with no law.
#[test]
fn bad_laws_are_script_errors() {
    let with = |blend: &str| {
        format!(
            r#"
            describe("bad", "a bad law");
            let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 40.0, 20.0, 10.0);
            let e = between(face(b, "+z"), face(b, "-y"));
            {blend}
            "#
        )
    };
    for (blend, why) in [
        (
            r"chamfer(b, e, 2.0, #{ law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0] });",
            "a radius law is a round's",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[1.0, 3.0]] });",
            "no start point",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[0.5, 3.0]], start: [0.0, 0.0, 10.0] });",
            "the last station is not at t 1",
        ),
        (
            r"round(b, e, 2.0, #{ law: [[0.7, 3.0], [0.5, 2.0], [1.0, 2.0]], start: [0.0, 0.0, 10.0] });",
            "does not rise",
        ),
        (
            r"let r = round(b, e, 2.0); expect(r, #{ rails: #{ path: [#{ line: [[0.0, 0.0, 10.0], [40.0, 0.0, 10.0]] }], angle: 90.0, tol: 1e-6 } });",
            "not a round with a law",
        ),
    ] {
        let e = load(&with(blend), &Point::new()).err();
        assert!(
            e.as_ref().is_some_and(|e| e.to_string().contains(why)),
            "{blend}: {e:?}"
        );
    }
}
