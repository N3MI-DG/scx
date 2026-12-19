// Written for solidcorex. Apache-2.0.
//! Running points: the union and the round of the two cylinders, the joint chosen by
//! origin, and the report's stable JSON.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/two_cylinders.rhai");

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

#[test]
fn the_union_square_to_a_is_clean_in_both_modes() {
    let case = load(CASE, &at(&[("blend", Value::Text("none".into()))])).unwrap_or_default();
    let r = run(&case, &Mode::BOTH);
    // |A| + |B| - |A n B|: A is pi 1^2 6, B pi 0.5^2 3, their common part B's stub inside A,
    // between pi 0.5^2 (1 - 0.5) and pi 0.5^2 1 (information here, not the lab's verdict).
    let pi = core::f64::consts::PI;
    let (lo, hi) = (pi * 6.0 + pi * 0.25 * 2.0, pi * 6.0 + pi * 0.25 * 2.5);
    for m in &r.modes {
        // Prove proves every bound; Sample owes the ones it sampled, by name.
        match m.mode {
            Mode::Prove => assert_eq!(m.outcome.rank, 4, "{m:?}"),
            Mode::Sample => assert!(
                m.outcome.rank == 4 || (m.outcome.rank == 3 && !m.owed.is_empty()),
                "{m:?}"
            ),
        }
        assert!(m.volume.is_some_and(|(v, _)| v > lo && v < hi), "{m:?}");
        // A's wall and caps, B's wall and top cap: B's bottom cap is inside A.
        assert_eq!(m.surfaces.get("plane"), Some(&3), "{m:?}");
        assert_eq!(m.surfaces.get("cylinder"), Some(&2), "{m:?}");
    }
    assert!(r.modes_agree());
    let line = r.json().line();
    assert!(
        line.starts_with("{\"case\":\"two_cylinders\",\"modes\":["),
        "{line}"
    );
}

#[test]
fn the_joint_is_rounded_by_origin() {
    let case = load(CASE, &Point::new()).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first();
    assert!(
        m.is_some_and(|m| m.not_made.is_none() && m.unmet.is_empty()),
        "{m:?}"
    );
    // The round's faces are new: more faces than the union's five.
    assert!(m.and_then(|m| m.counts).is_some_and(|c| c[0] > 5), "{m:?}");
}

#[test]
fn a_point_runs_the_same_twice() {
    let case = load(
        CASE,
        &at(&[
            ("blend", Value::Text("chamfer".into())),
            ("lean", Value::Num(60.0)),
        ]),
    )
    .unwrap_or_default();
    let (one, two) = (run(&case, &[Mode::Prove]), run(&case, &[Mode::Prove]));
    assert_eq!(one.json().line(), two.json().line());
}
