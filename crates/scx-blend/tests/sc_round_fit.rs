// Written for solidcorex. Apache-2.0.
//! SolidCraft's round 15 fit reports (rows `PF4208`, `PF4209`): rounds too large for their
//! faces are refused as [`InsertError::TooLarge`] naming the largest radius that builds, not
//! as an overflow not built yet (`Unrolled`, row `BL16`), and rule B's ties (rows `PF3326`,
//! `PF3953`) are passed over when the fit is named. Each named fit builds, Full-clean, with
//! its closed-form volume, and a little past it is refused.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::{Brep, EdgeId};

use crate::sc::{block, cut, edges_at, refused, round, sound, union, vol};

/// The size a too-large refusal names.
fn fits(e: &InsertError) -> f64 {
    match e {
        InsertError::TooLarge { fits, .. } => *fits,
        other => panic!("not refused as too large: {other:?}"),
    }
}

/// `edges` of `b` rounded at `r`, refused naming a fit within the zone below `want`; the
/// fit builds with volume `at(fit)` and Full-clean, and a hundredth past it is refused.
fn names_fit(case: &str, b: &Brep, edges: &[EdgeId], r: f64, want: f64, at: impl Fn(f64) -> f64) {
    let named = fits(&refused(round(b, edges, r)));
    assert!(
        named <= want && named > want - 1e-6,
        "{case} r {r}: names {named}, want {want}"
    );
    let built = round(b, edges, named).unwrap_or_else(|e| panic!("{case} at {named}: {e:?}"));
    sound(case, &built);
    assert!(
        (vol(&built) - at(named)).abs() < 1e-6,
        "{case} at {named}: {} vs {}",
        vol(&built),
        at(named)
    );
    let past = fits(&refused(round(b, edges, want + 0.01)));
    assert!((past - named).abs() < 1e-6, "{case} past: names {past}");
}

/// Row `PF4208`: a block 20 x 10 x 6 with a slot 2 wide and `depth` deep along y; its floor's
/// two concave edges rounded at 2 and past (each rail wholly off the 2 mm floor) were refused
/// as unported (`Unrolled`, `BL16`), from 1 to 2 as too large naming 1. Every size past 1 is
/// now refused naming 1, the full round of the floor, which builds: each round adds
/// `(1 - pi/4) r^2` of section along the slot's 10.
#[test]
fn a_slot_floor_rounded_past_its_width_is_refused_naming_its_full_round() {
    for depth in [2.0, 4.0] {
        let b = cut(
            &block([0.0; 3], [20.0, 10.0, 6.0]),
            &block([9.0, -1.0, 6.0 - depth], [2.0, 12.0, depth + 1.0]),
        );
        let floor = edges_at(&b, &[[9.0, 5.0, 6.0 - depth], [11.0, 5.0, 6.0 - depth]]);
        let at = |r: f64| 1200.0 - 20.0 * depth + 20.0 * (1.0 - PI / 4.0) * r * r;
        for r in [1.5, 2.0, 2.5, 3.0] {
            names_fit(&format!("slot {depth} deep"), &b, &floor, r, 1.0, at);
        }
    }
}

/// Row `PF4208`: a square post `w` wide and 10 high, alone or on a base, its four uprights
/// rounded at 6 (wider than the post) were refused as unported (`Unrolled`, `BL16`); past
/// `w / 2` they are refused naming `w / 2`, the post turned to a cylinder.
#[test]
fn a_post_rounded_past_its_width_is_refused_naming_its_full_round() {
    for w in [5.0, 3.0] {
        let post = block([0.0; 3], [w, w, 10.0]);
        let base = block([-10.0, -10.0, -2.0], [20.0 + w, 20.0 + w, 2.0]);
        let on = union(&base, &post);
        let base_vol = 2.0 * (20.0 + w) * (20.0 + w);
        for (name, b, under) in [("post", &post, 0.0), ("post on a base", &on, base_vol)] {
            let uprights = edges_at(
                b,
                &[[0.0, 0.0, 5.0], [w, 0.0, 5.0], [0.0, w, 5.0], [w, w, 5.0]],
            );
            let at = |r: f64| under + 10.0 * (w * w - (4.0 - PI) * r * r);
            names_fit(&format!("{name} {w}"), b, &uprights, 6.0, 0.5 * w, at);
        }
    }
}

/// Row `PF4209`: a rail 100 long, 20 wide and 18 high, rounded on its four long edges. Past 9
/// the rounds on each 18 mm face cross and rule B builds them (`A ∩ B`, rows `PF3326`); past
/// 10 the rounds on the 20 mm faces cross too, and each round would go first on one face and
/// be carried on the other. 10.5 was refused naming 9, though 9.5 and 9.99 build; it now
/// names 10, which builds.
#[test]
fn a_rail_rounded_on_four_edges_names_the_fit_past_rule_b() {
    let b = block([0.0; 3], [100.0, 20.0, 18.0]);
    let long = edges_at(
        &b,
        &[
            [50.0, 0.0, 0.0],
            [50.0, 20.0, 0.0],
            [50.0, 0.0, 18.0],
            [50.0, 20.0, 18.0],
        ],
    );
    let at = |r: f64| 100.0 * (360.0 - 2.0 * crate::x::crossing_corners(r, 18.0));
    for r in [9.5, 9.99] {
        let built = round(&b, &long, r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        assert!((vol(&built) - at(r)).abs() < 1e-6, "{r}: {}", vol(&built));
    }
    for r in [10.01, 10.5] {
        names_fit("rail", &b, &long, r, 10.0, at);
    }
}
