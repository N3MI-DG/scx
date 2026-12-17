// Written for solidcorex. Apache-2.0.
//! Row PF5203 (user case `two_pillars`): an r3 round on a bridge's front top edge that ends
//! against a pillar's G2 round. A: a 40 x 20 x 20 block with a 20 x 20 x 20 pillar on its
//! left end (x 0..20); the pillar's inner vertical edges (x 20, y 0 and 20) rounded G2
//! (curvature, equal-area fullness) of setback `r`, then the bridge's front top edge
//! (y 0, z 20) rounded `r3`. M is A mirrored (the pillar at x 20..40), U the bridge between
//! two pillars (an 80 block, pillars at x 0..20 and 60..80).
//!
//! The round's front rail (on y = 0 at z = 20 - r3) meets the G2 round only where the
//! round leaves the front face, its tangent seam (x = 20 - r in A), below the seam's lower
//! vertex: the seam is a net's iso line written as a straight NURBS cubic whose domain runs
//! on past the vertex. The rail's end there is the tangent end, found on the seam run on as
//! itself (the pin's rail/edge crossing follows the seam on past the vertex). scx refused M
//! and U at most sizes ("the rail along the edge that runs out does not cross its
//! support's edge on the end face"), and A at r 9.99; the pin refuses A at r 9 r3 2.
//!
//! Volumes: the rounded block less the r3 notch `a = (1 - pi/4) r3²` along the edge, which
//! runs from the seam (x = 20 - r in A) to the far end (x = 40), short of the full notch
//! only over the round's width: within `[V0 - a (20 + r), V0 - 20 a]`. M is A's mirror image
//! and U is A and M joined at their open ends, so `V(M) = V(A)` and `V(U) = 2 V(A)`
//! exactly; each is also the pin's (solidcore at the pin, `Blend::Curvature` rounds, then
//! `Blend::Round`, `volume(1e-12)`) where the pin builds it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b3::{blend, block, edges_at, faces, g2_ask, p3, round_ask, union, vol, with_cx};
use scx_brep::Brep;
use scx_check::{Class, Scope};

#[derive(Clone, Copy, Debug)]
enum Part {
    /// The pillar on the edge's low-x end.
    A,
    /// A mirrored: the pillar on the edge's high-x end.
    M,
    /// Two pillars, the edge between them.
    U,
}

/// The part with its pillars' inner vertical edges rounded G2 of setback `r`, and the pick
/// on the bridge's front top edge.
fn rounded(part: Part, r: f64) -> (Brep, f64) {
    let (len, pillars, rounds, pick): (f64, &[f64], &[f64], f64) = match part {
        Part::A => (40.0, &[0.0], &[20.0], 30.0),
        Part::M => (40.0, &[20.0], &[20.0], 10.0),
        Part::U => (80.0, &[0.0, 60.0], &[20.0, 60.0], 40.0),
    };
    let mut body = block([0.0, 0.0, 0.0], [len, 20.0, 20.0]);
    for &x in pillars {
        body = union(&body, &block([x, 0.0, 20.0], [x + 20.0, 20.0, 40.0]));
    }
    let picks: Vec<_> = rounds
        .iter()
        .flat_map(|&x| [p3(x, 0.0, 30.0), p3(x, 20.0, 30.0)])
        .collect();
    let out = blend(&body, &[g2_ask(edges_at(&body, &picks), r)]).unwrap();
    (out, pick)
}

/// The r3 round of the front top edge: it builds, with `faces` faces, its volume within the
/// closed-form bracket for `ends` round ends (one in A and M, two in U); returned.
fn filleted(part: Part, r: f64, r3: f64, faces_want: usize, ends: f64) -> (Brep, f64) {
    let (body, pick) = rounded(part, r);
    let v0 = vol(&body);
    let what = format!("{part:?} r {r} r3 {r3}");
    let out = blend(
        &body,
        &[round_ask(edges_at(&body, &[p3(pick, 0.0, 20.0)]), r3)],
    )
    .unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(faces(&out), faces_want, "{what}");
    let a = (1.0 - FRAC_PI_4) * r3 * r3;
    let v = vol(&out);
    let full = v0 - a * ends * (20.0 + r);
    assert!(
        v >= full - 1e-9 && v <= full + a * ends * r,
        "{what}: {v} outside [{full}, {}]",
        full + a * ends * r
    );
    (out, v)
}

/// Full finds no failure and a solid. Its one undecided pair is the rounded block's own,
/// before the r3 round (where a G2 round's foot on the top face meets the face's straight
/// edge with curvature contact, the loops' crossing test runs out of work), asked as its own
/// row.
fn no_failure(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
}

/// The minimal case both ways: A and its mirror at G2 r 9, r3 2 build the same solid, 11
/// faces, the volume the pin builds for M (the pin refuses A, `NoRoom`).
#[test]
fn a_round_ending_on_a_g2_round_builds_both_ways() {
    let (a, va) = filleted(Part::A, 9.0, 2.0, 11, 1.0);
    let (m, vm) = filleted(Part::M, 9.0, 2.0, 11, 1.0);
    no_failure(&a, "A");
    no_failure(&m, "M");
    assert!((va - vm).abs() < 1e-9, "A {va} against its mirror {vm}");
    assert!((vm - 23_282.182_309).abs() < 2e-6, "{vm} against the pin's");
}

/// The user's case: U at G2 r 9, r3 2 (the pin refuses, `NoRoom`) builds, 15 faces, twice
/// A's volume.
#[test]
fn the_bridge_between_two_g2_pillars_builds() {
    let (u, vu) = filleted(Part::U, 9.0, 2.0, 15, 2.0);
    no_failure(&u, "U");
    let (_, va) = filleted(Part::A, 9.0, 2.0, 11, 1.0);
    assert!(
        (vu - 2.0 * va).abs() < 1e-8,
        "U {vu} against 2 A {}",
        2.0 * va
    );
    assert!((vu - 46_564.364_618).abs() < 4e-6, "{vu}");
}

/// The row's sizes both ways: A and M build the same volume at every r and r3 up to 3,
/// the pin's where it builds them (`None`: the pin refuses one or both directions, A
/// `NotSolidBecause(Invalid)` or `NoRoom`, M `NoRoom`; docs/12
/// `round-ending-on-g2-round-refused-one-way`).
#[test]
fn a_round_ending_on_a_g2_round_is_the_same_both_ways_at_every_size() {
    for (r, r3, pin) in [
        (5.0, 0.5, Some(23_784.119_722)),
        (5.0, 2.0, Some(23_765.593_207)),
        (5.0, 3.0, None),
        (8.0, 1.0, Some(23_445.043_610)),
        (8.0, 3.0, None),
        (9.0, 0.5, Some(23_303.227_961)),
        (9.0, 3.0, None),
        (9.99, 1.0, Some(23_137.374_924)),
        (9.99, 2.0, None),
        (9.99, 3.0, None),
    ] {
        let (_, va) = filleted(Part::A, r, r3, 11, 1.0);
        let (_, vm) = filleted(Part::M, r, r3, 11, 1.0);
        assert!((va - vm).abs() < 1e-9, "r {r} r3 {r3}: A {va}, M {vm}");
        if let Some(pin) = pin {
            assert!(
                (va - pin).abs() < 2e-6,
                "r {r} r3 {r3}: {va} against the pin's {pin}"
            );
        }
    }
}
