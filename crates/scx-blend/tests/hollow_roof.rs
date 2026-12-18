// Written for solidcorex. Apache-2.0.
//! Row `PF5554`: one behaviour for a convex round that would open a closed hollow, whether or
//! not the round is wider than the face it rolls on. The block `40 x 30 x 15` holds a closed
//! hollow `5 <= x <= 35`, `1 <= y <= 2.5`, `10 <= z <= 14.5` behind its front (`y = 0`, a wall
//! 1 thick) under its top (`z = 15`, a roof 0.5 thick). The top front edge's round of radius
//! `r` has its centre at `(y, z) = (r, 15 - r)` and takes the material between its arc and the
//! edge; it reaches the hollow's corner `q = (1, 14.5)` at `|C(r) - q| = r`, the larger root
//! of `r^2 - 3 r + 1.25 = 0`: `r = 2.5`. Every larger round would open the hollow: refused as
//! `blend_breaks_through`, naming 2.5 less the pin's fit margin (a thousand zones, 0.01).
//!
//! With a trench `3 <= y <= 4`, `z >= 10` along the whole top, the strip in front of it is
//! 3 wide, and R4 and R7 are wider than the strip: built whole by one Boolean (the kept
//! outline by default, the crease trim rolled past), they opened the hollow and built (R7:
//! 175.570452 removed, the hollow's 30 mm of roof and wall gone). Refused alike now (the pin
//! refuses all of these, `NoRoomReason::BreaksThrough`). Without the hollow the trench's
//! rounds build as before: the ball tangent to the front through the strip's rim `(3, 15)`,
//! its section's area `3 h - (F(r) - F(r - 3))`, `h = sqrt(6 r - 9)`, `F(u) = u/2 sqrt(r^2 -
//! u^2) + r^2/2 asin(u / r)`, along 40 (the pin's volumes).
//!
//! What is refused is joining the round's own air to other air. The same lip inside a sealed
//! cavity (review 1218zz20) rounds into its own cavity and builds as the vented and outer lips
//! do; with the hollow behind its roof (a second cavity), or run out to the outside, it is
//! refused alike.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Breaker, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::Brep;
use scx_surface::blend::Section;

use crate::probe3_support::{block, cut, edge_at, inside, mm, round, sound, union, vol, with_cx};

/// The block, with the closed hollow and the trench as asked.
fn plate(hollow: bool, trench: bool) -> Brep {
    let mut b = block([0.0, 0.0, 0.0], [40.0, 30.0, 15.0]);
    if hollow {
        b = cut(&b, &block([5.0, 1.0, 10.0], [30.0, 1.5, 4.5]));
    }
    if trench {
        b = cut(&b, &block([-1.0, 3.0, 10.0], [42.0, 1.0, 6.0]));
    }
    b
}

const TOP: [f64; 3] = [20.0, 0.0, 15.0];

/// The top front edge's round of `r` under `overflow`.
fn rounded(b: &Brep, r: f64, overflow: EdgeOverflow) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(b, TOP)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx)).map(|d| d.done.body)
}

/// A refusal for breaking through, by the top edge's round, naming 2.5 less the margin.
fn breaks_through(b: &Brep, r: f64, overflow: EdgeOverflow) {
    let e = rounded(b, r, overflow).expect_err("built");
    let InsertError::BreaksThrough(t) = e else {
        panic!("r {r} {overflow:?}: {e}")
    };
    let Breaker::Round { edge, .. } = t.by() else {
        panic!("{t:?}")
    };
    assert_eq!(edge, edge_at(b, TOP));
    let opens = t.opens().expect("a closed form").mm();
    assert!((opens - 2.5).abs() < 1e-12, "r {r} {overflow:?}: {opens}");
    let fit = t.fit().expect("a fit").mm();
    assert!((opens - fit - 1000.0 * 1e-5).abs() < 1e-12, "{fit}");
}

/// The quarter of `r` the plain round takes, along 40.
fn plain(r: f64) -> f64 {
    (1.0 - std::f64::consts::FRAC_PI_4) * r * r * 40.0
}

#[test]
fn a_round_that_would_open_the_hollow_is_refused_with_its_fit() {
    let b = plate(true, false);
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        for r in [2.8, 4.0, 7.0] {
            breaks_through(&b, r, overflow);
        }
    }
    let out = round(&b, &[edge_at(&b, TOP)], 2.0).unwrap();
    sound("hollow R2", &out);
    assert!((vol(&b) - vol(&out) - plain(2.0)).abs() < 1e-6);
}

/// The same hollow behind a strip the round is wider than: refused alike, by either overflow
/// (row PF5554; on main R4 and R7 opened it and built).
#[test]
fn a_round_wider_than_its_strip_that_would_open_the_hollow_is_refused_alike() {
    let b = plate(true, true);
    for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        for r in [2.8, 4.0, 7.0] {
            breaks_through(&b, r, overflow);
        }
    }
    let out = round(&b, &[edge_at(&b, TOP)], 2.0).unwrap();
    sound("trench and hollow R2", &out);
    assert!((vol(&b) - vol(&out) - plain(2.0)).abs() < 1e-6);
}

/// Without the hollow the trench's wide rounds build, kept on the strip's rim (the pin's
/// volumes), Full clean.
#[test]
fn a_round_wider_than_its_strip_with_no_hollow_builds() {
    let b = plate(false, true);
    let f = |r: f64, u: f64| {
        u / 2.0 * (r * r - u * u).sqrt() + r * r / 2.0 * scx_num::fmath::asin(u / r)
    };
    for r in [4.0, 7.0] {
        let out = round(&b, &[edge_at(&b, TOP)], r).unwrap();
        sound(&format!("trench R{r}"), &out);
        let h = (6.0 * r - 9.0).sqrt();
        let want = 40.0 * (3.0 * h - (f(r, r) - f(r, r - 3.0)));
        let got = vol(&b) - vol(&out);
        assert!((got - want).abs() < 1e-6, "R{r}: {got} vs {want}");
    }
}

/// t2's sealed-lip fixture (review 1218zz20): the same lip and 3-wide strip as [`plate`]'s
/// trench, with no material in front of or above it, inside a cavity sealed in a stock block.
/// `vent` opens the cavity to the outside up a chimney far from the lip; `hollow` cuts the
/// hollow behind the lip's roof, `5 <= x <= to` (past the stock's side `x = 50`: open to the
/// outside).
fn lip(vent: bool, hollow: Option<f64>) -> Brep {
    let stock = block([-10.0, -20.0, -10.0], [60.0, 60.0, 50.0]);
    let blank = block([0.0, -10.0, 0.0], [40.0, 35.0, 30.0]);
    let ledge = block([-1.0, 0.0, -1.0], [42.0, 30.0, 16.0]);
    let trench = block([-2.0, 3.0, 10.0], [44.0, 1.0, 6.0]);
    let mut cavity = cut(&blank, &cut(&ledge, &trench));
    if vent {
        cavity = union(&cavity, &block([10.0, 10.0, 25.0], [8.0, 8.0, 20.0]));
    }
    let mut b = cut(&stock, &cavity);
    if let Some(to) = hollow {
        b = cut(&b, &block([5.0, 1.0, 10.0], [to - 5.0, 1.5, 4.5]));
    }
    b
}

/// The removals of the lip's rounds, R2 to R7, by either overflow, Full clean: the same as
/// the outer strip's and the pin's (R2 the plain quarter; R2.8 the pin's; R4 and R7 under
/// `KeepEdges` the trench-only rounds of [`a_round_wider_than_its_strip_with_no_hollow_builds`],
/// the pin's too).
fn lip_rounds_build(b: &Brep, case: &str) {
    for (r, overflow, want) in [
        (2.0, EdgeOverflow::KeepEdges, plain(2.0)),
        (2.0, EdgeOverflow::RollPast, plain(2.0)),
        (2.8, EdgeOverflow::KeepEdges, 67.299_135_959),
        (2.8, EdgeOverflow::RollPast, 67.299_135_959),
        (4.0, EdgeOverflow::KeepEdges, 120.420_525_540),
        (7.0, EdgeOverflow::KeepEdges, 205.612_796_381),
        (4.0, EdgeOverflow::RollPast, 135.662_523_995),
        (7.0, EdgeOverflow::RollPast, 356.265_278_796),
    ] {
        let out =
            rounded(b, r, overflow).unwrap_or_else(|e| panic!("{case} R{r} {overflow:?}: {e}"));
        sound(&format!("{case} R{r} {overflow:?}"), &out);
        let got = vol(b) - vol(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "{case} R{r} {overflow:?}: {got} vs {want}"
        );
    }
}

/// A lip inside a sealed cavity: its faces already border the cavity, so the region a wide
/// round takes past the strip joins only the cavity's own air (the trench is part of it) and
/// builds, as the vented control and the outer strip do (row PF5554, review 1218zz20: the
/// changed-face test refused R4 and R7 here).
#[test]
fn a_wide_round_of_a_lip_inside_a_sealed_cavity_builds_as_a_vented_one() {
    lip_rounds_build(&lip(false, None), "sealed lip");
    lip_rounds_build(&lip(true, None), "vented lip");
}

/// The sealed lip with a closed hollow behind its roof (a second cavity), or with that hollow
/// run out through the stock's side (the outside): the round would join the lip's cavity to
/// other air, refused as the outer lip's is, naming the same 2.5.
#[test]
fn a_round_inside_a_sealed_cavity_that_would_open_other_air_is_refused() {
    for (to, case) in [(35.0, "second cavity"), (65.0, "outside")] {
        let b = lip(false, Some(to));
        for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
            for r in [2.8, 4.0, 7.0] {
                breaks_through(&b, r, overflow);
            }
        }
        let out = round(&b, &[edge_at(&b, TOP)], 2.0).unwrap();
        sound(case, &out);
        assert!((vol(&b) - vol(&out) - plain(2.0)).abs() < 1e-6, "{case}");
    }
}

/// Two rounds of one ask, built by successive Booleans (review 1218zz33): R4 on the strip's
/// side top edge and the top front edge, rolled past, in either order. The second Boolean
/// changes faces the first made (the first round's own); its opening check reads them on its
/// own input. With no hollow both orders build, Full clean, the same; with the hollow both
/// are refused.
///
/// Row `PF5597`: the removal with no hollow is the union of the two single rounds (their
/// mitred meeting at the strip's corner `(0, 0, 15)`), derived, not read off a body. The front
/// round rolled past takes `3 r - (F(r) - F(r - 3))` of the strip's section along 40; the side
/// round `(1 - pi/4) r^2` along the strip's 3. Both take the corner box where, at height
/// `h = z - (15 - r)`, `x < w` and `y < min(w, 3)`, `w = r - sqrt(r^2 - h^2)` (`w <= 3` up to
/// `h = sqrt(6 r - 9)`): `I = 2 r^2 a - a^3/3 - 2 r F(a) + 3 (r (r - a) - (F(r) - F(a)))`,
/// `a = sqrt(6 r - 9)`. R4: 135.662524 + 10.300888 - 5.988537 = 139.974875. The pin
/// (6ead6f50ca) gives 135.662524 for both orders: the front round alone, the side edge left
/// sharp (docs/12 `two-edge-round-drops-side-edge`).
#[test]
fn two_rounds_of_one_ask_read_each_step_on_its_own_input() {
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let both = |b: &Brep, picks: [[f64; 3]; 2]| {
        let ask = BlendAsk {
            edges: picks.iter().map(|p| edge_at(b, *p)).collect(),
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        };
        with_cx(|cx| blend_with(b, &[ask], &opts, cx)).map(|d| d.done.body)
    };
    let side = [0.0, 1.0, 15.0];
    let b = plate(false, true);
    let mut taken = Vec::new();
    for picks in [[side, TOP], [TOP, side]] {
        let out = both(&b, picks).unwrap_or_else(|e| panic!("{picks:?}: {e}"));
        sound(&format!("{picks:?}"), &out);
        // In the front round's kept material, past the side round's arc: air (the pin keeps it).
        assert!(!inside(&out, [0.5, 2.5, 14.0]), "{picks:?}");
        taken.push(vol(&b) - vol(&out));
    }
    assert!((taken[0] - taken[1]).abs() < 1e-6, "{taken:?}");
    let r: f64 = 4.0;
    let f = |u: f64| u / 2.0 * (r * r - u * u).sqrt() + r * r / 2.0 * scx_num::fmath::asin(u / r);
    let a = (6.0 * r - 9.0).sqrt();
    let front = 40.0 * (3.0 * r - (f(r) - f(r - 3.0)));
    let edge = 3.0 * (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
    let corner =
        2.0 * r * r * a - a * a * a / 3.0 - 2.0 * r * f(a) + 3.0 * (r * (r - a) - (f(r) - f(a)));
    let want = front + edge - corner;
    assert!((want - 139.974_875_034).abs() < 1e-8, "{want}");
    for got in &taken {
        assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    }
    let b = plate(true, true);
    for picks in [[side, TOP], [TOP, side]] {
        let e = both(&b, picks).expect_err("built");
        assert!(matches!(e, InsertError::BreaksThrough(_)), "{picks:?}: {e}");
    }
}
