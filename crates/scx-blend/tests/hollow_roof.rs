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

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Breaker, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::Brep;
use scx_surface::blend::Section;

use crate::probe3_support::{block, cut, edge_at, mm, round, sound, vol, with_cx};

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
