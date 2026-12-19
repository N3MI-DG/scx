// Written for solidcorex. Apache-2.0.
//! An equal chamfer on an edge whose faces' sections are exact circles or lines (the pin's
//! `exact_section`, scx's `chamfer_section`, row `PF2094`) stands each foot its distance from
//! the edge along its face's section (Brett's ruling D59, row `PF5783`), as a chamfer held from
//! the edge does on any face. The pin measures the straight line (the chord), docs/12
//! `chamfer-section-chord-setback`.
//!
//! Each body is a solid of revolution about z, so its volume is `2 pi ∮ rho² / 2 dz` round its
//! section in the meridian half-plane (Green), counter-clockwise: arcs in closed form, the
//! chamfer a straight segment. A foot `d` along a circle of radius `R` is `d / R` rad round
//! from the edge (the pin's chord, `2 asin(d / 2R)`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, mm, round, sound, union, vol, with_cx};

/// `∮ rho² / 2 dz` along the arc of radius `r` about `(c, ·)` from angle `a0` to `a1`
/// (`rho = c + r cos a`, `dz = r cos a da`), in closed form.
fn arc(c: f64, r: f64, a0: f64, a1: f64) -> f64 {
    let f = |a: f64| {
        let s = fmath::sin(a);
        0.5 * r
            * (c * c * s
                + 2.0 * c * r * (0.5 * a + 0.25 * fmath::sin(2.0 * a))
                + r * r * (s - s * s * s / 3.0))
    };
    f(a1) - f(a0)
}

/// `∮ rho² / 2 dz` along the segment from `p` to `q` (`(rho, z)`), exact.
fn seg(p: [f64; 2], q: [f64; 2]) -> f64 {
    (q[1] - p[1]) * (p[0] * p[0] + p[0] * q[0] + q[0] * q[0]) / 6.0
}

/// A chamfer `d` of `e` in `proofs` mode.
fn chamfered(b: &Brep, e: EdgeId, d: f64, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|err| panic!("{proofs:?} {d}: {err:?}"))
        .done
        .body
}

// ---------------------------------------------------------------- the minimal case

/// A ball of radius 10 about the origin and a post of radius 6 up z to 15: they meet in the
/// concave rim `rho = 6`, `z = 8`.
fn ball_and_post() -> Brep {
    let ball = with_cx(|cx| {
        scx_make::sphere(
            &crate::sc::frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(10.0),
            cx,
        )
        .unwrap()
        .body
    });
    union(&ball, &cylinder([0.0; 3], [0.0, 0.0, 1.0], 6.0, 15.0))
}

/// The ball and post's volume, its rim chamfered `d` (D59: `d` up the post, `d / 10` rad
/// round the ball from the rim), or plain at `d = 0`.
fn ball_and_post_volume(d: f64) -> f64 {
    let rim = fmath::atan2(8.0, 6.0);
    let on_ball = rim - d / 10.0;
    let (s, c) = fmath::sin_cos(on_ball);
    let ball_foot = [10.0 * c, 10.0 * s];
    let post_foot = [6.0, 8.0 + d];
    let loop_ = arc(0.0, 10.0, -core::f64::consts::FRAC_PI_2, on_ball)
        + seg(ball_foot, post_foot)
        + seg(post_foot, [6.0, 15.0])
        + seg([6.0, 15.0], [0.0, 15.0]);
    2.0 * core::f64::consts::PI * loop_
}

/// Row `PF5783`'s minimal case: the ball and post's rim (ball r 10, post r 6) chamfered 1 and
/// 2 builds the D59 chamfer, 1 (2) up the post and 1 (2) of arc round the ball: 4877.959429350
/// (4920.296999340) against the plain 4863.185427757. The pin builds the chord, 4877.965284977
/// (4920.379961079): its ball foot is `2 asin(d / 20)` round. Prove and Sample alike.
#[test]
fn a_ball_and_post_rim_chamfer_is_measured_along_the_ball() {
    let body = ball_and_post();
    let plain = ball_and_post_volume(0.0);
    assert!((plain - 4_863.185_427_757).abs() < 1e-6, "{plain}");
    assert!((vol(&body) - plain).abs() < 1e-6, "{}", vol(&body));
    let (s, c) = fmath::sin_cos(1.0);
    let rim = edge_at(&body, [6.0 * c, 6.0 * s, 8.0]);
    for (d, want) in [(1.0, 4_877.959_429_350), (2.0, 4_920.296_999_340)] {
        let truth = ball_and_post_volume(d);
        assert!((truth - want).abs() < 1e-6, "{d}: {truth}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let out = chamfered(&body, rim, d, proofs);
            let got = vol(&out);
            assert!(
                (got - truth).abs() < 1e-6,
                "{proofs:?} {d}: {got} of {truth}"
            );
            sound(&format!("{proofs:?} {d}"), &out);
        }
    }
}

// ---------------------------------------------------------------- case_27

/// The torus's core radius, tube radius and the ball's radius.
const MAJOR: f64 = 10.0;
const TUBE: f64 = 9.0;
const BALL: f64 = 10.0;
/// The valleys' radius from the axis, `(BALL² - TUBE² + MAJOR²) / 2 MAJOR`.
const VALLEY: f64 = 5.95;

fn valley_z() -> f64 {
    (BALL * BALL - VALLEY * VALLEY).sqrt()
}

/// SolidCraft user `case_27`'s body (row `PF5783`): a torus 10 / 9 about z united with a ball of
/// radius 10, the lower valley rounded 2 and the upper valley chamfered `d`.
fn case_27(d: f64, proofs: Proofs) -> Brep {
    let f = crate::sc::frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = with_cx(|cx| scx_make::torus(&f, mm(MAJOR), mm(TUBE), cx).unwrap().body);
    let ball = with_cx(|cx| scx_make::sphere(&f, mm(BALL), cx).unwrap().body);
    let part = union(&torus, &ball);
    let z = valley_z();
    let low = edge_at(&part, [-VALLEY, 0.0, -z]);
    let rounded = round(&part, &[low], 2.0).unwrap();
    let high = edge_at(&rounded, [-VALLEY, 0.0, z]);
    chamfered(&rounded, high, d, proofs)
}

/// `case_27`'s volume, closed form: the ball from its south pole to the round, the round
/// (the ball of radius 2 touching both, its centre 12 from the origin and 11 from the tube's
/// core), the tube round the outside to the chamfer's foot `d / 9` rad from the upper valley,
/// the chamfer's line to the ball's foot `d / 10` rad from it, and the ball to its north pole.
fn case_27_volume(d: f64) -> f64 {
    use core::f64::consts::{FRAC_PI_2, PI};
    let z = valley_z();
    let phi = fmath::atan2(z, VALLEY);
    let psi = fmath::atan2(z, VALLEY - MAJOR);
    let fr = 2.0;
    let cr =
        ((BALL + fr) * (BALL + fr) - (TUBE + fr) * (TUBE + fr) + MAJOR * MAJOR) / (2.0 * MAJOR);
    let centre = [cr, -((BALL + fr) * (BALL + fr) - cr * cr).sqrt()];
    let on_ball = fmath::atan2(centre[1], centre[0]);
    let on_tube = fmath::atan2(centre[1], centre[0] - MAJOR);
    let touch = |c: [f64; 2], r: f64, a: f64| {
        let (s, co) = fmath::sin_cos(a);
        [c[0] + r * co, c[1] + r * s]
    };
    let (q1, q2) = (
        touch([0.0, 0.0], BALL, on_ball),
        touch([MAJOR, 0.0], TUBE, on_tube),
    );
    let b0 = fmath::atan2(q1[1] - centre[1], q1[0] - centre[0]);
    let mut b1 = fmath::atan2(q2[1] - centre[1], q2[0] - centre[0]);
    // the round runs clockwise round its centre (the valley is concave)
    if b1 > b0 {
        b1 -= 2.0 * PI;
    }
    let tube_foot = phi_foot(MAJOR, TUBE, psi - d / TUBE);
    let ball_foot = phi_foot(0.0, BALL, phi + d / BALL);
    let loop_ = arc(0.0, BALL, -FRAC_PI_2, on_ball)
        + arc(centre[0], fr, b0, b1)
        + arc(MAJOR, TUBE, on_tube, psi - d / TUBE)
        + seg(tube_foot, ball_foot)
        + arc(0.0, BALL, phi + d / BALL, FRAC_PI_2);
    2.0 * PI * loop_
}

fn phi_foot(c: f64, r: f64, a: f64) -> [f64; 2] {
    let (s, co) = fmath::sin_cos(a);
    [c + r * co, r * s]
}

/// SolidCraft user `case_27` (row `PF5783`, Brett's case via the peer): the torus 10 / 9 and
/// ball 10, the lower valley rounded 2, the upper (concave) valley chamfered 1, halved through
/// the axis. D59 puts the chamfer's feet 1 of arc from the valley on the tube and on the ball:
/// the half is 8312.578568 (the whole body's closed form, halved). The pin and scx before
/// `PF5783` built the chord law (a straight 1 from the valley on each circle), 8312.585246
/// (pin a04dce878a: the whole body 16625.170492551). Prove and Sample alike.
#[test]
fn case_27_s_upper_valley_chamfer_is_measured_along_the_tube_and_the_ball() {
    let half = 0.5 * case_27_volume(1.0);
    assert!((half - 8_312.578_568).abs() < 1e-6, "{half}");
    // the union rounded below, unchamfered: the pin's 16610.046278193
    assert!((case_27_volume(0.0) - 16_610.046_278_193).abs() < 1e-6);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let whole = case_27(1.0, proofs);
        sound(&format!("{proofs:?} whole"), &whole);
        let got = vol(&whole);
        assert!(
            (got - case_27_volume(1.0)).abs() < 2e-6,
            "{proofs:?}: {got} of {}",
            case_27_volume(1.0)
        );
        let cut_half = cut(&whole, &block([0.0, -30.0, -30.0], [30.0, 60.0, 60.0]));
        sound(&format!("{proofs:?} half"), &cut_half);
        let got = vol(&cut_half);
        assert!(
            (got - half).abs() < 1e-6,
            "{proofs:?} half: {got} of {half}"
        );
    }
}
