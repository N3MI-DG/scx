// Written for solidcorex. Apache-2.0.
//! `edge_samples` (the pin's `Query::edge_points`, row PF4731) against closed forms: a circle
//! halved until each piece turns less than a twentieth of a turn and sags less than the bound,
//! a straight edge as its two ends.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;

use core::f64::consts::TAU;

use along_common::doc;
use scx_bodyq::{BodyqError, BodyqRefusal, edge_samples};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A rim of a cylinder of radius 3, and its interval.
fn rim() -> (Brep, EdgeId, f64, f64) {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let (id, lo, hi) = m
        .body
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                interval,
            } => Some((e.id(), interval.min(), interval.max())),
            _ => None,
        })
        .unwrap();
    (m.body, id, lo, hi)
}

/// The pieces the halving leaves an arc of `span` radians and radius `r` in: halved while a
/// piece turns more than a twentieth of a turn or its middle lies more than `sag` off its
/// chord (`r (1 - cos(half))`), and once at least.
fn pieces(span: f64, r: f64, sag: f64) -> usize {
    let mut n = 2;
    loop {
        let piece = span / n as f64;
        if piece < TAU / 20.0 && r * (1.0 - scx_num::fmath::cos(piece / 2.0)) <= sag {
            return n;
        }
        n *= 2;
    }
}

/// The turning bound keeps a circle in pieces of under 18 degrees however large the sag (32 of
/// a whole turn); a small sag halves it further, to the chord's own bound. Every point lies on
/// the circle, from the interval's start to its end, evenly in the parameter.
#[test]
fn a_circle_is_halved_until_each_piece_turns_and_sags_less_than_the_bounds() {
    let (body, e, lo, hi) = rim();
    for sag in [0.5, 0.15, 1e-3] {
        let pts = edge_samples(&body, e, mm(sag), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(pts.len(), pieces(hi - lo, 3.0, sag) + 1, "sag {sag}");
        assert_eq!(pts.first().unwrap().0, lo);
        assert_eq!(pts.last().unwrap().0, hi);
        let step = (hi - lo) / (pts.len() - 1) as f64;
        for (k, (t, p)) in pts.iter().enumerate() {
            assert!(
                (t - (lo + step * k as f64)).abs() < 1e-12,
                "sag {sag}: {k} at {t}"
            );
            assert!(
                ((p.x * p.x + p.y * p.y).sqrt() - 3.0).abs() < 1e-12,
                "{p:?}"
            );
        }
    }
    // A whole turn with a sag far above the radius is still 32 pieces.
    if (hi - lo - TAU).abs() < 1e-12 {
        let pts = edge_samples(&body, e, mm(10.0), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(pts.len(), 33);
    }
}

/// A straight edge is its two ends; a sag that is not finite or is negative is refused.
#[test]
fn a_line_is_its_ends_and_a_bad_sag_is_refused() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let e = m.body.edges().next().unwrap().id();
    let pts = edge_samples(&m.body, e, mm(1e-3), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(pts.len(), 2);
    let (rb, re, _, _) = rim();
    for sag in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            edge_samples(&rb, re, mm(sag), &mut Budget::unlimited(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance))
        );
    }
}

/// Each halving is one unit of the caller's budget: a budget of none runs out.
#[test]
fn the_halving_spends_the_callers_budget() {
    let (body, e, _, _) = rim();
    assert!(matches!(
        edge_samples(&body, e, mm(0.1), &mut Budget::new(0), &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
}
