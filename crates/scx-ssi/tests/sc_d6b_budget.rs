// Written for solidcorex. Apache-2.0.
//! `surface_intersector/p4.rs::trace_steps_are_bounded_by_the_start_point_loop_budget`
//! (HANG-52, batch D6, row PF5057) at the call: the pin bounds the trace steps of a start-point
//! loop and reports the bound as an error; scx's march is bounded by the caller's [`Budget`]
//! and answers `Budget` (kind exhausted) when it runs out, never a curve cut short and
//! never a hang, and the same call with room answers.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

mod common;

use core::f64::consts::TAU;

use common::{frame, p, plane_side, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_ssi::{SsiError, intersect};

#[test]
fn a_march_out_of_budget_says_so_and_the_same_call_with_room_answers() {
    let tol = 1e-5;
    let t = torus(
        frame(p(10.0, 15.0, 22.5), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        10.0,
        2.5,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let plane = plane_side(
        frame(p(0.0, 0.0, 15.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    let mut run = |budget: &mut Budget| {
        intersect(
            &t.surface,
            &t.extent,
            &plane.surface,
            &plane.extent,
            [acc, acc],
            res,
            res.approx(),
            budget,
            &Stop::new(),
        )
    };
    match run(&mut Budget::new(10)) {
        Err(SsiError::Budget(_)) => {}
        other => panic!("exhausted wanted: {:?}", other.map(|_| ())),
    }
    run(&mut Budget::new(20_000_000)).unwrap_or_else(|e| panic!("with room: {e:?}"));
}
