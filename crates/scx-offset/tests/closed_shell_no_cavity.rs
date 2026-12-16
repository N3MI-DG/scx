// Written for solidcorex. Apache-2.0.
//! The pin's #29729 (SolidCraft `shell_regressions`
//! `a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged`, issue
//! #29727; row `PF4751`): a cone from `r 2` at `z = 0` to `r 1` at `z = 3`, its top rim rounded
//! by SolidCraft's `variable` style (a degree-1 rolling-ball law `0.14` at the rim's vertex,
//! `0.28` halfway round, `0.14` back at the vertex: knots `0, 0, 0.5, 1, 1`), shelled `0.12`
//! inward with no face open.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::frame::Frame;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, shell};
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc_b11::{mm, vol, with_cx};

/// SolidCraft's `solid.cone` `r 2` to `r 1`, 3 tall, and its top rim with the rim's vertex.
fn cone() -> (Brep, EdgeId, VertexId) {
    let body = with_cx(|cx| scx_make::cone(&Frame::WORLD, [mm(2.0), mm(1.0)], mm(3.0), cx))
        .unwrap()
        .body;
    let rim = body
        .edges()
        .find(|e| {
            let [a, b] = e.ends();
            a == b
                && body
                    .vertex(a)
                    .is_some_and(|v| (v.point().z - 3.0).abs() < 1e-9)
        })
        .unwrap();
    let (id, v) = (rim.id(), rim.ends()[0]);
    (body, id, v)
}

/// The cone with its top rim rounded by the test's variable law.
fn rounded_cone() -> Brep {
    let (body, rim, from) = cone();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[mm(0.14), mm(0.28), mm(0.14)],
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::law(law),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(&body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// The rounded cone shelled `0.12` inward with no face open is never the solid unchanged.
/// The pin's SolidCraft refuses it naming the lost cavity; its kernel run alone (every fix,
/// the caller's contract) builds the hollow, 5.000196 mm³ in two shells (pin probe, 12-16),
/// inside the SolidCraft test's bound of 4 to 5.46 mm³. scx refuses before any Boolean: the
/// round's radius law has no offset as a blend yet ([`BlendWhy::Size`]), a typed refusal, and
/// the input is untouched. Building the hollow is its own row.
#[test]
fn a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged() {
    let solid = rounded_cone();
    let before = vol(&solid);
    // the frustum less what the round takes: under the frustum's 7π
    assert!(
        before < 7.0 * core::f64::consts::PI && before > 21.9,
        "{before}"
    );
    let made = with_cx(|cx| shell(&solid, &[], mm(-0.12), Join::Extend, cx));
    match made {
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
            why: BlendWhy::Size,
            ..
        })) => {}
        Ok(done) => panic!(
            "built {} mm3 in {} shells: if this is the hollow (two shells, 4 to 5.46 mm3), \
             the row that builds it changes this test",
            vol(&done.body),
            done.body.shells().len()
        ),
        Err(e) => panic!("{e:?}"),
    }
    assert_eq!(vol(&solid), before, "the solid stays as it was");
}
