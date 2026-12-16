// Written for solidcorex. Apache-2.0.
//! Pin #29182 (fillet: a closed edge's variable round whose law turns where the edge closes
//! fails with a named reason), the pin's own case.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, EdgeLaw, Size};
use scx_brep::Brep;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::probe3_support::{
    at, block, cut, edge_at, mm, rel, round, run, sound, vertex_at, vol, with_cx,
};

fn cylinder() -> Brep {
    with_cx(|cx| {
        scx_make::cylinder(&at([0.0; 3]), mm(20.0), mm(60.0), cx)
            .unwrap()
            .body
    })
}

/// The torus of major radius 1500 and minor 400 cut at its equator: the half under it removed,
/// the inner rim r 1100 and the outer r 1900.
fn half_torus() -> Brep {
    let torus = with_cx(|cx| {
        scx_make::torus(&at([0.0; 3]), mm(1500.0), mm(400.0), cx)
            .unwrap()
            .body
    });
    cut(
        &torus,
        &block([-1901.0, -1901.0, -401.0], [3802.0, 3802.0, 401.0]),
    )
}

/// The variable round of the edge through `on` with radii `radii` at `knots`, its law starting at
/// the vertex `start`.
fn law_round(
    b: &Brep,
    on: [f64; 3],
    start: [f64; 3],
    knots: &[f64],
    radii: &[f64],
) -> Result<Brep, String> {
    let degree = knots.len() - radii.len() - 1;
    let values: Vec<_> = radii.iter().map(|&r| mm(r)).collect();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        degree,
        knots,
        &values,
        vertex_at(b, start),
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![edge_at(b, on)],
        size: Size::law(law),
        section: Section::Circle,
    };
    run(b, &[ask])
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// #29182, the pin's `a_variable_round_of_a_closed_edge_whose_law_turns_where_it_closes_is_refused`
/// (solidcore-ops/tests/blend.rs), the refused half: the law 56 -> 112 -> 56 through its middle
/// (knots 0, 0, 0.5, 1, 1) on the half torus's rims (inner r 1100 from (1100, 0, 0), outer r
/// 1900 from (1900, 0, 0)), 2 -> 4 -> 2 on a cylinder's rim (r 20, 60 high, from (20, 0, 60)), and
/// the quadratic law 2, 3, 2 (knots 0, 0, 0, 1, 1, 1, end slopes +2 and -2) on the same rim,
/// whose two ends at the edge's one vertex are two touch circles of one ball apart along the
/// edge. The pin refuses each with `LawCornerWhereItCloses` for that edge (its cause a kernel
/// failure, `BlendFailed` or `NotSolid`) and the body left as it was; scx has no such named
/// error, so only the refusal is asserted. A refusal of its own passes as it is: 2 -> 30 -> 2
/// on the cylinder's rim (a ball wider than the rim's radius 20) is the pin's `NoRoom`.
#[test]
#[ignore = "PF5033 #29182 scx builds where the pin refuses"]
fn probe3_closed_edge_law_turning_where_it_closes_is_refused() {
    let middle = [0.0, 0.0, 0.5, 1.0, 1.0];
    let quadratic = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let cylinder_rim = ([0.0, -20.0, 60.0], [20.0, 0.0, 60.0]);
    for (b, (on, start), knots, radii) in [
        (
            half_torus(),
            ([0.0, -1100.0, 0.0], [1100.0, 0.0, 0.0]),
            &middle[..],
            [56.0, 112.0, 56.0],
        ),
        (
            half_torus(),
            ([0.0, -1900.0, 0.0], [1900.0, 0.0, 0.0]),
            &middle[..],
            [56.0, 112.0, 56.0],
        ),
        (cylinder(), cylinder_rim, &middle[..], [2.0, 4.0, 2.0]),
        (cylinder(), cylinder_rim, &quadratic[..], [2.0, 3.0, 2.0]),
        (cylinder(), cylinder_rim, &middle[..], [2.0, 30.0, 2.0]),
    ] {
        let made = law_round(&b, on, start, knots, &radii);
        assert!(made.is_err(), "{on:?} {radii:?}: built, the pin refuses it");
    }
}

/// #29182, the same test's built half: the law 2 -> 3 -> 1 -> 2 in thirds (degree 1, knots 0, 0,
/// 1/3, 2/3, 1, 1), whose slopes at the two ends are one, turns twice inside the edge and
/// builds one valid body (the pin: `CheckLevel::All` valid) between the constant rounds of 1 and
/// 3 on the cylinder's rim; a law of 2 all round (knots 0, 0, 1, 1) builds the constant round
/// of 2 (the pin: relative volume difference below 1e-6).
#[test]
fn probe3_closed_edge_law_with_one_slope_at_both_ends_builds() {
    let (on, start) = ([0.0, -20.0, 60.0], [20.0, 0.0, 60.0]);
    let constant = |r: f64| {
        let b = cylinder();
        let made = round(&b, &[edge_at(&b, on)], r).unwrap();
        vol(&made)
    };
    let b = cylinder();
    let thirds = [0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0];
    let made = law_round(&b, on, start, &thirds, &[2.0, 3.0, 1.0, 2.0]).unwrap();
    sound("2 3 1 2", &made);
    let (v, v1, v3) = (vol(&made), constant(1.0), constant(3.0));
    assert!(v3 < v && v < v1, "{v} not between {v3} and {v1}");
    let flat = [0.0, 0.0, 1.0, 1.0];
    let made = law_round(&b, on, start, &flat, &[2.0, 2.0]).unwrap();
    sound("2 2", &made);
    let (v, v2) = (vol(&made), constant(2.0));
    assert!(rel(v, v2) < 1e-6, "{v} against {v2}");
}
