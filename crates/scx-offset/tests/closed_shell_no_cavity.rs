// Written for solidcorex. Apache-2.0.
//! The pin's #29729 (SolidCraft `shell_regressions`
//! `a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged`, issue
//! #29727; row `PF4751`): a cone from `r 2` at `z = 0` to `r 1` at `z = 3`, its top rim rounded
//! by SolidCraft's `variable` style (a degree-1 rolling-ball law `0.14` at the rim's vertex,
//! `0.28` halfway round, `0.14` back at the vertex: knots `0, 0, 0.5, 1, 1`), shelled `0.12`
//! inward with no face open: the hollow (row `PF4819`).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_brep::{Brep, EdgeId, VertexId};
use scx_check::{Class, Scope, Undecided};
use scx_num::frame::Frame;
use scx_offset::{Join, shell};
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc_b11::{inside, mm, solid_shells, vol, with_cx};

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

/// The rounded cone shelled `0.12` inward with no face open is the hollow (row `PF4819`).
///
/// The inward offset of a rolling-ball round is the round about the same centres less the
/// wall: here the law `0.02`, `0.16`, `0.02`, built again on the moved rim. The two shells
/// hold `5.000195565` mm³, the frustum's rounded solid `21.964164063` less its cavity
/// `16.963968498`, each from a meridian-section integral of its own (corner triangle less
/// the union of the ball sections, converged to `1e-9`), inside the SolidCraft test's bound
/// of 4 to 5.46 mm³. The pin's kernel gives `5.000196` mm³ too, from the round's offset net,
/// but its own full check refuses that body; scx builds the hollow from the law.
///
/// The check finds nothing; what it leaves undecided is only where the round's law pieces
/// meet at their crease, which the input round leaves undecided too, one such pair in each
/// skin. The wall is `0.12` thick where the law is `0.14` (at the rim's vertex) and where
/// it is `0.28` (halfway round): points on the corner's bisector `0.06` inside the outer
/// round are in the material, and `0.16` inside are in the cavity. A law carried round
/// the rim the wrong way (`0.28` on `0.14`) puts the second station's material point in
/// the cavity.
#[test]
fn a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged() {
    let solid = rounded_cone();
    let before = vol(&solid);
    assert!((before - 21.964_164_063).abs() < 1e-6, "{before}");
    let input = with_cx(|cx| scx_check::check(&solid, cx, Scope::Full).unwrap());
    let made = with_cx(|cx| shell(&solid, &[], mm(-0.12), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let v = vol(&made);
    assert!((v - 5.000_195_565).abs() < 1e-6, "{v}");
    assert_eq!(solid_shells(&made), 2);
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{report:?}"
    );
    let creases = |r: &scx_check::Findings| {
        r.undecided
            .iter()
            .all(|u| matches!(u, Undecided::SsiRefused { .. }))
    };
    assert!(creases(&input) && creases(&report), "{report:?}");
    assert_eq!(
        report.undecided.len(),
        2 * input.undecided.len(),
        "{report:?}"
    );
    // the corner's inward bisector in the meridian plane y = 0: at the rim's vertex (x > 0, law
    // 0.14) and halfway round (x < 0, law 0.28)
    let stations = [
        (
            1.0,
            [0.945_870_532, 2.924_899_375],
            [0.887_399_503, 2.843_775_156],
        ),
        (
            -1.0,
            [0.926_823_681, 2.898_473_281],
            [0.868_352_653, 2.817_349_062],
        ),
    ];
    for (side, wall, cavity) in stations {
        let point = |[rho, z]: [f64; 2]| [side * rho, 0.0, z];
        assert!(inside(&made, point(wall)), "wall at {side}");
        assert!(!inside(&made, point(cavity)), "cavity at {side}");
    }
    assert_eq!(vol(&solid), before, "the solid stays as it was");
}
