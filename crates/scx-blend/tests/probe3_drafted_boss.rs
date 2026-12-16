// Written for solidcorex. Apache-2.0.
//! Pin #27335 (fillet: a variable round on a vertical edge of a drafted boss builds instead of
//! failing with status 1001), the pin's own case.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, EdgeLaw, Size};
use scx_brep::Brep;
use scx_num::fmath;
use scx_planar::{Corner, Region};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_taper::{Span, Taper};

use crate::probe3_support::{
    at, block, edge_at, mm, polygon, round, run, sound, union, vertex_at, vol, with_cx,
};

/// The 20 x 20 square about (20, 20) extruded 40 up with `draft` degrees of inward draft (none
/// at 0), alone or joined to the 40 x 40 x 10 plate under it.
fn boss(draft: f64, plate: bool) -> Brep {
    let profile = polygon(&[[10.0, 10.0], [30.0, 10.0], [30.0, 30.0], [10.0, 30.0]]);
    let b = with_cx(|cx| {
        let region = Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(40.0));
        if draft == 0.0 {
            scx_make::extrude(&region, &at([0.0; 3]), span, cx)
                .unwrap()
                .body
        } else {
            let taper = Taper::new(draft.to_radians(), Corner::Extend);
            scx_taper::extrude(&region, &at([0.0; 3]), span, taper, cx)
                .unwrap()
                .body
        }
    });
    if plate {
        union(&b, &block([0.0; 3], [40.0, 40.0, 10.0]))
    } else {
        b
    }
}

/// The point of the boss's edge through (10, 10, 0) at height `z`.
fn on_edge(draft: f64, z: f64) -> [f64; 3] {
    let run = z * fmath::tan(draft.to_radians());
    [10.0 + run, 10.0 + run, z]
}

/// The body's faces, edges and vertices.
fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// The faces that are not planes.
fn curved(b: &Brep) -> usize {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// The variable round from 2 at the edge's top to `end` at its foot: the volume it removes
/// and the body's counts and curved faces.
fn variable(draft: f64, plate: bool, end: f64) -> (f64, (usize, usize, usize), usize) {
    let b = boss(draft, plate);
    let case = format!("draft {draft}, plate {plate}, 2 to {end}");
    let top = vertex_at(&b, on_edge(draft, 40.0));
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[mm(2.0), mm(end)],
        top,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![edge_at(&b, on_edge(draft, 25.0))],
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = run(&b, &[ask])
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body;
    sound(&case, &out);
    (vol(&b) - vol(&out), counts(&out), curved(&out))
}

/// #27335, the pin's `a_variable_round_on_a_drafted_boss_s_upright_edge_builds`
/// (solidcore-ops/tests/blend.rs): the boss is the 20 x 20 square about (20, 20) extruded 40 up
/// with a 2 degree inward draft, alone or joined to the 40 x 40 x 10 plate under it; its edge
/// through (10, 10, 0) is rounded from 2 at its top to `end` at its foot, for (plate, end) in
/// (true, 0), (true, 0.1), (true, 1), (false, 0), (false, 1). The pin built them (they were
/// refused with status 1001, "Fillet Surface Computation Failure"); it asserts, for each, that
/// the body passes its full check, that the volume the round removes lies strictly between
/// the constant rounds of its smallest radius (0 for an end of 0) and of 2 on the same edge,
/// that the round is one face (one non-plane face), and that the body's faces, edges and
/// vertices equal those of the same round on the upright (undrafted) boss.
#[test]
fn probe3_drafted_boss_variable_round_builds() {
    for (plate, end) in [
        (true, 0.0),
        (true, 0.1),
        (true, 1.0),
        (false, 0.0),
        (false, 1.0),
    ] {
        let case = format!("plate {plate}, 2 to {end}");
        let constant = |r: f64| {
            let b = boss(2.0, plate);
            let made = round(&b, &[edge_at(&b, on_edge(2.0, 25.0))], r)
                .unwrap_or_else(|e| panic!("{case}: the constant round of {r}: {e}"));
            vol(&b) - vol(&made)
        };
        let (removed, counts, curved) = variable(2.0, plate, end);
        let least = if end > 0.0 { constant(end) } else { 0.0 };
        let most = constant(2.0);
        assert!(
            removed > least && removed < most,
            "{case}: removed {removed}, not between {least} and {most}"
        );
        let (_, upright_counts, _) = variable(0.0, plate, end);
        assert_eq!(curved, 1, "{case}: the round's faces");
        assert_eq!(counts, upright_counts, "{case}: faces, edges, vertices");
    }
}
