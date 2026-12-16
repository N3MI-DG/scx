// Written for solidcorex. Apache-2.0.
//! Pin #29714 (fillet and chamfer: a rim blend beside a notch touching the hollow keeps the
//! hollow, issue #29713), the pin's two cases.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_brep::{Brep, EdgeId};
use scx_num::fmath;

use crate::probe3_support::{at, block, chamfer, cut, edge_at, mm, round, sound, vol, with_cx};

fn cylinder(base: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| {
        scx_make::cylinder(&at(base), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

/// A closed hollow cylinder (R20 x 60, wall 2.4) with a notch in its top rim as deep as the
/// wall, so the notch's flat side touches the hollow along a line.
fn notched_hollow() -> Brep {
    let body = cut(
        &cylinder([0.0; 3], 20.0, 60.0),
        &cylinder([0.0, 0.0, 2.4], 17.6, 55.2),
    );
    cut(&body, &block([-2.4, 17.6, 40.0], [4.8, 4.8, 20.0]))
}

/// The edges of radius 20 whose two ends are at height `z`.
fn rim(b: &Brep, z: f64) -> Vec<EdgeId> {
    let on = |v| {
        let p = b.vertex(v).unwrap().point();
        (p.z - z).abs() < 1e-9 && (fmath::hypot(p.x, p.y) - 20.0).abs() < 1e-9
    };
    b.edges()
        .filter(|e| e.ends().into_iter().all(on))
        .map(scx_brep::Edge::id)
        .collect()
}

/// #29714, the pin's `a_rim_blend_beside_a_notch_touching_the_hollow_keeps_its_volume`
/// (`solidcore/tests/fork_351c57c_stitch_nested_solid.rs`): the notched hollow cylinder (R20 x 60,
/// the hollow base z 2.4, r 17.6, 55.2 high; the notch's box from (-2.4, 17.6, 40), 4.8 x 4.8 x
/// 20), its rim edges at z = 60 and at z = 0 rounded 0.28: the pin's volume falls by more
/// than 0 and by less than 2.2 (the most a 0.28 round takes off a rim of radius 20 is
/// `(1 - pi/4) 0.28^2 2 pi 20`, about 2.1); it had come back inside out, adding the hollow.
#[test]
fn probe3_rim_round_beside_a_notch_touching_the_hollow_keeps_its_volume() {
    for z in [60.0, 0.0] {
        let b = notched_hollow();
        let before = vol(&b);
        let edges = rim(&b, z);
        assert!(!edges.is_empty(), "no rim edge at z = {z}");
        let made = round(&b, &edges, 0.28).unwrap_or_else(|e| panic!("z = {z}: {e}"));
        sound(&format!("z = {z}"), &made);
        let after = vol(&made);
        assert!(
            after < before && after > before - 2.2,
            "z = {z}: {after} from {before}"
        );
    }
}

/// #29714, the pin's engine test `a_rim_blend_beside_a_notch_touching_the_hollow_keeps_the_hollow`
/// (crates/engine/src/tests/robustness.rs), on the same body (the engine builds it by
/// `solid.cylinder`, `solid.shell` of thickness 2.4 and a cutting `solid.box`): its volume is
/// in 21000..22000 (the wall alone, less the notch's bite); a 0.28 round of the rim through
/// (0, -20, 60) takes off at most 2.2 and a 0.28 chamfer of the one through (0, -20, 0) at
/// most 5.0 (`0.28^2 / 2 2 pi 20`), and each leaves less than the body held and more than that
/// less the most.
#[test]
fn probe3_rim_blends_beside_a_notch_touching_the_hollow_keep_the_hollow() {
    let b = notched_hollow();
    let v0 = vol(&b);
    assert!((21_000.0..22_000.0).contains(&v0), "{v0}");
    let rounded = round(&b, &[edge_at(&b, [0.0, -20.0, 60.0])], 0.28).unwrap();
    let chamfered = chamfer(&b, &[edge_at(&b, [0.0, -20.0, 0.0])], 0.28).unwrap();
    for (name, made, most) in [("fillet", rounded, 2.2), ("chamfer", chamfered, 5.0)] {
        let v = vol(&made);
        assert!(v < v0 && v > v0 - most, "{name}: {v} from {v0}");
    }
}
