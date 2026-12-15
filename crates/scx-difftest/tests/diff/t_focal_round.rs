// Written for solidcorex. Apache-2.0.
//! The pin's `the_fuzz_round_near_a_focal_distance_builds_within_its_budget`
//! (`solidcore-ops/tests/blend_overflow_first.rs`; case `pt-b66d1ca16293d90b`, rows PF2076,
//! PF4523): SolidCraft's fuzz body `b27`, edges 28 and 22 of its five-edge tangent chain
//! (record indices) rounded 2.99. Edge 28's face is a 3 mm round already in the body, so the
//! ball's offset tube there is 0.01 across, near the focal distance: the link's end planes hold
//! no centre, and the run on the centre curve ends at the seam balls, where the rail crosses
//! the round's smooth seams and rolls on to the End (row PF2076).
//!
//! Under `Proofs::Sample`, SolidCraft's default. Under Prove the round builds at the same
//! volume, but its certified net is about 12k spans and fails the inner-pole check (PF2287).

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};

/// The pin's volume after the round (its test's figure, `5_550.953_986_400`; its corpus
/// record reads 5550.953984).
const PIN_VOLUME: f64 = 5_550.953_986_400;

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn the_fuzz_round_near_a_focal_distance_builds() {
    let gz = std::fs::File::open(
        super::pin_cases::pin_tests().join("fillets/bodies/866410ecd70d2a8b.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let doc = Document::default();
    let o =
        scx_rig::record::open(&tree(&all["b0"]).unwrap(), &mut PlainCx::new().cx(&doc)).unwrap();
    let p = serde_json::json!({
        "edges": { "kind": "edge", "picked": [{ "index": 28 }, { "index": 22 }] },
        "kind": "round",
        "sizes": [2.99],
        "turn": "mitre",
    });
    let (asks, opts) = {
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        scx_rig::blend::asks(
            "blend_dropping",
            &tree(&p).unwrap(),
            scx_rig::Operand::opened(&o.body, &o.index),
            &cx,
        )
        .map_err(|l| format!("{l:?}"))
        .unwrap()
    };
    let (settings, stop) = (Settings::new().with_proofs(Proofs::Sample), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let before = volume(&o.body);
    let after = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap_or_else(|e| panic!("the round near the focal distance does not build: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&after, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    // the pin's face count
    assert_eq!(after.faces().count(), 16);
    // the round removes 26.371 of 5,577.325: the pin's volume within its test's 1e-6
    let v = volume(&after);
    assert!(v < before, "{v} {before}");
    assert!(
        (v - PIN_VOLUME).abs() <= 1e-6 * v,
        "volume {v}, the pin's {PIN_VOLUME}"
    );
}
