// Written for solidcorex. Apache-2.0.
//! A thin round's folds are held under Sample only (row PF4501): SolidCraft's `issue_851`
//! `r = 0.001` round (sc-calls body `022aedaea180`), a torus of tube 0.001 on a ring of 21,
//! whose triangles across the tube face away from the surface however finely they are cut.
//! The pin's `mesher::sag::refine` holds every triangle by its sag alone; under
//! `Proofs::Sample` the display fold's decision site (`Owed::SampledDisplayFold`) does the
//! same, draws the round and names it in `PlanStats::folds_held`. Under `Proofs::Prove` and
//! `Proofs::Defer` (which decides as Prove) no fold is held.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::path::PathBuf;

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::units::Length;
use scx_record::{Limits, decode};
use scx_tess::{TessSpec, display_plan};

/// The sc-calls body whose name starts `prefix`.
fn body(prefix: &str, doc: Document) -> Brep {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../scx-difftest/tests/data/sc-calls/bodies");
    let path = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .find(|p| {
            p.file_name()
                .is_some_and(|n| n.to_string_lossy().starts_with(prefix))
        })
        .unwrap_or_else(|| panic!("no body {prefix} in {}", dir.display()));
    decode(&std::fs::read(path).unwrap(), &doc, Limits::default()).unwrap()
}

#[test]
fn a_thin_round_keeps_its_folds_under_sample_only() {
    let doc = Document::default();
    let b = body("022aedaea180", doc);
    // SolidCraft's display spec for the body: chord 1e-3 of its size (66.375), 20 degrees
    let spec = TessSpec::new(Length::from_mm(0.066_375), b.resolution())
        .and_then(|s| s.with_angle(20f64.to_radians()))
        .unwrap();
    let (p, stats) = display_plan(
        &b,
        &spec,
        Proofs::Sample,
        &mut Budget::new(1 << 32),
        &Stop::new(),
    )
    .unwrap();
    assert!(p.unmeshed.is_empty(), "faces left out {:?}", p.unmeshed);
    let held: Vec<usize> = stats.folds_held.iter().map(|f| f.index()).collect();
    assert_eq!(held, [11], "the round alone holds folds");
    assert_eq!(stats.folds_owe(), Some(Owed::SampledDisplayFold));
    let round = p.mesh.face_of.iter().filter(|f| f.index() == 11).count();
    assert!(
        (1..2000).contains(&round),
        "the round drawn coarsely, as the pin draws it: {round}"
    );
    for mode in [Proofs::Prove, Proofs::Defer] {
        let (_, stats) =
            display_plan(&b, &spec, mode, &mut Budget::new(1 << 32), &Stop::new()).unwrap();
        assert!(
            stats.folds_held.is_empty(),
            "{mode:?}: {:?}",
            stats.folds_held
        );
        assert_eq!(stats.folds_basis, None, "{mode:?}");
    }
}
