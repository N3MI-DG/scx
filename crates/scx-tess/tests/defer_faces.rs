// Written for solidcorex. Apache-2.0.
//! No face leaves the display (row PF4476): SolidCraft's display plans under `Proofs::Defer`
//! that left faces unmeshed where `Proofs::Prove` meshes them (sc-calls drop
//! `2026-12-16-defer-holes`, its bodies in `scx-difftest`'s `tests/data/sc-calls/bodies`, the two largest in `tests/data/defer_faces`). Under
//! Defer and Sample every face is drawn: a sampled face is refined by at most the pin's
//! `MAX_REFINE` points and then kept as it is, folded or past the chord (the pin's
//! `mesher::sag::refine`, which refuses no face and reads no fold), and a face whose refinement
//! stopped short is named in `PlanStats::over_chord` (`Owed::ThinnedGrid`). The `issue_851`
//! `r = 0.001` round (body `022aedaea180`) is the sc-calls case `mesh/display_plan-83851c007937`
//! alone (its torus took a minute under Defer before TS1's seeds, SD440).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::path::PathBuf;

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_record::{Limits, decode};
use scx_tess::{TessSpec, display_plan, face_index};

/// The sc-calls body whose name starts `prefix`.
fn body(prefix: &str, doc: Document) -> Brep {
    let here = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    // The two largest bodies live here (the sc-calls corpus is at its size budget).
    let local = here.join("tests/data/defer_faces");
    let dir = if std::fs::read_dir(&local)
        .unwrap()
        .any(|e| e.unwrap().file_name().to_string_lossy().starts_with(prefix))
    {
        local
    } else {
        here.join("../scx-difftest/tests/data/sc-calls/bodies")
    };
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

/// The body planned at the capture's chord (resolution 1e-5, no angle) under Prove, Defer and
/// Sample: every face meshed in each, each face of `refused` (unmeshed under Defer before
/// PF4476) drawn under Defer and Sample with triangles, and named in `over_chord` where its
/// refinement stopped short.
fn every_face_drawn(prefix: &str, chord: f64, refused: &[usize]) {
    let doc = Document::default();
    let b = body(prefix, doc);
    let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
    for mode in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let (p, stats) =
            display_plan(&b, &spec, mode, &mut Budget::new(1 << 32), &Stop::new()).unwrap();
        assert!(
            p.unmeshed.is_empty(),
            "{prefix} {mode:?}: faces left out {:?}",
            p.unmeshed
        );
        let mut drawn: Vec<usize> = p.mesh.face_of.iter().map(|f| f.index()).collect();
        drawn.sort_unstable();
        drawn.dedup();
        let live: Vec<usize> = b.faces().map(|f| face_index(f.id()).index()).collect();
        for f in &live {
            assert!(
                drawn.binary_search(f).is_ok(),
                "{prefix} {mode:?}: face {f} has no triangles"
            );
        }
        if mode != Proofs::Prove {
            for f in &stats.over_chord {
                assert!(
                    live.contains(&f.face.index()),
                    "{prefix} {mode:?}: over_chord names a face not live"
                );
            }
            assert!(
                refused.iter().all(|f| drawn.binary_search(f).is_ok()),
                "{prefix} {mode:?}: a face refused before is still not drawn"
            );
        }
    }
}

/// SolidCraft's `a_sliver_rim_along_a_round_on_an_extended_spline_wall_is_certified`: the
/// rim's two procedural walls missed their bound after the most rounds.
#[test]
fn sliver_rim_certified_draws_every_face() {
    every_face_drawn("fddda7543343", 0.319_156_274_675_472_25, &[27, 29]);
}

/// SolidCraft's `a_sliver_rim_rounded_with_certify_off_meshes_every_face`: one wall missed its
/// bound, two folded (kept as they are, as the pin's display plan keeps a folded face).
#[test]
fn sliver_rim_certify_off_draws_every_face() {
    every_face_drawn("c04646f358c5", 0.319_163_408_550_677_15, &[27, 29, 31]);
}

/// SolidCraft's `a_chamfered_internal_thread_in_a_shallow_blind_hole_does_not_cut_the_bottom`
/// (M30x1 fine pitch): the thread's procedural wall.
#[test]
fn fine_thread_draws_every_face() {
    every_face_drawn("ec224f0dc833", 0.813_904_547_705_523_7, &[35]);
}

/// SolidCraft's `taper_follows_the_room_along_the_edge`: the tapered round's wall.
#[test]
fn taper_draws_every_face() {
    every_face_drawn("08993cd2708c", 0.478_984_343_942_964_46, &[6]);
}

/// SolidCraft's `joined_loft_frames_reference_mesh_covers_each_face_once`: a lofted NURBS face.
#[test]
fn joined_loft_draws_every_face() {
    every_face_drawn("de933c66c69f", 0.028_437_341_203_329_202, &[3]);
}

/// The lofted wall of `joined_loft_draws_every_face` (face 15) under Sample (row PF4538): the
/// failing triangles' sides are split as the pin's `mesher::sag::refine` splits them, by its
/// test (the side whose middle sags most), so the lattice's long cells stay long. Inserted into
/// the Delaunay triangulation the face took 79 117 triangles to meet the chord, past the cap
/// (43 439 drawn, named over the chord); split so it is drawn in 9 847 (the pin's own wall
/// 6 488). The triangles the pin's test keeps sag at most 1.064 of the chord by the sampled
/// bound's reading (which scales the sag read by 16/15), and the face is named so.
#[test]
fn joined_loft_wall_is_split_as_the_pin_splits_it() {
    let doc = Document::default();
    let b = body("de933c66c69f", doc);
    let chord = 0.028_437_341_203_329_202;
    let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
    let (p, stats) = display_plan(
        &b,
        &spec,
        Proofs::Sample,
        &mut Budget::new(1 << 32),
        &Stop::new(),
    )
    .unwrap();
    assert!(p.unmeshed.is_empty(), "faces left out {:?}", p.unmeshed);
    let wall = p.mesh.face_of.iter().filter(|f| f.index() == 15).count();
    assert!((1..12_000).contains(&wall), "the wall drawn in {wall}");
    for o in stats.over_chord.iter().filter(|o| o.face.index() == 15) {
        assert!(o.sag.mm() <= chord * 1.07, "the wall's sag {}", o.sag.mm());
    }
}
