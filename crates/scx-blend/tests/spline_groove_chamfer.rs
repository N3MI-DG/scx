// Written for solidcorex. Apache-2.0.
//! A concave chamfer whose rail is nowhere on its face (row PF4500): SolidCraft's
//! `thin_groove_with_spline_corner_walls_chamfers_past_its_rim` (`tests/data/
//! spline_groove_chamfer.txt`), the chamfer 0.3 of a thin groove's floor loop whose walls meet
//! at spline corners. Each floor face is narrower than the chamfer everywhere, its other edges
//! convex rims (`rims_of_face`): the pin's concave-overflow trim fills the floor up to the walls
//! past them, fails to build, and its retry with the trim off refuses the overflow by its
//! class (`ConcaveOverflow`). scx does not build the fill either (the curved edge's
//! `RollWhy::NotLine`); under Sample, its refusal asks the pin's judgement with the trim off,
//! which finds the overflow, and names the largest size whose rails stay on the overflowing
//! edge's faces (0.2436, which builds), where the pin names none. Under Prove the judgement has
//! no certified arm: the crease trim's refusal stands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_surface::blend::Section;

fn part() -> (Brep, Document) {
    let text = include_str!("data/spline_groove_chamfer.txt");
    let part =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    let doc = Document::with_resolution(part.resolution());
    (part, doc)
}

fn chamfer(body: &Brep, doc: Document, d: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let edges = [69, 70, 68, 63, 67, 64, 66, 65]
        .map(EdgeId::from_raw)
        .to_vec();
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    let settings = Settings::new().with_proofs(proofs);
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// The chamfer 0.3: refused under Sample as too large, naming 0.2436 on the first floor edge,
/// a size that builds Full-clean; under Prove, the crease trim's `NotLine`.
#[test]
fn a_spline_groove_floor_chamfer_past_its_rims_is_refused_by_the_pins_retry() {
    let (body, doc) = part();
    let first = EdgeId::from_raw(69);
    let fits = match chamfer(&body, doc, 0.3, Proofs::Sample) {
        Err(InsertError::TooLarge { edge, fits, .. }) => {
            assert_eq!(edge, first);
            assert!((fits - 0.243_622_388_744).abs() < 1e-9, "{fits}");
            fits
        }
        other => panic!("{other:?}"),
    };
    assert!(matches!(
        chamfer(&body, doc, 0.3, Proofs::Prove),
        Err(InsertError::Unrolled { .. })
    ));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let built = chamfer(&body, doc, fits, proofs).unwrap();
        let settings = Settings::new();
        let stop = Stop::new();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&built, &mut cx, Scope::Full).unwrap();
        assert!(found.is_clean(), "{proofs:?}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{proofs:?}");
    }
}
