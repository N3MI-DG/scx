// Written for solidcorex. Apache-2.0.
//! Row PF5768 (Brett's user case 32, via SolidCraft): a sphere of radius 10 cut by a
//! triangle-section coil groove (axis z, base z -16, diameter 20, pitch 8, 4 turns, side 3),
//! both groove rims chamfered by 0.3.
//!
//! `data/coil_groove_sphere_g1066.step` is SolidCraft g1066's body before the chamfer, written
//! by SolidCraft (scx 6275ee1dfc): the sphere and the two flanks, the rims split at the
//! sphere's seam and where the coil's outer side touches the equator, so each rim is three
//! edges and the two meet at the groove's two tips (an acute turn on the sphere).
//!
//! The truth (ruling D59): each rim's chamfer stands off both faces by its distance measured
//! along each face's section curve, constant along the rim, and the two bevels meet at the
//! first crossing past each tip (t2's review 1218zzET). The targets are estimates, not the
//! closed volume: t2's leading removal (the integral of d^2 sin(alpha) / 2 over both rims) is
//! 7.51271 at 0.3 and 0.208686 at 0.05, its curved estimate before the tips are trimmed 7.5230
//! and 0.208744 (1218zzEX); the tip closure's own end effect is not in either, so the
//! tolerances below leave room for it while still rejecting the pin. The pin tapers the
//! setback along each rim (docs/12 `coil-groove-rim-chamfer-tapered-setback`), removing 3.84
//! at 0.3 and 0.105 at 0.05. scx reaches the net side turn at each tip and refuses there (its
//! mitre from the large net's side meeting is not traced): the tip corner's closure is owed on
//! PF5768.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// SolidCraft's volume of the body before the chamfer.
const V0: f64 = 3985.359534850086;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_clean(b: &Brep, what: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{what}: {:?}", found.list);
    assert_eq!(found.class, Class::Solid, "{what}");
}

/// The body before the chamfer, as SolidCraft wrote it.
fn body() -> Brep {
    let text = include_str!("data/coil_groove_sphere_g1066.step");
    let ex = scx_p21::parse(text).unwrap().exchange;
    let doc = Document::default();
    let got = scx_step::import(
        &ex,
        &scx_step::ReadOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert_eq!(got.built.len(), 1);
    assert!(got.built[0].findings.list.is_empty());
    got.built[0].body.clone()
}

/// Each rim's edges (those between the sphere and one flank), by flank.
fn rims(body: &Brep) -> Vec<Vec<EdgeId>> {
    let sphere = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    };
    let mut by: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in body.edges() {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if fs.len() == 2 && sphere(fs[0]) != sphere(fs[1]) {
            let flank = if sphere(fs[0]) { fs[1] } else { fs[0] };
            by.entry(flank).or_default().push(e.id());
        }
    }
    by.into_values().collect()
}

/// The removal of both rims chamfered by `d`, the edges asked in `edges`' order; the result
/// checked Full.
fn removal(body: &Brep, edges: Vec<EdgeId>, d: f64) -> f64 {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    let out = blend_with(body, &ask, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("d {d}: {e}"))
        .done
        .body;
    assert_clean(&out, &format!("d {d}"));
    V0 - vol(&out)
}

/// Both rims, in rim order A B and B A, each rim's edges forward and reversed.
fn orders(body: &Brep) -> Vec<Vec<EdgeId>> {
    let r = rims(body);
    let (a, b) = (r[0].clone(), r[1].clone());
    let rev = |v: &[EdgeId]| v.iter().rev().copied().collect::<Vec<_>>();
    vec![
        [a.clone(), b.clone()].concat(),
        [b.clone(), a.clone()].concat(),
        [rev(&a), rev(&b)].concat(),
    ]
}

#[test]
fn the_g1066_body_imports_as_solidcraft_wrote_it() {
    let b = body();
    assert!((vol(&b) - V0).abs() < 1e-6, "{}", vol(&b));
    assert_eq!(
        (b.faces().count(), b.edges().count(), b.vertices().count()),
        (3, 11, 8)
    );
    let r = rims(&b);
    assert_eq!(r.iter().map(Vec::len).collect::<Vec<_>>(), [3, 3]);
    assert_clean(&b, "imported");
}

#[test]
#[ignore = "PF5768: the groove tip's side turn does not close (its mitre is not traced)"]
fn both_rims_chamfered_by_0_3_take_the_d59_volume() {
    let b = body();
    for edges in orders(&b) {
        let v = V0 - removal(&b, edges, 0.3);
        // an estimate (V0 less t2's curved removal 7.5230 is 3977.8365), +- 0.1 for the tips
        assert!((v - 3977.85).abs() < 0.1, "V {v}");
    }
}

#[test]
#[ignore = "PF5768: the groove tip's side turn does not close (its mitre is not traced)"]
fn both_rims_chamfered_by_0_05_take_the_d59_removal() {
    let b = body();
    for edges in orders(&b) {
        let r = removal(&b, edges, 0.05);
        // an estimate (t2's leading 0.208686, curved 0.208744), +- 0.02 for the tips; the
        // pin's tapered setback removes 0.105
        assert!((r - 0.2087).abs() < 0.02, "removal {r}");
    }
}
