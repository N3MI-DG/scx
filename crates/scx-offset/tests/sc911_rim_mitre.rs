// Written for solidcorex. Apache-2.0.
//! SolidCraft `engine/src/cmd/features.rs::rim_rounds_mitre_at_inside_and_outside_corners_by_default`
//! (sc-911 G8, row PF4667): a 100 x 60 x 30 block shelled open at the top, every top edge
//! rounded 1 with mitred turns.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::Brep;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc_b11::{chain, edges_at, mm, shelled, vol, with_cx};

fn kinds(b: &Brep) -> BTreeMap<&'static str, usize> {
    let mut m = BTreeMap::new();
    for f in b.faces() {
        let k = match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Torus(_) => "torus",
            _ => "other",
        };
        *m.entry(k).or_default() += 1;
    }
    m
}

fn tray(w: f64, turn: TurnChoice) -> Brep {
    let b = crate::sc_b11::block([0.0; 3], [100.0, 60.0, 30.0]);
    let t = shelled(&b, &[[50.0, 30.0, 30.0]], w).unwrap();
    let picks = [
        [50.0, 0.0, 30.0],
        [50.0, 60.0, 30.0],
        [0.0, 30.0, 30.0],
        [100.0, 30.0, 30.0],
        [50.0, w, 30.0],
        [50.0, 60.0 - w, 30.0],
        [w, 30.0, 30.0],
        [100.0 - w, 30.0, 30.0],
    ];
    let edges = chain(&t, &edges_at(&t, &picks));
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(&t, &[ask], &opts, cx))
        .unwrap_or_else(|e| panic!("{w} {turn:?}: {e:?}"))
        .done
        .body
}

/// The closed-form volume of SolidCraft's test: the shelled block less a `1 - pi/4` corner
/// section along every rim, the 4 outer and 4 inner ones meeting at the mitres.
fn want(w: f64) -> f64 {
    let a = 1.0 - core::f64::consts::FRAC_PI_4;
    let inside = (100.0 - 2.0 * w) * (60.0 - 2.0 * w);
    let rims = 320.0 + 2.0 * (100.0 - 2.0 * w + 60.0 - 2.0 * w);
    180_000.0 - inside * (30.0 - w) - a * rims
}

/// Row PF4667 (accepted expectation): at w = 3 the 8 rims are 8 cylinders, as on the pin. At
/// w = 2 the radius-1 rounds take the 2-wide wall top whole: each side's outer and inner round
/// share axis and radius, so they are one half-cylinder face, 4 in all, where the pin keeps a
/// redundant smooth seam between two quarter faces (8). Volumes match the closed form (and the
/// pin's) either way.
#[test]
fn rims_mitre_and_a_consumed_top_is_one_face_per_side() {
    for (w, cylinders) in [(3.0, 8), (2.0, 4)] {
        for turn in [TurnChoice::Mitre, TurnChoice::MitreFirst] {
            let b = tray(w, turn);
            let report = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full).unwrap());
            assert!(report.is_clean(), "{w} {turn:?}: {report:?}");
            let k = kinds(&b);
            assert_eq!(k.get("cylinder"), Some(&cylinders), "{w} {turn:?}: {k:?}");
            assert_eq!(k.get("torus"), None, "{w} {turn:?}: {k:?}");
            let (v, want) = (vol(&b), want(w));
            assert!(
                (v - want).abs() < 1e-9 * want,
                "{w} {turn:?}: {v} against {want}"
            );
        }
    }
}
