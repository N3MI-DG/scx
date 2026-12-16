// Written for solidcorex. Apache-2.0.
//! SolidCraft's revolved band cut by a sleeve with a debossed pocket whose floor chamfer meets
//! the rim (PF4608, PF4702; SolidCraft test
//! `cutting_revolved_band_with_debossed_pocket_chamfer_meeting_rim`, chamfer 0.2).
//!
//! The operands are the two bodies SolidCraft hands the boolean, as saved records. The band is
//! the tube between radii 21 and 22 over `4 <= z <= 10`. The sleeve is a cylinder of radius 22
//! with a 2 x 1 rounded slot debossed 0.2 deep at `y = 22`, its floor edge chamfered 0.2: the
//! chamfer meets the rim, and its edge touches the rim at each arc's apex. The band less the
//! sleeve is the pocket: one solid of 12 faces, a frustum of the chamfered slot of about
//! `0.32 + pi (0.5^3 - 0.3^3) / 3 = 0.4226`, a little less over the cylinder of radius 22.
//!
//! Each arc wall of the pocket is a crescent between the rim and the chamfer edge, about 9e-4
//! wide at the straight walls and closing tangentially at the apex. The sampled display plan
//! (the pin's mesher) meshes every face; the proved plan refuses the four crescents (PF5048).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;

fn read(bytes: &[u8]) -> Brep {
    scx_record::decode(bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The pocket, the band less the sleeve under `proofs`, its contract proved.
fn pocket(proofs: Proofs) -> Brep {
    let band = read(include_bytes!("data/pf4702/band.scxb"));
    let sleeve = read(include_bytes!("data/pf4702/sleeve.scxb"));
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&band, &sleeve, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{proofs:?}: contract {e:?}"));
    done.body
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body's size as SolidCraft reads it: its vertices' box diagonal.
fn size(b: &Brep) -> f64 {
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for v in b.vertices() {
        let p = v.point();
        for ((l, h), c) in lo.iter_mut().zip(hi.iter_mut()).zip([p.x, p.y, p.z]) {
            *l = l.min(c);
            *h = h.max(c);
        }
    }
    lo.iter()
        .zip(&hi)
        .map(|(l, h)| (h - l) * (h - l))
        .sum::<f64>()
        .sqrt()
}

/// The faces SolidCraft's validity check's coarse plan (a chord of 1/100 of the size) leaves
/// out under `proofs`.
fn unmeshed(body: &Brep, proofs: Proofs) -> Vec<scx_tess::RefusedFace> {
    let s = size(body);
    let spec = scx_tess::MeshTolerance::chord((s * 0.01).clamp(1e-3, 1.0))
        .spec(s, body.resolution())
        .unwrap();
    let (plan, _) =
        scx_tess::display_plan(body, &spec, proofs, &mut Budget::new(1 << 32), &Stop::new())
            .unwrap();
    plan.unmeshed
}

#[test]
fn the_band_less_the_debossed_sleeve_is_the_pocket() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = pocket(proofs);
        assert_eq!(body.faces().len(), 12, "{proofs:?}");
        let solid: Vec<_> = body.regions().filter(|r| r.is_solid()).collect();
        assert_eq!(solid.len(), 1, "{proofs:?}");
        assert_eq!(solid[0].shells().count(), 1, "{proofs:?}");
        // The planar frustum 0.4226, less a little for the cylinder's curvature (SolidCraft's
        // own bounds).
        let v = volume(&body);
        assert!(v > 0.42 && v < 0.425, "{proofs:?}: volume {v}");
    }
}

#[test]
fn the_pocket_meshes_whole_in_a_sampled_plan() {
    let body = pocket(Proofs::Sample);
    for proofs in [Proofs::Defer, Proofs::Sample] {
        assert_eq!(unmeshed(&body, proofs), Vec::new(), "{proofs:?}");
    }
}

#[test]
#[ignore = "PF5048: the proved plan refuses the four crescent arc walls (Defect Refinement)"]
fn the_pocket_meshes_whole_in_a_proved_plan() {
    let body = pocket(Proofs::Prove);
    assert_eq!(unmeshed(&body, Proofs::Prove), Vec::new());
}
