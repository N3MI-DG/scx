// Written for solidcorex. Apache-2.0.
//! A rolling-ball round traced along a draft wall across the smooth seams to the next pieces'
//! walls (row PF5601): SolidCraft's `model_cache` test
//! `a_fast_model_saved_without_the_face_list_marks_its_blends_and_certify_on_rebuilds_them`
//! rounds, at r 2, a top edge of a profile of three lines and a spline through five points
//! (four cubic pieces) extruded 20 mm with a 0.3 degree taper, built fast (Certify geometry
//! off) and then proved. Each piece's wall is a draft wall (a procedural face with no net);
//! the round's rail on one wall reaches the smooth seam onto the next piece's wall at the
//! edge's ends, where the square system of the crossing has a double root. The rail's foot
//! crosses the seam where its own parameter crosses the seam's iso line, as the pin
//! classifies its rail on the face in `uv`.
//!
//! The pin (6ead6f50ca, SolidCraft's `kernel-solidcore`: `extrude_tapered` of the same four
//! cubics and three lines with round corners, then `fillet` of the edge nearest
//! (37.5, 26.9, 20) at r 2) gives 16 faces, the extrusion 24182.228541325694 mm^3 and the
//! round removing 15.79379082059313 mm^3 of it: the one piece's top edge, its round ending
//! at the smooth seams to the neighbouring pieces.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Proofs, Scratch};
use scx_brep::{Brep, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_planar::Corner;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc_taper_spline_pick::{tapered_with, with_proofs};

/// The pin's extrusion volume (module docs).
const PIN_EXTRUDED: f64 = 24182.228541325694;
/// The volume the pin's round removes (module docs).
const PIN_REMOVED: f64 = 15.79379082059313;

#[test]
fn a_round_along_a_tapered_spline_wall_crosses_the_smooth_seams_to_the_next_walls() {
    let b = tapered_with(Corner::Round);
    let e = top_edge(
        &b,
        Point3::new(45.0, 30.0, 20.0),
        Point3::new(30.0, 20.0, 20.0),
    );
    let res = Resolution::DEFAULT.zone().mm();
    // a volume is within the body's resolution times the area of the faces that bound it:
    // the extrusion's under 2 x 60 x 31 of caps and 2 x (60 + 20 + 20) x 20 of walls (the
    // spline is shorter than its control polygon, 2 x 30), the round's face under a quarter
    // turn of radius 2 along the piece's 20 mm
    let walls = 2.0 * 60.0 * 31.0 + 2.0 * 100.0 * 20.0;
    let round = core::f64::consts::FRAC_PI_2 * 2.0 * 20.0;
    let v0 = mass(&b);
    assert!((v0 - PIN_EXTRUDED).abs() <= res * walls, "{v0}");
    let mut made = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        };
        let (out, report) = with_proofs(proofs, |cx| {
            let out = blend_with(&b, &[ask], &BlendOptions::default(), cx)
                .unwrap_or_else(|err| panic!("{proofs:?}: {err:?}"))
                .done
                .body;
            let report = scx_check::check(&out, cx, Scope::Full).unwrap();
            (out, report)
        });
        assert_eq!(report.class, Class::Solid, "{proofs:?}");
        assert!(report.is_clean(), "{proofs:?}: {report:?}");
        if proofs == Proofs::Prove {
            assert!(report.is_proved(), "{report:?}");
        }
        // the walls, caps and corner cones, the round and its two ends at the seams
        assert_eq!(out.faces().count(), 16, "{proofs:?}");
        let v = mass(&out);
        let removed = v0 - v;
        assert!(
            (removed - PIN_REMOVED).abs() <= res * (walls + round),
            "{proofs:?}: removed {removed}, the pin {PIN_REMOVED}"
        );
        made.push(v);
    }
    // SolidCraft's test: the same round built fast and proved
    assert!((made[0] - made[1]).abs() < 1e-6 * made[1], "{made:?}");
}

fn mass(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(b, rel, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The top edge of a spline wall from near `p` to near `q` (the taper moves the top
/// edge's ends inwards by tan 0.3 deg x 20 = 0.105 mm).
fn top_edge(b: &Brep, p: Point3, q: Point3) -> EdgeId {
    let near = |v: scx_brep::VertexId, x: Point3| b.vertex(v).unwrap().point().distance(x) < 0.5;
    b.edges()
        .filter(|e| {
            e.fins()
                .filter(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Procedural(_)))
                .count()
                == 1
        })
        .find(|e| {
            let [s, t] = e.ends();
            (near(s, p) && near(t, q)) || (near(s, q) && near(t, p))
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}
