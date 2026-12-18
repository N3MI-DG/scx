// Written for solidcorex. Apache-2.0.
//! A blend's edge pick at a vertex where two pieces of a spline meet on a tapered extrusion
//! (row PF5574): SolidCraft's `model_cache` test
//! `a_fast_model_saved_without_the_face_list_marks_its_blends_and_certify_on_rebuilds_them`
//! extrudes a profile of three lines and a spline through five points (four cubic pieces)
//! 20 mm with a 0.3 degree taper, built fast (Certify geometry off), and rounds the edge picked
//! at (30, 20, 20), where the second and third pieces meet. The walls are draft walls, which
//! the edge-angle proof cannot read: the pick reads the seam between the two walls at
//! stations, as the pin does, passes over it as smooth and takes a top edge. (The round of
//! that edge, traced against a draft wall, is a later step of the same test.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{PickRule, Tie, pick_by_points, proof_reads, tangent_sampled};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc::{frame, p2};

/// SolidCraft's blend picks' smooth angle: half a degree.
const SMOOTH: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// `f` under an operation context with `proofs` (SolidCraft's Certify geometry off is Sample).
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The test's profile as SolidCraft hands it to scx: the spline's four cubic pieces (each
/// piece's inner control points a sixth of the chord to its neighbours' through points along,
/// the spline's Catmull-Rom form), then the three lines, extruded 20 with a 0.3 degree taper.
fn tapered() -> Brep {
    let c = |q: [[f64; 2]; 4]| {
        Segment::cubic(
            p2(q[0][0], q[0][1]),
            p2(q[1][0], q[1][1]),
            p2(q[2][0], q[2][1]),
            p2(q[3][0], q[3][1]),
        )
    };
    let outline = vec![
        c([[60.0, 20.0], [55.0, 25.0], [50.0, 30.0], [45.0, 30.0]]),
        c([[45.0, 30.0], [40.0, 30.0], [35.0, 25.0], [30.0, 20.0]]),
        c([[30.0, 20.0], [25.0, 15.0], [20.0, 10.0], [15.0, 10.0]]),
        c([[15.0, 10.0], [10.0, 10.0], [5.0, 15.0], [0.0, 20.0]]),
        Segment::line(p2(0.0, 20.0), p2(0.0, 0.0)),
        Segment::line(p2(0.0, 0.0), p2(60.0, 0.0)),
        Segment::line(p2(60.0, 0.0), p2(60.0, 20.0)),
    ];
    with_proofs(Proofs::Sample, |cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
        let t = scx_taper::Taper::new(-(0.3f64.to_radians()), CORNER);
        scx_taper::extrude(&region, &f, span, t, cx).unwrap().body
    })
}

const CORNER: scx_planar::Corner = scx_planar::Corner::Round;

fn procedural(b: &Brep, f: scx_brep::FaceId) -> bool {
    matches!(b.face(f).unwrap().surface(), Surface::Procedural(_))
}

/// The edge both of whose faces are walls of the spline, through `p`: the seam at a vertex.
fn seam_at(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .filter(|e| e.fins().all(|f| procedural(b, f.face)))
        .find(|e| {
            e.ends()
                .iter()
                .any(|v| b.vertex(*v).unwrap().point().distance(p) < 0.2)
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

#[test]
fn a_pick_where_two_spline_pieces_meet_on_a_tapered_extrusion_takes_a_top_edge() {
    let b = tapered();
    let at = Point3::new(30.0, 20.0, 20.0);
    let rule = PickRule {
        tie: Tie::First,
        smooth: Some(SMOOTH),
    };
    let picked = pick_by_points(
        &b,
        &[at],
        EntityKind::Edge,
        Length::from_mm(3.0),
        rule,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let Some(Entity::Edge(e)) = picked.entity_of(0) else {
        panic!("{picked:?}")
    };
    // a top edge: one wall of the spline and the top cap, not the seam between two walls
    let walls = b
        .edge(e)
        .unwrap()
        .fins()
        .filter(|f| procedural(&b, f.face))
        .count();
    assert_eq!(walls, 1, "{picked:?}");
    assert_eq!(picked.owed, Some(Owed::TangentSampled));
    // The seam between the second and third pieces is smooth: both pieces leave (30, 20) along
    // (-1, -1) with no curvature (each's end second difference is zero), so the two draft walls
    // share their normal along it. A top edge meets the cap at about a right angle.
    let seam = seam_at(&b, at);
    assert!(!proof_reads(&b, seam));
    let sampled =
        |e: EdgeId| tangent_sampled(&b, e, SMOOTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(sampled(seam), Some(true));
    assert_eq!(sampled(e), Some(false));
}
