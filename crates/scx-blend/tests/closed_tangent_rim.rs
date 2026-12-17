// Written for solidcorex. Apache-2.0.
//! A round over the rim of a vertical hole through the grooved part of solidcore #18823 (row
//! `PF4534`): a prism whose top slopes down to the front, a groove of radius 3 cut along the
//! slope, the groove's two rims rounded at 1, then a hole of radius `r` straight down through
//! `(x0, -5)` on the slope. The hole crosses one rim's round, so its rim is a closed chain of
//! five links, tangent at each joint: on the slope, on the round, on the groove's wall and
//! back.
//!
//! At the joint where the round's link meets the slope's, the round's rail crosses the
//! round's tangent edge onto the slope before the links meet, so both links end on one
//! section there: the slope link's section holding the ball of the round link's crossing
//! (rows `PF1006`, `PF1017`). The two links' rounds put that section's arc at different
//! parameters (the slope's net a two-span circle, the round's net its own), up to 2e-4 apart
//! at a 0.1 round, under the pin's slip reach (50 tolerances) but past the intersection
//! tolerance the Join is checked to. The pin keeps its line there; scx refused it as
//! `Unbounded`. The round's face now takes the shared section lifted onto it, the pin's route
//! for a slipped line.
//!
//! The pin builds all four at 0.1 (pin probe, `blend(Round, Corners::Filled)`): its removed
//! volumes are below, with its face counts (scx makes 17 faces: the pin splits the tangent
//! rim's faces at the groove's seams).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The prism with the groove along its slope, the groove's two rims rounded at 1.
fn grooved(cx: &mut Cx<'_>) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let profile = [
        p(-10.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 15.0),
        p(0.0, 15.0),
        p(-10.0, 5.0),
    ];
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile in the (y, z) plane, its slope `z = y + 15`, extruded along x from -10
    // to 10
    let side = Frame::new(
        Point3::new(-10.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let prism = made::extrude(&region, &side, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    // the groove's axis 2.5 below the slope `z = y + 15`, from below it to past its top
    let h = 0.5_f64.sqrt();
    let o = Point3::new(0.0, -10.0 - 12.5 * h, 5.0 - 7.5 * h);
    let along = Frame::new(o, Vec3::new(0.0, h, h), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let groove = made::cylinder(&along, mm(3.0), mm(40.0), &doc)
        .unwrap()
        .body;
    let cut = boolean(&prism, &groove, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    // the groove's rims: the two lines on the slope at |x| = sqrt(9 - 6.25)
    let x = (9.0_f64 - 6.25).sqrt();
    let rims: Vec<EdgeId> = cut
        .edges()
        .filter(|e| {
            let ends = [e.start().point(), e.end().point()];
            (ends[0].x - ends[1].x).abs() < 1e-6
                && ends
                    .iter()
                    .all(|p| (p.x.abs() - x).abs() < 1e-6 && (p.z - p.y - 15.0).abs() < 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rims.len(), 2);
    let ask = BlendAsk {
        edges: rims,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    blend_with(&cut, &[ask], &BlendOptions::default(), cx)
        .unwrap()
        .done
        .body
}

/// The grooved part less the hole of radius `r` straight down through `(x0, -5)` on the
/// slope, and the hole's rim on the part's top: its edges at `r` from the axis above
/// `z = 2`.
fn holed(r: f64, x0: f64, cx: &mut Cx<'_>) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let part = grooved(cx);
    let axis = Frame::new(
        Point3::new(x0, -5.0, -4.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let hole = made::cylinder(&axis, mm(r), mm(28.0), &doc).unwrap().body;
    let body = boolean(&part, &hole, BooleanOp::Subtract, cx).unwrap().body;
    let off = |p: Point3| hypot(p.x - x0, p.y + 5.0);
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|&p| p.z > 2.0 && (off(p) - r).abs() < 1e-4)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 5, "r {r} x0 {x0}: the rim's links");
    (body, rim)
}

/// The rim of the hole `(r, x0)` rounded at `radius` under `proofs` builds a solid, clean by
/// the contract, that takes the pin's volume `removed`. The two differ by the rounds' nets
/// (sampled under Sample): within `within` mm^3, under the zone (1e-5 mm) over the round's
/// area (about 1 mm^2 at 0.1).
fn judge(r: f64, x0: f64, radius: f64, proofs: Proofs, removed: f64, within: f64) {
    judge_as(
        r,
        x0,
        Size::Radius(mm(radius)),
        Section::Circle,
        proofs,
        removed,
        within,
    );
}

/// [`judge`] for a blend of `size` and `section`.
fn judge_as(
    r: f64,
    x0: f64,
    size: Size,
    section: Section,
    proofs: Proofs,
    removed: f64,
    within: f64,
) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (part, rim) = holed(r, x0, &mut cx);
    let ask = BlendAsk {
        edges: rim,
        size,
        section,
    };
    let body = blend_with(&part, &[ask], &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("r {r} x0 {x0} {proofs:?}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(
        report.class,
        Class::Solid,
        "r {r} x0 {x0} {proofs:?}: {report:?}"
    );
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    let got = mass(&part) - mass(&body);
    assert!(
        (got - removed).abs() < within,
        "r {r} x0 {x0} {proofs:?}: removed {got}, the pin {removed}"
    );
}

/// The pin's removed volumes at a 0.1 round, with its face counts.
const CASES: [(f64, f64, f64, usize); 4] = [
    (1.0, 1.66, 0.035_383_167, 18),
    (1.0, 2.2, 0.038_838_773, 19),
    (1.5, 1.66, 0.048_402_581, 18),
    (2.0, 1.9, 0.062_634_444, 20),
];

#[test]
fn a_round_over_a_rim_rolling_onto_the_slope_before_the_join_builds_as_the_pin() {
    for (r, x0, removed, _faces) in CASES {
        judge(r, x0, 0.1, Proofs::Prove, removed, 1e-6);
    }
}

#[test]
fn a_round_over_a_rim_rolling_onto_the_slope_before_the_join_builds_under_sample() {
    for (r, x0, removed, _faces) in CASES {
        judge(r, x0, 0.1, Proofs::Sample, removed, 1e-6);
    }
}

/// Row `PF4535`: at a 0.4 round on the hole (1.5, 1.66) the link on the groove's wall is
/// traced on its centre curve (its planes may fold, row `PF1087`), so it ends on its centre
/// curve's sections. It was read on its edge through the group's joined spine, ending off the
/// section its neighbour's moved joint holds, and the wall face's rails left two pieces over
/// one span (`Loop`). It left its group (row `PF4535` slice 1), and
/// builds at the pin's volume (pin probe: 0.774 882 321, 20 faces; scx 18, the pin splits
/// the tangent rim's faces at the groove's seams), within 2e-6 mm^3 (about 10 mm^2 of
/// round at the zone's 1e-5 mm, sampled nets). Row `PF4568` then made it a later member
/// again, read onto the joined spine by its end balls (Prove below).
#[test]
fn a_round_whose_wall_link_runs_on_its_centre_curve_builds_under_sample() {
    judge(1.5, 1.66, 0.4, Proofs::Sample, 0.774_882_321, 2e-6);
}

/// Row `PF4568`: the round of `PF4535` under Prove. The wall link on its centre curve is a
/// later member of the slope's group, its end away from the slope read onto the group's
/// joined spine at the section holding its own ball there (the section its neighbour's moved
/// joint holds): the pin's one solver on one spine for the smooth sequence
/// (`create_smooth_edge_sequence`). It builds at the pin's volume.
#[test]
fn a_round_whose_wall_link_runs_on_its_centre_curve_builds_as_the_pin() {
    judge(1.5, 1.66, 0.4, Proofs::Prove, 0.774_882_321, 2e-6);
}

/// Equal-distance chamfers over the rim: `(r, x0, distance, removed, pin)`. The removed
/// volume is the chamfer held from the edge (rows `PF4992`, `PF5145`, rulings D50 b and D59:
/// each foot the distance asked from the rim's point along its face's section in the plane
/// square to the rim, the section's arc length; held straight from the rim, research 88
/// "PF5145 slice 2", they removed 0.14159440, 0.20952666 and 0.62424320), derived
/// independently of scx: the sections in the rim's normal planes, each the region between the
/// two faces' section curves (the top read from the slope, the rim's round and the groove in
/// closed form) and the chord between the feet, swept along the rim (the area less the
/// rim's curvature against the section's first moment), Gauss-Legendre between the rim's
/// joints, each foot's arc by polylines of 64 and 128 chords (Richardson), converged to 1e-7
/// (research 88, "PF5145 slice 3").
/// The same integrator with the pin's law (setbacks back from where the feet's tangent lines
/// meet, #30528) gives 0.149088, 0.217229 and 0.651495 against the pin's own volumes
/// `pin` (pin probe, `solid.chamfer` with its distance), within 0.03%: the pin's law misses
/// the distance asked on the round (r 1) and the groove (r 3) by up to 5% of the volume
/// (docs/12 `chamfer-held-at-feet-short-on-a-round`). The pin's 0.3 on the hole (1.5, 1.66)
/// (0.501 448 903) still refuses here, `TooLarge` named after a `Trim` at the joint between
/// the slope's two links, with or without the group: row `PF4642`.
const CHAMFERS: [(f64, f64, f64, f64, f64); 3] = [
    (1.0, 1.66, 0.2, 0.141_549_80, 0.149_038_635),
    (1.5, 1.66, 0.2, 0.209_492_35, 0.217_224_697),
    (2.0, 1.9, 0.3, 0.624_084_38, 0.651_668_002),
];

/// Rows `PF4568`, `PF5145`: a chamfer held at every station puts its feet at its centre's
/// own feet, so the wall link on its centre curve meets its neighbours on the sections
/// holding its own end balls; held from the edge on every link (the rim's round and groove
/// bend in the section), the links' feet meet at the rolled crossings. The chamfers build at
/// the derived volumes (above), under Prove (here) and Sample (below), within 2e-6 mm^3 (the
/// zone over the chamfer's area, sampled nets); they refused `Rib` (a Join's ribs about 6e-3
/// apart) or, after `PF4535` slice 1, `Loop`.
#[test]
fn a_chamfer_whose_wall_link_runs_on_its_centre_curve_builds_under_prove() {
    for (r, x0, d, removed, _pin) in CHAMFERS {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        judge_as(r, x0, size, Section::Chord, Proofs::Prove, removed, 2e-6);
    }
}

/// [`a_chamfer_whose_wall_link_runs_on_its_centre_curve_builds_under_prove`] under Sample.
#[test]
fn a_chamfer_whose_wall_link_runs_on_its_centre_curve_builds_under_sample() {
    for (r, x0, d, removed, _pin) in CHAMFERS {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        judge_as(r, x0, size, Section::Chord, Proofs::Sample, removed, 2e-6);
    }
}
