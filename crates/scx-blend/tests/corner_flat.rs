// Written for solidcorex. Apache-2.0.
//! Two picked edges of a narrow flat whose other faces meet at an angle are one corner (row
//! `PF3962`, ruled by the owner 12-14): rounded as one round tangent to both sides at the asked
//! radius, the flat taken and reported (`FeatureRemoved { Rounded }` and its record), against
//! the closed form: the body less the corner's `L r² (cot(θ/2) - (π - θ)/2)`, the sliver between
//! the flat and the corner inside what the round takes. Unequal radii, chamfers and a flat wider
//! than the bands are answered as before.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, RollWhy, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{MassSpec, RelAccuracy, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    best.1.unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn corner_body(w: f64) -> Brep {
    prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - w],
            [10.0 - w, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    )
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<scx_blend::Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid, "{report:?}");
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn rounded(got: &scx_blend::Blended) -> bool {
    got.done.report.warnings.iter().any(|w| {
        matches!(
            w.kind,
            scx_brep::op::WarningKind::FeatureRemoved {
                how: scx_brep::op::Removal::Rounded
            }
        )
    })
}

#[test]
fn a_flat_narrower_than_both_bands_is_one_corner_at_any_width() {
    // row PF3962: the corner cut back `c` = 0.1 and 0.25 along each side, the flat c sqrt 2
    // wide (each round's band on it is tan(22.5 deg) = 0.414 wide), gives the same quarter
    // round about (9, 9): the block less the sliver less 5 (1 - pi/4), the sliver inside
    for c in [0.1, 0.25] {
        let body = corner_body(c);
        let e1 = edge_at(&body, Point3::new(10.0, 10.0 - c, 2.5));
        let e2 = edge_at(&body, Point3::new(10.0 - c, 10.0, 2.5));
        let got = run(
            &body,
            &[BlendAsk {
                edges: vec![e1, e2],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            }],
        )
        .unwrap();
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            500.0 - 5.0 * (1.0 - core::f64::consts::PI / 4.0),
        );
        assert!(rounded(&got));
        let removed = got.done.body.removed();
        let [r] = removed else { panic!("{removed:?}") };
        // the flat's area, and bound 0: the result is exact, so the mass is not widened
        close(r.area, 5.0 * c * 2.0_f64.sqrt());
        assert!(r.bound.abs() <= 0.0, "{r:?}");
        let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
        let m = mass(
            &got.done.body,
            &MassSpec::new(RelAccuracy::new(1e-12).unwrap()),
            &mut s,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.removed.abs() <= 0.0, "{}", m.removed);
    }
    // cut back 0.3, the flat 0.42 is wider than the bands: two rounds, answered as before
    let body = corner_body(0.3);
    let e1 = edge_at(&body, Point3::new(10.0, 9.7, 2.5));
    let e2 = edge_at(&body, Point3::new(9.7, 10.0, 2.5));
    let got = run(
        &body,
        &[BlendAsk {
            edges: vec![e1, e2],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }],
    );
    assert!(
        got.as_ref()
            .is_err_and(|e| matches!(e, InsertError::TooLarge { .. })),
        "{got:?}"
    );
}

#[test]
fn two_asks_of_one_radius_round_the_corner_as_one() {
    // the two edges in two asks of the same radius: the same corner, the round's face made
    // for the first ask
    let body = corner_body(1e-4);
    let e1 = edge_at(&body, Point3::new(10.0, 9.9999, 2.5));
    let e2 = edge_at(&body, Point3::new(9.9999, 10.0, 2.5));
    let ask = |e: EdgeId| BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let got = run(&body, &[ask(e2), ask(e1)]).unwrap();
    sound(&got.done.body);
    close(
        vol(&got.done.body),
        500.0 - 5.0 * (1.0 - core::f64::consts::PI / 4.0),
    );
    assert!(
        got.made.iter().all(|m| m.ask() == 0 && m.edge() == e2),
        "{:?}",
        got.made
    );
}

#[test]
fn a_flat_at_an_acute_corner_is_rounded_across_it() {
    // a 60 degree corner: the prism (0,0), (10,0), its apex at 60 degrees broken by a flat
    // 0.05 wide; the round r = 1 tangent to both sides takes r^2 (cot 30 - (pi - pi/3) / 2)
    // of section off the sharp triangle along the height 5
    let s3 = 3.0_f64.sqrt();
    let apex = [5.0, 5.0 * s3];
    let w = 0.05;
    // points w / 2 down each side from the apex, a flat between them square to the bisector
    let down = |to: [f64; 2]| {
        let (dx, dy) = (to[0] - apex[0], to[1] - apex[1]);
        let l = (dx * dx + dy * dy).sqrt();
        [apex[0] + dx / l * w, apex[1] + dy / l * w]
    };
    let (pa, pb) = (down([10.0, 0.0]), down([0.0, 0.0]));
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], pa, pb], 5.0);
    let mid = |p: [f64; 2]| Point3::new(p[0], p[1], 2.5);
    let e1 = edge_at(&body, mid(pa));
    let e2 = edge_at(&body, mid(pb));
    let got = run(
        &body,
        &[BlendAsk {
            edges: vec![e1, e2],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }],
    )
    .unwrap();
    sound(&got.done.body);
    let tri = 0.5 * 10.0 * 5.0 * s3 * 5.0;
    let corner = s3 - core::f64::consts::PI / 3.0;
    close(vol(&got.done.body), tri - 5.0 * corner);
    assert!(rounded(&got));
}

#[test]
fn unequal_radii_and_chamfers_on_a_narrow_flat_are_not_one_corner() {
    // row PF3962 takes only rounds of one radius: unequal rounds and chamfers answer as
    // before (no flat taken)
    let body = corner_body(1e-4);
    let e1 = edge_at(&body, Point3::new(10.0, 9.9999, 2.5));
    let e2 = edge_at(&body, Point3::new(9.9999, 10.0, 2.5));
    let two = |a: Size, b: Size, section: Section| {
        run(
            &body,
            &[
                BlendAsk {
                    edges: vec![e1],
                    size: a,
                    section,
                },
                BlendAsk {
                    edges: vec![e2],
                    size: b,
                    section,
                },
            ],
        )
    };
    for got in [
        two(
            Size::Radius(mm(1.0)),
            Size::Radius(mm(1.2)),
            Section::Circle,
        ),
        two(
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
            Section::Chord,
        ),
    ] {
        assert!(got.as_ref().is_err() || !rounded(got.as_ref().unwrap()));
    }
}

/// A rib 5 tall on a 20 x 5 base, its walls drafted `draft` degrees each and its top `top`
/// wide, and its two top edges.
fn rib(top: f64, draft: f64) -> (Brep, [EdgeId; 2]) {
    let t = scx_num::fmath::tan(draft.to_radians());
    let (half_top, half_bot) = (top / 2.0, top / 2.0 + 5.0 * t);
    let body = prism(
        &[
            [-10.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [half_bot, 5.0],
            [half_top, 10.0],
            [-half_top, 10.0],
            [-half_bot, 5.0],
            [-10.0, 5.0],
        ],
        5.0,
    );
    let e1 = edge_at(&body, Point3::new(half_top, 10.0, 2.5));
    let e2 = edge_at(&body, Point3::new(-half_top, 10.0, 2.5));
    (body, [e1, e2])
}

fn r1(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }]
}

fn interacts(got: &Result<scx_blend::Blended, InsertError>) -> bool {
    matches!(
        got,
        Err(InsertError::Unrolled {
            why: RollWhy::Interacts { .. },
            ..
        })
    )
}

#[test]
fn a_rib_whose_walls_meet_within_reach_is_rounded_as_its_pointed_twin() {
    // row PF3962 (12-14): a 0.5 top on walls drafted 10 or 30 degrees; the walls meet 1.42 or
    // 0.43 above the top and the round's feet (r cot(draft) down from there) lie on the walls,
    // so the top is one corner with them: the result is the pointed rib's own R1 round
    for draft in [10.0_f64, 30.0] {
        let (body, [e1, e2]) = rib(0.5, draft);
        let got = run(&body, &r1(vec![e1, e2])).unwrap();
        sound(&got.done.body);
        assert!(rounded(&got));
        // the pointed twin, its apex rounded directly
        let t = scx_num::fmath::tan(draft.to_radians());
        let (half_bot, apex) = (0.25 + 5.0 * t, 10.0 + 0.25 / t);
        let sharp = prism(
            &[
                [-10.0, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [half_bot, 5.0],
                [0.0, apex],
                [-half_bot, 5.0],
                [-10.0, 5.0],
            ],
            5.0,
        );
        let e = edge_at(&sharp, Point3::new(0.0, apex, 2.5));
        let twin = run(&sharp, &r1(vec![e])).unwrap();
        close(vol(&got.done.body), vol(&twin.done.body));
    }
}

#[test]
fn a_rib_whose_walls_meet_past_the_body_answers_as_before() {
    // row PF3962 (12-14): walls drafted 1 degree meet 14.3 above the 0.5 top, and the round's
    // feet would lie 57 mm down them, past the walls: not one corner. The rounds answer as
    // before (Interacts), the top not deleted first
    let (body, [e1, e2]) = rib(0.5, 1.0);
    let got = run(&body, &r1(vec![e1, e2]));
    assert!(interacts(&got), "{got:?}");
}

#[test]
fn a_round_whose_feet_pass_the_side_faces_answers_as_before() {
    // row PF3962 (12-14): a 10 x 3 x 5 block, its corner at (10, 3) broken by a 0.1 flat,
    // both flat edges asked R4: the round's feet lie 4 from the corner, past the 2.9 side
    // face: not one corner, answered as before (Interacts)
    let c = 0.1;
    let body = prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 3.0 - c],
            [10.0 - c, 3.0],
            [0.0, 3.0],
        ],
        5.0,
    );
    let e1 = edge_at(&body, Point3::new(10.0, 3.0 - c, 2.5));
    let e2 = edge_at(&body, Point3::new(10.0 - c, 3.0, 2.5));
    let got = run(
        &body,
        &[BlendAsk {
            edges: vec![e1, e2],
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        }],
    );
    assert!(interacts(&got), "{got:?}");
}
