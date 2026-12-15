// Written for solidcorex. Apache-2.0.
//! The pin's `a_round_ending_where_a_ball_runs_on_smoothly_past_its_side_edge_ends_on_the_ball`
//! (`solidcore-ops/tests/blend.rs`, T-4956, #25596; case `pt-341ca86fce90dddb`, row PF4523):
//! a housing 174 x 110 with R20 upright corners and its bottom edges rounded R20, so each
//! bottom corner is a ball of R20 about (±67, ±35, 20), shelled, with a flange at each corner
//! whose top is z = 12. At the corner about (67, -35) the flange's top is rounded into the
//! housing R5: that concave round touches the ball along the circle z = 17.6, and the flange's
//! side y = -35 is the plane where the ball meets the short side's round.
//!
//! An R5 round on the flange's top outline (the reporter's 9 picks, turned mitre first) ends
//! at y = -35 where the concave round, the ball and the short side's round meet. The face
//! across the circle is the ball, the short side's round lies between it and the ball's
//! section circle in y = -35, but the ball's sphere holds that circle too: the pin takes the
//! two as one wall (`wall_in_two_faces`, `continued_face_holds_edge`) and ends the round on the
//! ball, its end edge on the sphere. The record is the pin test's own body.

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

/// The pin's volume after the round (its corpus record, `pin built`).
const PIN_VOLUME: f64 = 1_743_393.108_202;

fn housing() -> Brep {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::pin_tests().join("fillets/bodies/38b885776a5d1f5e.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b0"]).unwrap()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `at` (the pin's `edge_at`).
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 64.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The widest recorded accuracy of a vertex or an edge.
fn widest(b: &Brep) -> f64 {
    let v = b
        .vertices()
        .filter_map(|v| v.accuracy())
        .map(|r| r.acc.length().mm());
    let e = b
        .edges()
        .filter_map(|e| e.accuracy())
        .map(|r| r.acc.length().mm());
    v.chain(e).fold(0.0, f64::max)
}

#[test]
fn a_round_ending_where_a_ball_runs_on_smoothly_past_its_side_edge_ends_on_the_ball() {
    let doc = Document::default();
    let b = housing();
    let (before_widest, before) = (widest(&b), volume(&b));
    let picks = [
        [102.0, -65.0, 12.0],
        [100.535_533_905_932_74, -36.464_466_094_067_26, 12.0],
        [
            100.535_533_905_932_72,
            -93.535_533_905_932_72,
            11.999_999_999_999_998,
        ],
        [94.409_673_645_990_84, -35.0, 12.0],
        [72.0, -95.0, 12.0],
        [
            88.077_689_905_207_7,
            -34.999_999_999_999_986,
            13.683_375_209_644_6,
        ],
        [43.464_466_094_067_26, -93.535_533_905_932_74, 12.0],
        [42.0, -74.909_673_645_990_86, 12.0],
        [42.0, -56.077_689_905_207_77, 13.683_375_209_644_6],
    ];
    let edges: Vec<EdgeId> = picks.iter().map(|&p| edge_at(&b, p)).collect();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    let after = blend_with(&b, &[ask], &opts, &mut cx)
        .unwrap_or_else(|e| panic!("the flange's top round does not build: {e:?}"))
        .done
        .body;
    // the import scope here: the corpus case's result is checked at the full scope by the
    // harness (`checks`), which takes minutes
    let report = scx_check::check(&after, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    // every picked edge is convex: the rounds take material off, as much as the pin's
    let v = volume(&after);
    assert!(v < before, "{v} {before}");
    assert!(
        (v - PIN_VOLUME).abs() <= 1e-9 * PIN_VOLUME,
        "volume {v}, the pin's {PIN_VOLUME}"
    );
    // the ends are exact: nothing needs an accuracy wider than the input's
    let after_widest = widest(&after);
    assert!(
        after_widest <= before_widest,
        "{after_widest} {before_widest}"
    );
    // the round's end edge: the one edge from the ball's section circle (y = -35) to the
    // circle z = 17.6, with both ends on the ball and its middle past both; all of it on the
    // ball's sphere
    let centre = Point3::new(67.0, -35.0, 20.0);
    let off_ball = |p: &Point3| ((*p - centre).length() - 20.0).abs();
    let mut ends = 0;
    for e in after.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let points: Vec<Point3> = (0..=16_u32)
            .map(|i| curve.point(interval.evaluate(f64::from(i) / 16.0)))
            .collect();
        let mid = points[8];
        if off_ball(&points[0]) > 1e-6
            || off_ball(&points[16]) > 1e-6
            || mid.x < 80.0
            || mid.y > -35.0 - 1e-3
            || mid.z > 17.6 - 1e-3
        {
            continue;
        }
        ends += 1;
        for p in &points {
            assert!(
                off_ball(p) < 1e-6,
                "the round's end edge leaves the ball at {p:?}: {}",
                off_ball(p)
            );
        }
    }
    assert_eq!(ends, 1, "the round's end edge on the ball");
}
