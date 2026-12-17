// Written for solidcorex. Apache-2.0.
//! The pin's `a_round_wider_than_a_step_rolls_on_its_rim_however_the_cylinders_turn`
//! (`solidcore-ops/tests/tangent_rollover.rs`, #3683; batch D10, row PF5057): the step of
//! `overflow.rs`'s `a_round_wider_than_a_step_rolls_on_the_step_s_sharp_rim` (a boss R5.5 on a
//! disc R7 x 10, the inside rim at `z = 10` rounded r10) built from cylinders turned about their
//! axis by every quarter turn, the lower one also upright or turned over (its axis down, z still
//! 0 to 10), so the two seams meet or sit a quarter or half a turn apart. The round rolls on the
//! disc's sharp rim the same way in all 32: a sound solid of the closed-form volume (Pappus, as
//! `overflow.rs` derives it: 3535.251934799158, the pin's value), with the same kinds of faces.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The closed form of the rounded step (`overflow.rs`).
const ROUNDED_STEP: f64 = 3_535.251_934_799_158;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The cylinder of radius `r` and height `h` on `origin` along `axis`, its frame's x (where its
/// seam lies) turned `quarters` quarter turns about z from +x.
fn cylinder(origin: [f64; 3], axis: Vec3, quarters: usize, r: f64, h: f64) -> Brep {
    let (c, s) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][quarters];
    let at = Point3::new(origin[0], origin[1], origin[2]);
    let f = Frame::new(at, axis, Vec3::new(c, s, 0.0)).unwrap();
    made::cylinder(&f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

/// The edges of the circle of radius 5.5 about the z axis at `z = 10`.
fn rim(body: &Brep) -> Vec<EdgeId> {
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => {
                let o = c.frame().origin();
                o.x.abs() < 1e-9
                    && o.y.abs() < 1e-9
                    && (o.z - 10.0).abs() < 1e-9
                    && (c.radius().mm() - 5.5).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty());
    rim
}

/// The kinds of `body`'s faces' surfaces, sorted.
fn kinds(body: &Brep) -> Vec<String> {
    let mut kinds: Vec<String> = body
        .faces()
        .map(|f| {
            format!("{:?}", f.surface())
                .split(|c: char| !c.is_alphanumeric())
                .next()
                .unwrap_or_default()
                .to_owned()
        })
        .collect();
    kinds.sort();
    kinds
}

#[test]
fn a_round_wider_than_a_step_rolls_on_its_rim_however_the_cylinders_turn() {
    let mut upright: Option<Vec<String>> = None;
    for lower_down in [false, true] {
        for lower_turns in 0..4 {
            for upper_turns in 0..4 {
                let case = format!(
                    "lower down {lower_down}, lower turned {lower_turns}, upper turned {upper_turns}"
                );
                let lower = if lower_down {
                    cylinder([0.0, 0.0, 10.0], -Vec3::Z, lower_turns, 7.0, 10.0)
                } else {
                    cylinder([0.0; 3], Vec3::Z, lower_turns, 7.0, 10.0)
                };
                let upper = cylinder([0.0, 0.0, 10.0], Vec3::Z, upper_turns, 5.5, 20.0);
                let step = with_cx(|cx| {
                    scx_boolean::boolean(&lower, &upper, scx_boolean::BooleanOp::Union, cx)
                })
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .body;
                let asks = [BlendAsk {
                    edges: rim(&step),
                    size: Size::Radius(mm(10.0)),
                    section: Section::Circle,
                }];
                let got = with_cx(|cx| blend(&step, &asks, cx))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                let out = &got.done.body;
                with_cx(|cx| {
                    let report = scx_check::check(out, cx, Scope::Import).unwrap();
                    assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
                    scx_check::contract(out, cx, Contacts::Refused)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                });
                let v = volume(
                    out,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                assert!(
                    (v - ROUNDED_STEP).abs() <= 1e-9 * ROUNDED_STEP,
                    "{case}: volume {v}, closed form {ROUNDED_STEP}"
                );
                let kinds = kinds(out);
                match &upright {
                    None => upright = Some(kinds),
                    Some(upright) => assert_eq!(&kinds, upright, "{case}"),
                }
            }
        }
    }
}
