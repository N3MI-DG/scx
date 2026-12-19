// Written for solidcorex. Apache-2.0.
//! The stepped block's tangent chain rounded across its narrowing face (row `PF5748`):
//! SolidCraft's `small_fillet_arc_midpoint_on_a_large_stepped_block_is_accepted_for_fillet_and_chamfer`
//! reduced to plain values.
//!
//! The body is a block `[15, 415] x [0, 60] x [-40, 0]` joined with a step
//! `[0, 30] x [20, 60] x [-20, 0]`. Its top edge at `y = 20`, `x` in `[0, 15]`, is chamfered 5,
//! and the chamfer's top edge is rounded 2. On the face `x = 15` this leaves a tangent chain
//! from the top: the convex top line `(15, 0..25.83, 0)` (`B1`), the concave arc of the
//! round, radius 2 about `(15, 25.83, -2)` (`B2`), and the concave chamfer line on to
//! `(15, 20, -5)`. `B1` and the arc meet tangent at `V = (15, 25.83, 0)`, where the top face
//! narrows to zero width: the pin's Mixed corner of rounds, which it never builds as a corner.
//! It builds a round of 0.3 over the chain by its Roll-over (#22151, row `PF22`): every asked
//! edge but the arc first, then what is left of the arc with `B1`'s end arc. That second
//! pass's round ends where the chamfer line's round, built in the first pass, ends: its end
//! section lies along that round's end rib, on its end face's boundary, which the end's fit
//! reads as on the face (`end_fits`, the pin's section classification).
//!
//! The volumes added are the pin's (a04dce878a, with SolidCraft's fixes on, as the app runs
//! it), the same calls on the same part. Each is met within the resolution times the area of
//! the faces the round makes: every made face lies within the resolution of its exact
//! surface, so the volume it bounds moves by no more than that.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edge passing nearest `q`, and how near (sampled at 401 points along each edge, so
/// within half a step of the truth).
fn edge_near(body: &Brep, q: Point3) -> (EdgeId, f64) {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let d = (0..=400)
                    .map(|i| {
                        let t = interval.min()
                            + (interval.max() - interval.min()) * f64::from(i) / 400.0;
                        (curve.point(t) - q).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                Some((e.id(), d))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

fn blended(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    section: Section,
) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    with_cx(|cx| blend(body, &asks, cx))
}

/// The stepped block, chamfered 5 and rounded 2 along the step's top edge.
fn stepped() -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let block = made::block(&at(15.0, 0.0, -40.0), [mm(400.0), mm(60.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let step = made::block(&at(0.0, 20.0, -20.0), [mm(30.0), mm(40.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &step, BooleanOp::Union, cx).unwrap().body);
    let (e, d) = edge_near(&body, Point3::new(7.5, 20.0, 0.0));
    assert!(d < 1e-9, "{d}");
    let body = blended(
        &body,
        vec![e],
        Size::Chamfer(Chamfer::Equal(mm(5.0))),
        Section::Chord,
    )
    .unwrap()
    .done
    .body;
    let (e, d) = edge_near(&body, Point3::new(7.5, 25.0, 0.0));
    assert!(d < 1e-9, "{d}");
    blended(&body, vec![e], Size::Radius(mm(2.0)), Section::Circle)
        .unwrap()
        .done
        .body
}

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

/// The top line, the arc and the chamfer line on `x = 15` (module docs).
fn chain(body: &Brep) -> [EdgeId; 3] {
    [
        Point3::new(15.0, 12.0, 0.0),
        // the arc's middle, to 1e-3
        Point3::new(15.0, 25.063, -0.152),
        Point3::new(15.0, 22.5, -2.5),
    ]
    .map(|q| {
        let (e, d) = edge_near(body, q);
        assert!(d < 0.05, "{q:?}: {d}");
        e
    })
}

/// Rounds 0.3 on the edges `pick` names of [`chain`] meet the pin's volume added, `pin`, and
/// the body is a clean solid.
fn meets_the_pin(pick: &[usize], pin: f64) {
    let body = stepped();
    let edges = chain(&body);
    let asked: Vec<EdgeId> = pick.iter().map(|&i| edges[i]).collect();
    let out = blended(&body, asked, Size::Radius(mm(0.3)), Section::Circle)
        .unwrap_or_else(|e| panic!("{pick:?}: {e}"));
    let b = &out.done.body;
    let added = vol(b) - vol(&body);
    let made: f64 = out
        .made
        .iter()
        .map(|m| {
            face_area(
                b.face(m.face()).unwrap(),
                RelAccuracy::new(1e-8).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    let bound = Document::default().resolution().approx().mm() * made;
    assert!(
        (added - pin).abs() <= bound,
        "{pick:?}: added {added:.10}, pin {pin:.10}, bound {bound:e}"
    );
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "{pick:?}");
}

/// The whole chain: the Roll-over's two passes (module docs), the SolidCraft case.
#[test]
fn the_stepped_block_s_tangent_chain_rounds_over_its_narrowing_face_as_the_pin() {
    meets_the_pin(&[0, 1, 2], -0.360_697_866_7);
}

/// The Roll-over's first pass alone: the top line and the chamfer line.
#[test]
fn the_stepped_block_s_top_and_chamfer_lines_round_as_the_pin() {
    meets_the_pin(&[0, 2], -0.370_661_662_2);
}

/// The top line alone: its round runs out at `V`, where the top narrows to nothing.
#[test]
fn the_stepped_block_s_top_line_rounds_out_at_the_narrowing_as_the_pin() {
    meets_the_pin(&[0], -0.489_938_806_7);
}

/// The top line and the arc: the cusp rolled over, with no first-pass round at the arc's
/// far end.
#[test]
fn the_stepped_block_s_top_line_and_arc_roll_over_as_the_pin() {
    meets_the_pin(&[0, 1], -0.470_712_526_7);
}
