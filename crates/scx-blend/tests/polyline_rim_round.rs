// Written for solidcorex. Apache-2.0.
//! Row `PF5581`'s minimal case: a round along an edge written as a polyline (a degree-1 spline
//! through points of its true curve, as a fitted intersection or an import writes it). The
//! half disc `rho <= 10`, `x >= 0`, `0 <= z <= 10`, its top rim (the half circle) written as
//! `N` chords of the arc, each vertex turning the edge by `pi / N`; the faces are the exact
//! plane and cylinder, the chords' sag `10 (1 - cos(pi / 2N))` within the body's resolution.
//! Rounded `r = 0.8`, the ball's centre is `0.8 sqrt 2` off the edge: at every vertex the
//! edge's normal plane tilts by the turn, so stations taken on the edge's planes stand
//! `0.8 sqrt 2 sin(pi / N)` apart across it (1.7e-3 at `N = 2048`), past the tolerance. The
//! round is the arc's exact torus round, its ends on the plane `x = 0` square to it: it
//! removes the corner's section `A = r^2 (1 - pi / 4)` turned half about the axis at its
//! centroid's radius `10 - r (5 / 6 - pi / 4) / (1 - pi / 4)` (Pappus).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const RHO: f64 = 10.0;
const H: f64 = 10.0;
const R: f64 = 0.8;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The half disc `rho <= 10`, `x >= 0`, from `z = 0` to `z = 10`.
fn half_disc() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(p(0.0, RHO), p(0.0, -RHO)),
            Segment::arc(p(0.0, 0.0), p(0.0, -RHO), p(0.0, RHO), Sense::Forward),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(H)), &doc)
        .unwrap()
        .body
}

/// The half disc with its top rim written as `n` chords of its arc, through the arc's points
/// at equal steps of its own parameter, in its direction.
fn polyline_rim(n: usize) -> Brep {
    let doc = Document::default();
    let body = half_disc();
    let id = rim_of(&body);
    let EdgeShape::Curve { curve, interval } = body.edge(id).unwrap().shape() else {
        panic!("a curve rim");
    };
    let [a, b] = [interval.min(), interval.max()];
    let step = (b - a) / n as f64;
    let points: Vec<[f64; 3]> = (0..=n)
        .map(|i| {
            let p = curve.point(if i == n { b } else { a + step * i as f64 });
            [p.x, p.y, p.z]
        })
        .collect();
    let mut knots = vec![a, a];
    knots.extend((1..n).map(|i| a + step * i as f64));
    knots.extend([b, b]);
    let chords = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let mut draft = body.edit();
    draft.edge_mut(id).unwrap().shape = EdgeShape::Curve {
        interval: chords.domain(),
        curve: Curve::Nurbs(Arc::new(chords)),
    };
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// `body`'s top rim rounded `r = 0.8` under Sample, checked Full clean, and what it removes.
fn rounded(body: &Brep) -> f64 {
    let asks = [BlendAsk {
        edges: vec![rim_of(body)],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    }];
    let done = with_proofs(Proofs::Sample, |cx| blend(body, &asks, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let found = with_proofs(Proofs::Sample, |cx| {
        scx_check::check(&done, cx, Scope::Full)
    })
    .unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    vol(body) - vol(&done)
}

/// The top rim of `body`, its arc or the arc's chords: the edge at `z = 10` not a line.
fn rim_of(body: &Brep) -> EdgeId {
    body.edges()
        .find(|g| {
            (g.start().point().z - H).abs() < 1e-9
                && (g.end().point().z - H).abs() < 1e-9
                && !matches!(
                    g.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
        })
        .unwrap()
        .id()
}

/// What the round of the rim removes: the corner's section turned half about the axis (Pappus).
fn removed_truth() -> f64 {
    let area = R * R * (1.0 - PI / 4.0);
    let from_wall = R * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0);
    PI * (RHO - from_wall) * area
}

/// The arc's own rim rounds to the closed form (the control).
#[test]
fn a_round_along_the_arc_rim_is_the_closed_form() {
    let removed = rounded(&half_disc());
    let want = removed_truth();
    assert!((removed - want).abs() <= 1e-6, "{removed} against {want}");
}

/// Row `PF5581`: the round of a rim written as 2048 chords (each vertex turning 1.5e-3, as
/// `hex_nut`'s seam between its r 1 rounds turns 1.2e-3 to 1.8e-3) is the arc's own round: it
/// builds Full clean under Sample, no crease, fold or rail kink at the vertices, and removes
/// the closed form's volume within the chords' sag (1.2e-5 over the round's section, 0.14).
#[test]
fn a_round_along_a_polyline_rim_is_the_arcs_round() {
    let removed = rounded(&polyline_rim(2048));
    let want = removed_truth();
    assert!((removed - want).abs() <= 1e-5, "{removed} against {want}");
}
