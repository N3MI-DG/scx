// Written for solidcorex. Apache-2.0.
//! A concave round at the apex of a triangular through-hole whose apex edge ends on a disc's
//! rim round (row `PF4687`, a SolidCraft user design): the disc r50 x 10 has its top rim
//! rounded r10 (a torus taking the whole side), and the hole's apex at (0, 42) lies past the
//! torus's inner circle (rho 40), so its vertical edge meets the torus at z = sqrt(96), not the
//! top plane. Rounding that edge r2 puts the ball 2 / sin(a) from the apex (a the half-angle,
//! atan(10 / 42)) and its feet at rho 33.88 < 40: the round's face lies wholly under the top
//! plane, and the round fills the hole's tip. The body is the disc less the triangle with its
//! apex rounded: the top plane and the torus close over the filled tip.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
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

/// The edge whose curve's middle is nearest `q`, within 0.1.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend(body, &asks, cx))
}

/// The disc r50 x 10 with its top rim rounded r10 and the triangle (-10, 0) (10, 0) (0, 42)
/// cut through it.
fn part() -> Brep {
    let disc = made::cylinder(&Frame::WORLD, mm(50.0), mm(10.0), &Document::default())
        .unwrap()
        .body;
    let rim = edge_near(&disc, Point3::new(-50.0, 0.0, 10.0));
    let rounded = round(&disc, vec![rim], 10.0).unwrap().done.body;
    let p = [[-10.0, 0.0], [10.0, 0.0], [0.0, 42.0]];
    let q = |i: usize| Point2::new(p[i % 3][0], p[i % 3][1]);
    let hole = with_cx(|cx| {
        let segs = (0..3).map(|i| Segment::line(q(i), q(i + 1))).collect();
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(-1.0), mm(11.0)), cx)
            .unwrap()
            .body
    });
    with_cx(|cx| boolean(&rounded, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The fill's volume in closed form: the tip region the round leaves, `r^2 (cot a - (pi / 2 -
/// a))` with `r = 2` and `tan a = 10 / 42`, under the top plane `z = 10`, less what the torus
/// takes from it past rho 40 (its height `10 - sqrt(100 - (rho - 40)^2)` over the tip's arc
/// `2 theta(rho) rho`, `theta` the tip's half-width in angle at rho; 0.031892176604, by
/// Simpson's rule to 1e-13).
const FILL: f64 = 114.485_981_986;

/// The r2 round at the apex builds the disc less the triangle with its tip filled (row
/// PF4687, beyond the pin's `TooLarge`, which offers a fit of 0.490188: docs/12
/// `apex-round-past-rim-refused-too-large`, row PF4688): 7 faces, Full clean, a solid, the
/// added volume the closed-form fill to 1e-8. At the pin's fit and below the round builds too.
#[test]
fn the_apex_round_fills_the_tip_under_the_top_plane_and_the_rim_round() {
    let b = part();
    assert_eq!(b.faces().count(), 6);
    let before = vol(&b);
    let apex = edge_near(&b, Point3::new(0.0, 42.0, 96f64.sqrt() / 2.0));
    for (r, fill) in [(2.0, Some(FILL)), (0.49, None), (0.4, None)] {
        let done = round(&b, vec![apex], r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let out = &done.done.body;
        assert_eq!(out.faces().count(), 7, "r {r}");
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
        assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
        assert!(report.is_clean(), "r {r}: {report:?}");
        let added = vol(out) - before;
        assert!(added > 0.0, "r {r}: {added}");
        if let Some(fill) = fill {
            assert!((added - fill).abs() <= 1e-8, "r {r}: {added} vs {fill}");
        }
    }
}
