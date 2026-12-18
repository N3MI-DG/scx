// Written for solidcorex. Apache-2.0.
//! The top rim of an elliptic prism, rounded or chamfered all round (row `BL31`'s truth).
//! The rim is four quarter-ellipse edges, one closed chain whose joins are smooth; each
//! side face is the next quarter's continuation, so a rail on a side face that reaches a
//! join runs on onto the next face (the seam between them is tangent to the rail there,
//! a double root no crossing test certifies).
//!
//! The volume is a closed form (Pappus along a planar spine): a section of area `A` whose
//! centroid stands `c` in from the edge, swept around a convex closed edge of length `L`
//! in its normal planes, removes `A (L - 2 pi c)` (the curvature integrates to `2 pi`;
//! exact while the size stays under the least radius of curvature, `b² / a` = 3.6 here):
//!
//! - a round `r`: the spandrel, `A = r² (1 - pi/4)`, `c = r (10 - 3 pi) / (3 (4 - pi))`;
//! - an equal chamfer `d`: the triangle, `A = d²/2`, `c = d/3`.
//!
//! `L` is the ellipse's perimeter, the trapezoid rule over its whole turn (a periodic
//! analytic integrand, so the rule converges geometrically; 4096 points reach rounding).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const A: f64 = 10.0;
const B: f64 = 6.0;
const H: f64 = 8.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The elliptic prism `x²/A² + y²/B² <= 1`, `0 <= z <= H`, its outline four quarters.
fn prism() -> Brep {
    let doc = Document::default();
    let c = Point2::new(0.0, 0.0);
    let ends = [
        Point2::new(A, 0.0),
        Point2::new(0.0, B),
        Point2::new(-A, 0.0),
        Point2::new(0.0, -B),
    ];
    let segs = (0..4)
        .map(|i| {
            Segment::ellipse(
                c,
                Vec2::new(A, 0.0),
                B / A,
                [ends[i], ends[(i + 1) % 4]],
                Sense::Forward,
            )
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(H)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The top rim's edges: the curves at `z = H`.
fn rim(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| (curve.point(*t).z - H).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn perimeter() -> f64 {
    let n: u32 = 4096;
    let step = 2.0 * PI / f64::from(n);
    (0..n)
        .map(|k| {
            let (s, c) = fmath::sin_cos(step * f64::from(k));
            (A * A * s * s + B * B * c * c).sqrt()
        })
        .sum::<f64>()
        * step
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

/// Built twice: a solid that passes the contract, the same record bytes both times.
fn built(body: &Brep, size: &Size, section: Section) -> Brep {
    let asks = [BlendAsk {
        edges: rim(body),
        size: size.clone(),
        section,
    }];
    let run = || {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(body, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let (a, b) = (run(), run());
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

fn close(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want.abs(), "{got} != {want}");
}

#[test]
fn the_rim_is_one_closed_chain_of_four_quarters() {
    assert_eq!(rim(&prism()).len(), 4);
}

#[test]
fn a_round_on_an_elliptic_rim_removes_the_pappus_volume() {
    let body = prism();
    let r = 2.0;
    let area = r * r * (1.0 - PI / 4.0);
    let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = PI * A * B * H - area * (perimeter() - 2.0 * PI * c);
    let got = vol(&built(&body, &Size::Radius(mm(r)), Section::Circle));
    close(got, want, 1e-6);
}

#[test]
fn an_equal_chamfer_on_an_elliptic_rim_removes_the_pappus_volume() {
    let body = prism();
    let d = 2.0;
    let want = PI * A * B * H - 0.5 * d * d * (perimeter() - 2.0 * PI * d / 3.0);
    let got = vol(&built(
        &body,
        &Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    ));
    close(got, want, 1e-6);
}

/// Row PF5633 (SolidCraft's `a_rounds_radius_is_its_definitions`, a 1 mm round along a closed
/// spline's top edge whose smallest radius read `0.9999999020589976`): a 1 mm round on the
/// elliptic rim reads its radius on its blend's definition, not on its net. A rolling ball's
/// round bends across at the ball's radius everywhere, so at every point of each blend face the
/// larger principal curvature is `1 / r` = 1 to rounding. Along the rim it bends less: the rim's
/// tightest radius is `b² / a` = 3.6, so the round's own along the rim is at least 3.6 - 1.
#[test]
fn a_round_on_an_elliptic_rim_bends_across_at_its_radius() {
    use scx_brep::UvSide;
    use scx_num::vector2d::Point2;
    use scx_nurbs::Approach;
    use scx_surface::{Definition, Surface};
    let body = built(&prism(), &Size::Radius(mm(1.0)), Section::Circle);
    let mut read = 0;
    for f in body.faces() {
        let s = f.surface();
        if !matches!(s, Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_))) {
            continue;
        }
        let uv = f.uv_box().unwrap();
        for i in 1..8 {
            for j in 1..8 {
                let q = Point2::new(
                    uv.x_min() + (uv.x_max() - uv.x_min()) * f64::from(i) / 8.0,
                    uv.y_min() + (uv.y_max() - uv.y_min()) * f64::from(j) / 8.0,
                );
                if f.contains_uv(q) != Some(UvSide::Inside) {
                    continue;
                }
                let [k1, k2] = s.principal_curvatures(q, [Approach::Above; 2]).unwrap();
                let (across, along) = (k1.abs().max(k2.abs()), k1.abs().min(k2.abs()));
                assert!(
                    (across - 1.0).abs() <= 1e-12,
                    "radius {} at {q:?}",
                    1.0 / across
                );
                assert!(along <= 1.0 / (B * B / A - 1.0), "{along} at {q:?}");
                read += 1;
            }
        }
    }
    assert!(read >= 40, "{read} points read on the round");
}
