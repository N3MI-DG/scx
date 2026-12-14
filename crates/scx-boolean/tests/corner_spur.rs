// Written for solidcorex. Apache-2.0.
//! PF4177: a triangle prism whose base corner, 0.00375 rad sharp, sits on another prism's
//! base, where a vertex of that prism stands 1.256e-3 along the base from the corner, under
//! the triangle's slanted side by 4.71e-6 (under the resolution). The vertex holds the
//! triangle's side there, so the corner between the side and the base, from the corner to
//! the vertex, is a sliver thinner than the resolution: gone (Brett 12-12), recorded removed
//! with a warning. With the triangle second, both of its edges at the corner are written as
//! the other prism's base edge, and its end faces run out along it and straight back (a
//! spur): kept, the walk round the end face took the spur for a lens and failed
//! (`Defect(Trace)`), as a triangle 800 wide swept round a bend did (bar 400, legs 1). With
//! the triangle first, its end faces each kept the sliver as a face of its own, between its
//! side's edge and its base's, and the side's edge was left with one face (`Defect(Build)`).
//!
//! The union is one solid: the two prisms' outlines united, 1 high, judged against the
//! areas in closed form (the outlines are convex, so their overlap is one polygon clipped
//! by the other's sides). Both ways round, in place and turned and moved.
//!
//! PF4210: the difference both ways round and the intersection both ways round, with the
//! vertex standing under the side by 0.1 and 0.9 of the resolution, left the wedge's edges
//! with one face (`Defect(Build)`). The wedge is gone from the triangle: the intersection
//! loses it, the difference the other way round gains it, and the difference the
//! triangle's way is the closed form; each judged against the closed form within the
//! recorded bound, which holds the wedge's volume.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_arithmetic
)]

use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

/// The triangle's base corner.
const CORNER: f64 = -396.0;
/// How far along the base from the corner the other prism's vertex stands.
const ALONG: f64 = 1.256_281_6e-3;

/// The triangle, its base from `CORNER` to 404, its apex at (4, 1.5).
fn triangle() -> Vec<[f64; 2]> {
    vec![[CORNER, 0.0], [404.0, 0.0], [4.0, 1.5]]
}

/// The other prism: its base from -400 to the vertex `ALONG` past the triangle's corner,
/// then up at 0.0035 (less steep than the triangle's side, 0.00375, so the side stands over
/// it, 4.71e-6 at the vertex) for 10, then up to y = 1 and back.
fn other() -> Vec<[f64; 2]> {
    other_at(ALONG)
}

/// [`other`] with its vertex `along` past the triangle's corner.
fn other_at(along: f64) -> Vec<[f64; 2]> {
    let x1 = CORNER + along;
    vec![
        [-400.0, 0.0],
        [x1, 0.0],
        [x1 + 10.0, 0.035],
        [x1 + 10.0, 1.0],
        [-400.0, 1.0],
    ]
}

pub(crate) fn area(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
}

/// `p` clipped by the convex counter-clockwise polygon `by` (Sutherland-Hodgman).
pub(crate) fn clipped(p: &[[f64; 2]], by: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out = p.to_vec();
    for i in 0..by.len() {
        let (a, b) = (by[i], by[(i + 1) % by.len()]);
        let side = |q: [f64; 2]| (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0]);
        let inp = core::mem::take(&mut out);
        for j in 0..inp.len() {
            let (c, d) = (inp[j], inp[(j + 1) % inp.len()]);
            let (sc, sd) = (side(c), side(d));
            if sc >= 0.0 {
                out.push(c);
            }
            if (sc >= 0.0) != (sd >= 0.0) {
                let t = sc / (sc - sd);
                out.push([c[0] + t * (d[0] - c[0]), c[1] + t * (d[1] - c[1])]);
            }
        }
    }
    out
}

/// The turn of 0.7 rad about (1, 2, 3), then a move by (10, -20, 30), applied to `v`.
fn turned(v: Vec3) -> Vec3 {
    let a = Vec3::new(1.0, 2.0, 3.0);
    let a = a * (1.0 / f64::sqrt(a.dot(a)));
    let (c, s) = (fmath::cos(0.7), fmath::sin(0.7));
    v * c + a.cross(v) * s + a * (a.dot(v) * (1.0 - c))
}

/// The prism of `outline` over z -1..0, its frame turned and moved when `moved`.
pub(crate) fn prism(outline: &[[f64; 2]], moved: bool) -> Brep {
    let doc = Document::default();
    let n = outline.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (outline[i], outline[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = if moved {
        let o = turned(Vec3::new(0.0, 0.0, -1.0));
        Frame::new(
            Point3::new(o.x + 10.0, o.y - 20.0, o.z + 30.0),
            turned(Vec3::Z),
            turned(Vec3::X),
        )
        .unwrap()
    } else {
        Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap()
    };
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    extrude(&region, &frame, span, &doc).unwrap().body
}

#[test]
fn a_corner_sliver_folded_onto_another_base_is_removed_and_the_union_built() {
    let (t, o) = (triangle(), other());
    let want = area(&t) + area(&o) - area(&clipped(&t, &o));
    // the triangle's side over the other prism's vertex: under the resolution
    let width = 1.5 / 400.0 * ALONG;
    assert!(width < Document::default().resolution().zone().mm());
    for moved in [false, true] {
        let (a, b) = (prism(&t, moved), prism(&o, moved));
        for (x, y, way) in [(&a, &b, "triangle first"), (&b, &a, "triangle second")] {
            let what = format!("{way}, moved {moved}");
            let doc = Document::default();
            let done = boolean_with(
                x,
                y,
                BooleanOp::Union,
                MergeFaces::AcrossOperandEdges,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let solids = done.body.regions().filter(|r| r.is_solid()).count();
            assert_eq!(solids, 1, "{what}: one solid");
            let got = scx_mass::volume(
                &done.body,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{what}: volume {got}, want {want}"
            );
            crate::x::removal_recorded(&done, 0.0, &what);
            let r =
                scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(r.is_clean(), "{what}: {r:?}");
        }
    }
}

#[test]
fn a_corner_wedge_under_the_resolution_is_gone_from_the_differences_and_the_intersection() {
    let zone = Document::default().resolution().zone().mm();
    let t = triangle();
    for f in [0.1, 0.9] {
        // the vertex stands under the triangle's side by `f` of the resolution
        let along = f * zone / (1.5 / 400.0);
        let o = other_at(along);
        let over = area(&clipped(&t, &o));
        // the triangle's corner from its tip to the vertex, 1 deep
        let wedge = 0.5 * along * f * zone;
        for moved in [false, true] {
            let (a, b) = (prism(&t, moved), prism(&o, moved));
            for (x, y, op, want, way) in [
                (
                    &a,
                    &b,
                    BooleanOp::Subtract,
                    area(&t) - over,
                    "triangle less",
                ),
                (
                    &b,
                    &a,
                    BooleanOp::Subtract,
                    area(&o) - over,
                    "less the triangle",
                ),
                (&a, &b, BooleanOp::Intersect, over, "triangle and"),
                (&b, &a, BooleanOp::Intersect, over, "and the triangle"),
            ] {
                let what = format!("{way}, f {f}, moved {moved}");
                let doc = Document::default();
                let done = boolean_with(
                    x,
                    y,
                    op,
                    MergeFaces::AcrossOperandEdges,
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let solids = done.body.regions().filter(|r| r.is_solid()).count();
                assert_eq!(solids, 1, "{what}: one solid");
                let got = scx_mass::volume(
                    &done.body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                crate::x::removal_recorded(&done, wedge, &what);
                let bound: f64 = done.body.removed().iter().map(|r| r.bound).sum();
                assert!(
                    (got - want).abs() <= bound + 1e-9 * want,
                    "{what}: volume {got}, want {want}, bound {bound}"
                );
                let r = scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full)
                    .unwrap();
                assert!(r.is_clean(), "{what}: {r:?}");
            }
        }
    }
}
