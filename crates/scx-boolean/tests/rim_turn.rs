// Written for solidcorex. Apache-2.0.
//! Sections that start on a rim edge and leave it at a slope too small to stand clear of the
//! zone before they stop (PF4202 fix round; research 88 "PF4202 as built"). Such a piece is
//! read as the edge unless the section carries on past it into a kept piece that leaves the
//! edge's zone (`faceface::settle_turns`). A wedge whose top runs into a box's side, and a
//! cylinder whose ruling crosses a box's rim, both stop inside the zone: each op builds, as
//! before the PF4202 rule, with the closed-form volume.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

/// Where a case stands: as written, and turned about a skew axis.
#[derive(Clone, Copy)]
struct Place {
    axes: [Vec3; 3],
}

impl Place {
    fn all() -> [Self; 2] {
        let z = Vec3::new(0.36, -0.48, 0.8);
        let x = Vec3::new(0.8, 0.6, 0.0);
        [
            Self {
                axes: [
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                ],
            },
            Self {
                axes: [x, z.cross(x), z],
            },
        ]
    }

    fn v(self, v: Vec3) -> Vec3 {
        self.axes[0] * v.x + self.axes[1] * v.y + self.axes[2] * v.z
    }

    fn p(self, p: Point3) -> Point3 {
        Point3::ORIGIN + self.v(p - Point3::ORIGIN)
    }

    fn frame(self, o: Point3, z: Vec3, x: Vec3) -> Frame {
        Frame::new(self.p(o), self.v(z), self.v(x)).unwrap()
    }
}

/// The prism of the closed polygon `profile` in `frame`'s plane, over `span` along its z.
fn prism(profile: &[[f64; 2]], frame: &Frame, span: [f64; 2], doc: Document) -> Brep {
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    extrude(&region, frame, span, &doc).unwrap().body
}

/// The box [0, 10]^3 in `at`.
fn cube(at: Place, doc: Document) -> Brep {
    prism(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &at.frame(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        [0.0, 10.0],
        doc,
    )
}

/// Each op both ways round builds, with the volume `want` gives it ([union, a - b, b - a,
/// a ^ b]) within the bound of what it removed and a rounding of the volume.
fn all_ops(a: &Brep, b: &Brep, want: [f64; 4], case: &str) {
    let doc = Document::default();
    for (op, x, y, k) in [
        (BooleanOp::Union, a, b, 0),
        (BooleanOp::Union, b, a, 0),
        (BooleanOp::Subtract, a, b, 1),
        (BooleanOp::Subtract, b, a, 2),
        (BooleanOp::Intersect, a, b, 3),
        (BooleanOp::Intersect, b, a, 3),
    ] {
        let done = boolean(x, y, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{case} {op:?}: {e:?}"));
        let v = scx_mass::volume(
            &done.body,
            RelAccuracy::new(1e-11).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let removed: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        assert!(
            (v - want[k]).abs() <= removed + 1e-9 * want[k].max(1.0),
            "{case} {op:?}: volume {v} against {} (removed {removed:e})",
            want[k]
        );
    }
}

/// A box [0, 10]^3, and a prism over x in [5, 15] whose top z = 10 - s y, for y in [-1, L],
/// crosses the box's top edge x = 10, z = 10 at y = 0 and runs into its side x = 10. Its
/// section with that side starts on the edge and leaves it at slope s, 4.9e-6 off it where it
/// stops at the prism's edge y = L (s L^2 is far under the zone): the strip between the
/// section and the edge is thinner than the resolution, and the section ends there. Before
/// this fix round the PF4202 rule kept it, carried on to the edge's far end (0.0375 off),
/// and every op refused `Defect(Trace)`.
#[test]
fn a_wedge_top_running_into_a_box_side_under_the_zone_keeps_the_rim() {
    let doc = Document::default();
    let (s, l) = (3.75e-3, 1.3e-3);
    let top = |y: f64| 10.0 - s * y;
    // the profile's area over y in [y0, y1], under the top
    let area = |y0: f64, y1: f64| 10.0 * (y1 - y0) - s * (y1 * y1 - y0 * y0) / 2.0;
    let (va, vb) = (1000.0, 10.0 * area(-1.0, l));
    // the overlap: x in [5, 10], y in [0, L], under the top
    let vi = 5.0 * area(0.0, l);
    for at in Place::all() {
        let a = cube(at, doc);
        let b = prism(
            &[[-1.0, 0.0], [l, 0.0], [l, top(l)], [-1.0, top(-1.0)]],
            &at.frame(
                Point3::new(5.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            ),
            [0.0, 10.0],
            doc,
        );
        all_ops(&a, &b, [va + vb - vi, va - vi, vb - vi, vi], "wedge");
        // PF5222: the two top strips over x 5..10, y 0..L (the box's at z 10, the prism's
        // 4.9e-6 under it at y = L) are two places, each of the class of the material just
        // past it: the intersection keeps the prism's (the closed form, the box's top strip
        // over it is no part of the prism), with nothing removed; read as one place it kept
        // the box's and removed the lump between them, 1.58e-8 over.
        for (x, y) in [(&a, &b), (&b, &a)] {
            let done = boolean(x, y, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc)).unwrap();
            assert!(done.body.removed().is_empty(), "{:?}", done.body.removed());
            let v = scx_mass::volume(
                &done.body,
                RelAccuracy::new(1e-11).unwrap(),
                &mut scx_brep::op::Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(
                (v - vi).abs() <= 1e-12,
                "wedge intersection {v} against {vi}"
            );
        }
    }
}

/// A box [0, 10]^3 and a cylinder of radius 2 standing on its side x = 10 along a ruling,
/// the axis parallel to the side and leaning at slope 1e-5 along y, the ruling through the
/// box's top corner of that side's top edge, (10, 0, 10). The touch line starts on the edge
/// and leaves it at 1e-5, a zone off it where the cylinder ends 1 along: the bodies touch,
/// the union keeps both whole and the intersection is empty. Before this fix round the
/// PF4202 rule kept the touch line as a section and every op refused `Defect(Trace)`.
#[test]
fn a_cylinder_ruling_crossing_a_box_rim_at_a_hair_slope_only_touches() {
    let doc = Document::default();
    let (r, s, l) = (2.0_f64, 1e-5_f64, 1.0);
    let n = 1.0 / (1.0 + s * s).sqrt();
    let axis = Vec3::new(0.0, n, -s * n);
    for at in Place::all() {
        let a = cube(at, doc);
        // the axis beside (10, 0, 10), started one before it
        let start = Point3::new(10.0 + r, 0.0, 10.0) + axis * -1.0;
        let b = made::cylinder(
            &at.frame(start, axis, Vec3::new(1.0, 0.0, 0.0)),
            Length::from_mm(r),
            Length::from_mm(l + 1.0),
            &doc,
        )
        .unwrap()
        .body;
        let vb = PI * r * r * (l + 1.0);
        all_ops(&a, &b, [1000.0 + vb, 1000.0, vb, 0.0], "cylinder");
    }
}
