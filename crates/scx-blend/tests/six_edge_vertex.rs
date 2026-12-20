// Written for solidcorex. Apache-2.0.
//! Six edges at one vertex, three concave and three convex, every one rounded (row `PF5933`,
//! the pin's convex N x N corner and its n-sided patch), against the closed form.
//!
//! A tower `(-5..5)^2 x 10..20` on an L of three squares `(-5..5)^2`, `(5..15) x (-5..5)`,
//! `(-5..5) x (5..15)`, all `0..10` high. At `V = (5, 5, 10)` six edges meet: the tower's
//! upright edge, each wing's top edge beside the other wing (convex), the tower's foot on each
//! wing and the wings' inner upright edge (concave). No face's corner at `V` is concave, so the
//! pin builds its convex N x N corner (`find_concave_edgeuses` finds none), its patch the
//! n-sided one of six sides. The body's volume is `100 * 10 * 3 + 100 * 10 = 4000`; near `V`
//! the solid is the point reflection through `V` of its complement (`H = 2 h`, wings and tower
//! of 10), so rounding all six with one radius `r < 5` adds as much as it removes: `4000`
//! exactly, as the pin builds it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, CornerRoute, blend, classify, plan};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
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

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tower on its L of wings.
fn tower() -> Brep {
    let wings = prism(
        &[
            [-5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
        ],
        0.0,
        10.0,
    );
    let up = prism(
        &[[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]],
        10.0,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&wings, &up, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The six edges at `V`, by their middles.
fn six(body: &Brep) -> Vec<EdgeId> {
    let middles = [
        [5.0, 5.0, 15.0],
        [10.0, 5.0, 10.0],
        [5.0, 10.0, 10.0],
        [5.0, 0.0, 10.0],
        [0.0, 5.0, 10.0],
        [5.0, 5.0, 5.0],
    ];
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                middles
                    .iter()
                    .any(|m| (p - Point3::new(m[0], m[1], m[2])).length() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 6, "{found:?}");
    found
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

#[test]
fn six_rounds_at_one_vertex_keep_the_volume() {
    let body = tower();
    assert!((vol(&body) - 4000.0).abs() < 1e-9);
    for r in [1.0, 3.0] {
        let asks = [BlendAsk {
            edges: six(&body),
            size: scx_blend::Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        // the pin's convex N x N corner: no face's corner at V is concave
        let p = plan(
            &body,
            &asks,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let at_v = p.corners().iter().find(|c| c.blended().len() == 6).unwrap();
        assert_eq!(
            classify(&body, &p, &asks, at_v, &BlendOptions::default()),
            CornerRoute::ConvexNxN
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend(&body, &asks, &mut cx).unwrap().done.body;
        let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
        // the patch is tangent to its rounds within the body's resolution, so the volume is
        // the closed form's to well under a part in 10^6
        let v = vol(&out);
        assert!((v - 4000.0).abs() < 4e-3, "r {r}: {v}");
    }
}
