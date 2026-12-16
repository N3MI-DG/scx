// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_cylinders_sides_meet_its_rims_from_every_corner` (`crates/engine/src/cmd/
//! drawing_view_tests.rs`, PF4755), restated over scx's hidden-line drawing: a rim is cut where
//! a silhouette of its own face ends on it (the pin's `contact_splits`, #33538), so its
//! visibility changes exactly there. scx cuts it in closed form where the silhouette plane
//! meets the rim (`silhouette::plane_splits`, research 74 §55b).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::{at, draw, mm, p, point, v};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_hlr::{Source, View, Visibility};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::cylinder;

/// Whether `line` is a rim (a circle edge) of `body`.
fn is_rim(body: &Brep, line: &scx_hlr::DrawnLine) -> bool {
    let Source::Edge(e) = line.source else {
        return false;
    };
    matches!(
        body.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: Curve::Circle(_),
            ..
        }
    )
}

/// SolidCraft's `a_cylinders_sides_meet_its_rims_from_every_corner`: a cylinder of radius 15
/// and height 50 standing on (80, 20, 0), seen from each upper corner (and, here, from above
/// each side, where the rims' seam falls at a tangent point). Each side line ends where a seen
/// span of a rim ends and where a hidden one ends (to 1e-6 on the screen), and both its ends
/// lie on a rim (to 1e-9: scx draws the rims exactly). Every view is checked before the test
/// fails, so its message lists each side that misses.
#[test]
fn a_cylinders_sides_meet_its_rims_from_every_corner() {
    let doc = Document::default();
    let body = cylinder(&at(p(80.0, 20.0, 0.0)), mm(15.0), mm(50.0), &doc)
        .unwrap()
        .body;
    let bodies = [(&body, Frame::WORLD)];
    let on_rim = |q: Point3| {
        let r = fmath::hypot(q.x - 80.0, q.y - 20.0);
        (r - 15.0).abs().max(q.z.min((q.z - 50.0).abs()))
    };
    let mut wrong = Vec::new();
    let looks = [
        (-1.0, 1.0),
        (1.0, 1.0),
        (1.0, -1.0),
        (-1.0, -1.0),
        (0.0, 1.0),
        (0.0, -1.0),
        (1.0, 0.0),
        (-1.0, 0.0),
    ];
    for (x, y) in looks {
        let view = View::new(v(x, y, -1.0), v(0.0, 0.0, 1.0)).unwrap();
        let d = draw(&bodies, &view);
        assert_eq!(d.exhausted, None, "({x}, {y})");
        let screen = |q: Point3| view.screen(q, Point3::ORIGIN);
        // the screen ends of the rims' spans, seen (`true`) or hidden
        let ends = |seen: bool| -> Vec<Point2> {
            d.lines
                .iter()
                .filter(|l| is_rim(&body, l))
                .flat_map(|l| l.spans.iter().map(move |s| (l, s)))
                .filter(|(_, s)| match s.visibility {
                    Visibility::Visible => seen,
                    Visibility::Hidden { .. } => !seen,
                    _ => false,
                })
                .flat_map(|(l, s)| [s.t.min(), s.t.max()].map(|t| screen(point(&bodies, l, t))))
                .collect()
        };
        let (seen, hidden) = (ends(true), ends(false));
        let sides: Vec<[Point3; 2]> = d
            .lines
            .iter()
            .filter(|l| matches!(l.source, Source::Silhouette { .. }))
            .flat_map(|l| {
                l.spans
                    .iter()
                    .map(|s| [s.t.min(), s.t.max()].map(|t| point(&bodies, l, t)))
            })
            .collect();
        assert_eq!(sides.len(), 2, "({x}, {y}): {d:?}");
        // the distance from the side's nearer end to the nearest of `at`
        let gap = |side: [Point3; 2], at: &[Point2]| {
            side.iter()
                .flat_map(|e| at.iter().map(move |q| (screen(*e) - *q).length()))
                .fold(f64::INFINITY, f64::min)
        };
        for side in sides {
            let (seen_gap, hidden_gap) = (gap(side, &seen), gap(side, &hidden));
            let off = side.map(on_rim);
            if seen_gap >= 1e-6 || hidden_gap >= 1e-6 || off.iter().any(|d| *d > 1e-9) {
                wrong.push(format!(
                    "({x}, {y}), side at {:?}: seen rim end {seen_gap:.3e} away, hidden \
                     {hidden_gap:.3e}, off the rims {off:.3?}",
                    side[0]
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
