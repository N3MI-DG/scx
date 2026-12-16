// Written for solidcorex. Apache-2.0.
//! SolidCraft's drawing views on scx (gate 911, group G2) where scx drew less exactly than
//! the pin: an authored split of a flat face is an edge the view draws (the pin draws it as a
//! tangent edge), and a rim's visibility changes exactly where it crosses an occluder's edge
//! (the pin refines each crossing on the exact images by Newton). Truth is closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::{at, draw, hidden_length, mm, p, v, visible_length};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_hlr::{Cover, Source, View};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Hole};

fn with_cx<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A 100 x 50 x 20 block whose front face (y = 0) is split by the plane x = 50, as
/// SolidCraft's `solid.split_face` leaves it: two faces of one plane, the edge between them
/// the upright from (50, 0, 0) to (50, 0, 20). Seen in iso from the front right, the edge is
/// drawn, seen over its whole length, as the pin draws it (SolidCraft's
/// `exact_lines_draw_the_edges_the_mesh_draws`, "split": the view draws every edge the
/// shaded view draws, and an authored split is one).
#[test]
fn an_authored_split_of_a_flat_face_is_drawn() {
    let doc = Document::default();
    let block = made::block(&Frame::WORLD, [mm(100.0), mm(50.0), mm(20.0)], &doc).unwrap();
    let front = block.faces.sides[0];
    let plane = Frame::new(Point3::new(50.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let tool = scx_surface::Surface::Plane(scx_surface::Plane::new(plane));
    let split: Brep = with_cx(doc, |cx| {
        split_faces(&block.body, &[front], &[Tool::Surface(&tool)], cx)
    })
    .unwrap()
    .body;
    assert_eq!(split.faces().count(), 7, "the front face is split in two");
    let bodies = [(&split, Frame::WORLD)];
    let d = draw(&bodies, &View::new(v(-1.0, 1.0, -1.0), Vec3::Z).unwrap());
    let upright: Vec<_> = d
        .lines
        .iter()
        .filter(|l| {
            let Source::Edge(e) = l.source else {
                return false;
            };
            let EdgeShape::Curve { curve, interval } = split.edge(e).unwrap().shape() else {
                return false;
            };
            let ends = [curve.point(interval.min()), curve.point(interval.max())];
            ends.iter()
                .all(|q| (q.x - 50.0).abs() < 1e-9 && q.y.abs() < 1e-9)
        })
        .collect();
    assert_eq!(upright.len(), 1, "the split's edge is drawn once");
    let line = upright[0];
    assert!(
        line.spans.iter().all(|s| s.cover == Cover::Drawn),
        "{line:?}"
    );
    let seen = visible_length(&bodies, line);
    assert!((seen - 20.0).abs() < 1e-9, "seen {seen} of 20: {line:?}");
}

/// A 40 x 40 x 5 plate with a hole of radius 5 at its middle, and a 30 x 4 x 2 bar over it
/// from (5, 18, 10), seen from the top: the bar hides the hole's top rim between the bar's
/// sides at y = 18 and y = 22, two mm either side of the hole's centre, so 4 asin(0.4) of
/// the rim's turn is hidden and the rest seen. The rim is cut where its exact circle crosses
/// the bar's edges, refined there as the pin refines a crossing: the hidden arc is its closed
/// form to rounding, not to the resolution (SolidCraft's
/// `a_rim_cut_where_its_visibility_changes_is_exact` asks 1e-9 of the turn).
#[test]
fn a_rim_is_cut_exactly_where_a_bar_over_it_crosses_it() {
    let doc = Document::default();
    let hole = Hole {
        centre: [20.0, 20.0],
        radius: 5.0,
    };
    let plate = made::plate(&Frame::WORLD, [40.0, 40.0], mm(5.0), &[hole], &doc)
        .unwrap()
        .body;
    let bar = made::block(&Frame::WORLD, [mm(30.0), mm(4.0), mm(2.0)], &doc)
        .unwrap()
        .body;
    let bodies = [(&plate, Frame::WORLD), (&bar, at(p(5.0, 18.0, 10.0)))];
    let d = draw(&bodies, &View::new(v(0.0, 0.0, -1.0), Vec3::Y).unwrap());
    let rims: Vec<_> = d
        .lines
        .iter()
        .filter(|l| {
            let Source::Edge(e) = l.source else {
                return false;
            };
            l.body == 0
                && matches!(plate.edge(e).unwrap().shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if (c.frame().origin().z - 5.0).abs() < 1e-12)
        })
        .collect();
    assert!(!rims.is_empty(), "the top rim is drawn");
    let hidden: f64 = rims.iter().map(|l| hidden_length(&bodies, l)).sum();
    let seen: f64 = rims.iter().map(|l| visible_length(&bodies, l)).sum();
    let want = 5.0 * 4.0 * fmath::asin(0.4);
    assert!(
        (hidden - want).abs() < 1e-9,
        "hidden {hidden}, closed form {want}"
    );
    assert!(
        (seen - (5.0 * core::f64::consts::TAU - want)).abs() < 1e-9,
        "seen {seen}"
    );
}

/// The pin's `a_hidden_edge_under_a_visible_edge_is_hidden` (#31049, solidcore hlr
/// `runs_inside_its_body`): the cube [0, 10]^3 seen along (-1, -1, -0.5). The back upright
/// edge x = y = 0 falls on screen on the front one, x = y = 10, for its lower half, where its
/// rays leave the cube exactly through that front edge (they may graze its faces): they run
/// inside the cube first, so the whole back edge is hidden. The other uprights are seen.
#[test]
fn a_hidden_edge_under_a_visible_edge_is_hidden() {
    let doc = Document::default();
    let cube = made::block(&Frame::WORLD, [mm(10.0), mm(10.0), mm(10.0)], &doc).unwrap();
    let body = &cube.body;
    let bodies = [(body, Frame::WORLD)];
    let d = draw(&bodies, &View::new(v(-1.0, -1.0, -0.5), Vec3::Z).unwrap());
    let mut upright = 0;
    for line in &d.lines {
        let Source::Edge(e) = line.source else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
            continue;
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        if (a.x - b.x).abs() > 1e-9 || (a.y - b.y).abs() > 1e-9 {
            continue;
        }
        upright += 1;
        let back = a.x.abs() < 1e-9 && a.y.abs() < 1e-9;
        for s in &line.spans {
            let want = if back {
                matches!(s.visibility, scx_hlr::Visibility::Hidden { .. })
            } else {
                s.visibility == scx_hlr::Visibility::Visible
            };
            assert!(want, "upright at ({}, {}): {line:?}", a.x, a.y);
        }
    }
    assert_eq!(upright, 4);
}
