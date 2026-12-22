// Written for solidcorex. Apache-2.0.
//! A stadium of cubic pieces (two straight sides drawn as cubics, four quarter circles as
//! cubics), extruded 20, drawn from the front (SolidCraft's
//! `tangent_edges_are_drawn_only_when_the_view_shows_them`, gate 911 group G2): the uprights
//! at the round ends' middles, `x = -10` and `x = 40`, lie on the outline, where the sight
//! only grazes the walls beside them. Nothing lies in front of them, so neither is hidden: a
//! ray that only grazes a wall (its normal square to the ray within the pin's 1e-6) decides
//! nothing (solidcore hlr `classify_point`), and with no other face in front the upright is
//! uncertain, as the pin leaves it, never hidden by its own wall.
//!
//! The view in SolidCraft does not draw those uprights (they lie between two pieces of one
//! round end): left out of the drawing, they draw nothing, and the walls' silhouette along
//! them is drawn instead, 20 tall (the pin: an omitted edge covers no coincident line,
//! solidcore hlr `Prepared::omit_edges`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_hlr::{Drawing, Omissions, SilhouetteCurve, Source, View, Visibility};
use scx_make::{Span, extrude};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn stadium(doc: Document) -> Brep {
    // Quarter circles of radius 10 as cubics, their handles 10 x 4(sqrt 2 - 1)/3 = 5.5228 long.
    let pieces: [[[f64; 2]; 4]; 6] = [
        [[0.0, -10.0], [10.0, -10.0], [20.0, -10.0], [30.0, -10.0]],
        [
            [30.0, -10.0],
            [35.5228, -10.0],
            [40.0, -5.5228],
            [40.0, 0.0],
        ],
        [[40.0, 0.0], [40.0, 5.5228], [35.5228, 10.0], [30.0, 10.0]],
        [[30.0, 10.0], [20.0, 10.0], [10.0, 10.0], [0.0, 10.0]],
        [[0.0, 10.0], [-5.5228, 10.0], [-10.0, 5.5228], [-10.0, 0.0]],
        [
            [-10.0, 0.0],
            [-10.0, -5.5228],
            [-5.5228, -10.0],
            [0.0, -10.0],
        ],
    ];
    let segments: Vec<Segment> = pieces
        .iter()
        .map(|c| {
            let q = c.map(|q| Point2::new(q[0], q[1]));
            Segment::Cubic {
                start: q[0],
                c1: q[1],
                c2: q[2],
                end: q[3],
            }
        })
        .collect();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Whether `a` to `b` is an upright (along z) at the round ends' middles, `x = -10` or 40.
fn upright(a: Point3, b: Point3) -> bool {
    (a.x - b.x).abs() < 1e-9
        && (a.y - b.y).abs() < 1e-9
        && a.y.abs() < 1e-9
        && ((a.x + 10.0).abs() < 1e-9 || (a.x - 40.0).abs() < 1e-9)
}

/// The two uprights' edges.
fn uprights(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                upright(curve.point(interval.min()), curve.point(interval.max()))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn drawn(body: &Brep, doc: Document, omissions: &Omissions) -> Drawing {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let scene = scx_hlr::prepare(&[(body, Frame::WORLD)], &mut cx).unwrap();
    let view = View::new(Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    scene
        .hidden_lines_without(&view, omissions, &mut cx)
        .unwrap()
}

#[test]
fn a_stadiums_uprights_on_its_outline_are_not_hidden_by_their_own_walls() {
    let doc = Document::default();
    let body = stadium(doc);
    let up = uprights(&body);
    assert_eq!(up.len(), 2);
    let drawing = drawn(&body, doc, &Omissions::default());
    let mut found = 0;
    for line in &drawing.lines {
        let Source::Edge(e) = line.source else {
            continue;
        };
        if !up.contains(&e) {
            continue;
        }
        found += 1;
        for s in &line.spans {
            assert!(
                matches!(s.visibility, Visibility::Visible | Visibility::Uncertain),
                "the upright {e:?} is {:?}",
                s.visibility
            );
        }
    }
    assert_eq!(found, 2, "both uprights are drawn: {:?}", drawing.lines);
}

#[test]
fn the_walls_silhouette_is_drawn_along_an_upright_left_out() {
    let doc = Document::default();
    let body = stadium(doc);
    let up = uprights(&body);
    let mut omissions = Omissions::default();
    omissions.omit_edges(0, up.iter().copied());
    let drawing = drawn(&body, doc, &omissions);
    assert!(drawing.unsupported.is_empty(), "{:?}", drawing.unsupported);
    // The uprights draw nothing; a silhouette line runs along each, seen over its 20.
    let mut tall = [0.0f64; 2];
    for line in &drawing.lines {
        match &line.source {
            Source::Edge(e) => assert!(!up.contains(e), "{e:?} is drawn"),
            Source::Silhouette {
                curve: SilhouetteCurve::Line(l),
                ..
            } => {
                for s in &line.spans {
                    let (a, b) = (l.point(s.t.min()), l.point(s.t.max()));
                    if !upright(a, b) {
                        continue;
                    }
                    assert!(
                        matches!(s.visibility, Visibility::Visible | Visibility::Uncertain),
                        "the silhouette at x {} is {:?}",
                        a.x,
                        s.visibility
                    );
                    tall[usize::from(a.x > 0.0)] += (b.z - a.z).abs();
                }
            }
            Source::Silhouette { .. } => {}
        }
    }
    for t in tall {
        assert!((t - 20.0).abs() < 1e-6, "{tall:?}: {:?}", drawing.lines);
    }
}

/// An ellipse of semi-axes 100 and 15 in two halves, extruded 5: each wall a NURBS face, an
/// extrusion along z.
fn oval(doc: Document) -> Brep {
    let (a, b) = (Point2::new(100.0, 0.0), Point2::new(-100.0, 0.0));
    let half = |ends: [Point2; 2]| {
        Segment::ellipse(
            Point2::new(0.0, 0.0),
            scx_num::vector2d::Vec2::new(100.0, 0.0),
            0.15,
            ends,
            scx_num::frame::Sense::Forward,
        )
    };
    let region = Region::new(vec![half([a, b]), half([b, a])], vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(5.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Seen along the extrusion, from above and from below, the walls are edge on and the rim
/// nearer the eye has nothing in front of it: every span of it is visible, not hidden by the
/// wall it bounds (SolidCraft's `a_break_cuts_an_oval_outline_with_or_without_a_cached_view`:
/// an oval plate's top view drew no solid line). The far rim, behind the plate, is never
/// drawn visible beside it. The stadium's walls are cubics, the oval's rational.
#[test]
fn the_near_rim_of_a_free_form_prism_seen_along_it_is_visible() {
    let doc = Document::default();
    for (what, body, height) in [("oval", oval(doc), 5.0), ("stadium", stadium(doc), 20.0)] {
        for (down, near) in [(-1.0, height), (1.0, 0.0)] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let scene = scx_hlr::prepare(&[(&body, Frame::WORLD)], &mut cx).unwrap();
            let view = View::new(Vec3::new(0.0, 0.0, down), Vec3::new(0.0, 1.0, 0.0)).unwrap();
            let drawing = scene.hidden_lines(&view, &mut cx).unwrap();
            let mut rims = [0; 2];
            for line in &drawing.lines {
                let Source::Edge(e) = line.source else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
                    continue;
                };
                let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                if (p.z - q.z).abs() > 1e-9 {
                    continue;
                }
                let is_near = (p.z - near).abs() < 1e-9;
                rims[usize::from(is_near)] += 1;
                for s in &line.spans {
                    let seen = s.visibility == Visibility::Visible;
                    let drawn = s.cover == scx_hlr::Cover::Drawn;
                    assert!(
                        if is_near { seen } else { !(seen && drawn) },
                        "{what} from {down}, near {is_near}, {e:?}: {:?}",
                        line.spans
                    );
                }
            }
            assert!(rims[1] >= 2, "{what} from {down}: {rims:?}");
        }
    }
}
