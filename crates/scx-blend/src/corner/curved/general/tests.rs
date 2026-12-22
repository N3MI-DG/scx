// Written for solidcorex. Apache-2.0.
//! The checks a solved crossing passes, each on the smallest geometry that decides it (row
//! `PF6266`, t2 review 1221zzTK): a ball's station on its edge, its contact with a face, and
//! its path at a round's end.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Document, Edge};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net as Points;

use super::super::Round;
use super::*;

fn tol() -> f64 {
    Document::default().resolution().approx().mm()
}

fn block() -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let one = Length::from_mm(1.0);
    scx_make::block(
        &frame,
        [one; 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A round whose edge is `curve` over `[lo, hi]`, left from its low end where `forward`.
fn round(curve: Curve, [lo, hi]: [f64; 2], forward: bool) -> Round {
    Round {
        edge: block().edges().map(Edge::id).next().unwrap(),
        faces: [0, 1],
        radius: 1.0,
        curve,
        interval: Extent1d::new(lo, hi).unwrap(),
        forward,
    }
}

/// On the edge `x` from 0 to 1 a target over `x = 2` has no station (the clamp holds the
/// parameter at the end, a whole unit off the plane through the target), from either end of
/// the edge; one over an end, and one well off to the side inside, have theirs.
#[test]
fn a_target_past_an_edges_end_has_no_station() {
    let line = || Curve::from(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let ahead = round(line(), [0.0, 1.0], true);
    let back = round(line(), [0.0, 1.0], false);
    let at = |x: f64| Point3::new(x, 3.0, -4.0);
    let t = tol();
    for x in [2.0, 1.0 + 10.0 * t, -1.0, -10.0 * t] {
        assert_eq!(ahead.station(at(x), t), None, "over {x}");
        assert_eq!(back.station(at(x), t), None, "over {x}, from the far end");
    }
    // the pin's reading, kept by the closed forms: the whole edge
    assert_eq!(ahead.along(at(2.0), t), Some(1.0));
    for x in [0.0, 0.25, 1.0] {
        let (a, b) = (ahead.station(at(x), t), back.station(at(x), t));
        assert!((a.unwrap() - x).abs() <= 2e-3 * t, "over {x}: {a:?}");
        assert!(
            (b.unwrap() - (1.0 - x)).abs() <= 2e-3 * t,
            "over {x}: {b:?}"
        );
    }
}

/// An edge bending square at a knot, `(0, 0) -> (1, 0) -> (1, 1)`: at the knot the curve is
/// read on the side walked from the vertex, so a target over the bend square to the first leg
/// is stationed there from the first leg's end, and one square to the second leg from the
/// other end.
#[test]
fn a_station_at_a_knot_reads_the_side_walked() {
    let bend = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let curve = Curve::from(bend);
    let t = tol();
    let over_first = Point3::new(1.0, -2.0, 0.0);
    let got = round(curve.clone(), [0.0, 2.0], true).station(over_first, t);
    assert!((got.unwrap() - 1.0).abs() <= 2e-3 * t, "{got:?}");
    let over_second = Point3::new(3.0, 0.0, 0.0);
    let got = round(curve, [0.0, 2.0], false).station(over_second, t);
    assert!((got.unwrap() - 1.0).abs() <= 2e-3 * t, "{got:?}");
}

/// The sheet over the polyline `run` in `z = 0`, drawn up `z` by 1, its normal out of the
/// material as `S_u x S_v` turns.
fn sheet(run: &[[f64; 2]]) -> Side {
    let mut knots = vec![0.0];
    knots.extend((0..run.len()).map(|i| f64::from(u32::try_from(i).unwrap())));
    knots.push(f64::from(u32::try_from(run.len() - 1).unwrap()));
    let points = run
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let surface = Surface::from(
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Points::new(run.len(), 2, points).unwrap(),
            None,
        )
        .unwrap(),
    );
    Side {
        id: block().faces().map(scx_brep::Face::id).next().unwrap(),
        out: 1.0,
        seed: Point2::new(0.0, 0.0),
        reach: reach(&surface),
        surface,
    }
}

/// What [`Side::touches`] says of the ball of radius `r` touching `side` at `uv`.
fn touches(side: &Side, uv: Point2, r: f64) -> Result<(), SetbackError> {
    let st = side.at(uv).unwrap();
    let (c, _) = st.centre(r);
    let miss = |why| SetbackError::NoCrossing { face: side.id, why };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    side.touches(uv, &st, c, r, tol(), &miss, &mut budget, &stop)
}

fn why(got: Result<(), SetbackError>) -> Option<CrossingMiss> {
    match got {
        Ok(()) => None,
        Err(SetbackError::NoCrossing { why, .. }) => Some(why),
        Err(e) => panic!("{e:?}"),
    }
}

/// A face folded back on itself over a wall 0.015 thick: the ball of radius 0.01 on one sheet
/// has the other 0.005 from its centre, and is refused however large the corner's other rounds
/// are (the check knows only this ball's radius); with the wall 0.03 thick it touches.
#[test]
fn a_small_ball_is_held_to_its_own_radius() {
    let folded = |wall: f64| sheet(&[[0.0, 0.0], [1.0, 0.0], [1.0, wall], [0.0, wall]]);
    let uv = Point2::new(0.5, 0.5);
    let near = touches(&folded(0.015), uv, 0.01);
    assert_eq!(why(near), Some(CrossingMiss::NearerFoot));
    assert_eq!(why(touches(&folded(0.03), uv, 0.01)), None);
}

/// A contact the arithmetic cannot place to the resolution is refused, not passed: a flat
/// sheet running `1e12` either way (its points read to about `1e-2`), and a ball no larger
/// than the resolution on a small one.
#[test]
fn an_unresolved_contact_is_refused() {
    let uv = Point2::new(0.5, 0.5);
    let wide = sheet(&[[-1e12, 0.0], [1e12, 0.0]]);
    let small = sheet(&[[-1.0, 0.0], [1.0, 0.0]]);
    let unresolved = Some(CrossingMiss::Unresolved);
    assert_eq!(why(touches(&wide, uv, 0.01)), unresolved);
    assert_eq!(why(touches(&small, uv, tol())), unresolved);
    assert_eq!(why(touches(&small, uv, 0.01)), None);
}

/// A ball between two walls runs along their edge; one whose contact normals are the same or
/// opposed has no path to hold to it, one with nearly the same normals none that is known, and
/// one leaning off the edge is oblique.
#[test]
fn a_path_needs_two_contact_normals() {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let runs = |n: [Vec3; 2], along: Vec3| runs_along(n, 2.0 * ROUNDING, along, 1.0, tol());
    assert_eq!(runs([x, y], z), Ok(()));
    assert_eq!(runs([y, x], z), Ok(()), "either way round");
    assert_eq!(runs([x, x], z), Err(CrossingMiss::NoPath));
    assert_eq!(runs([x, -x], z), Err(CrossingMiss::NoPath));
    let nan = Vec3::new(f64::NAN, 0.0, 0.0);
    assert_eq!(runs([x, nan], z), Err(CrossingMiss::NoPath));
    // 1e-10 apart: the path's direction is known to about 3e-4, past the resolution
    let close = (x + y * 1e-10).normalized().unwrap().as_vec();
    assert_eq!(runs([x, close], z), Err(CrossingMiss::Unresolved));
    let lean = (z + x * 1e-3).normalized().unwrap().as_vec();
    assert_eq!(runs([x, y], lean), Err(CrossingMiss::Oblique));
}

/// Row `PF6266` (t2 review 1221zzUX): a tie, its faces read in either order. At a cube's corner,
/// its three edges rounded 1, each round clears at the same station (1) on both of its faces:
/// the first face read keeps the contact the least is taken at. The order changes no least,
/// and a blind bore of radius 0.3 into one face where its two rounds touch it (`(10, 9, 9)`)
/// is refused in both: at one station a round has one ball, so its two faces' contacts there
/// are the same pair whichever face named them.
#[test]
fn a_tie_reads_the_same_in_either_order_of_its_faces() {
    let doc = Document::default();
    let frame = |o, z| {
        let across = Vec3::new(0.0, 1.0, 0.0);
        Frame::new(o, z, across).unwrap()
    };
    let up = frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let ten = Length::from_mm(10.0);
    let whole = scx_make::block(
        &frame(Point3::new(10.0, 0.0, 0.0), up.z().as_vec()),
        [ten; 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let far = whole
        .vertices()
        .map(scx_brep::Vertex::point)
        .max_by(|a, b| (a.x + a.y + a.z).total_cmp(&(b.x + b.y + b.z)))
        .unwrap();
    let into = frame(far + Vec3::new(-0.5, -1.0, -1.0), Vec3::new(1.0, 0.0, 0.0));
    let bore = scx_make::cylinder(
        &into,
        Length::from_mm(0.3),
        Length::from_mm(2.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let bored = scx_boolean::boolean(
        &whole,
        &bore,
        scx_boolean::BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for (body, clear) in [(&whole, true), (&bored, false)] {
        let v = body.vertices().find(|v| (v.point() - far).length() < 1e-9);
        let v = v.unwrap().id();
        let edges = body.edges().filter(|e| e.ends().contains(&v));
        let asks = [BlendAsk {
            edges: edges.map(Edge::id).collect(),
            size: crate::Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        }];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = doc.resolution().approx();
        let plan = crate::plan(body, &asks, res, &mut budget, &stop).unwrap();
        let corner = plan.corners().iter().find(|c| c.vertex() == v).unwrap();
        let mut net = net(body, &plan, &asks, corner, &mut budget, &stop).unwrap();
        for turned in [false, true] {
            if turned {
                net.sides.reverse();
                net.parts.faces.reverse();
                net.parts.rounds.reverse();
                for r in &mut net.parts.rounds {
                    r.faces = r.faces.map(|i| 2 - i);
                }
            }
            match net.least(&mut budget, &stop) {
                Ok(l) if clear => {
                    assert_eq!(l.len(), 3);
                    for d in l {
                        assert!((d - 1.0).abs() <= 2e-3 * tol(), "turned {turned}: {d}");
                    }
                }
                Err(SetbackError::NoCrossing {
                    why: CrossingMiss::OffFace,
                    ..
                }) if !clear => {}
                other => panic!("turned {turned}, clear {clear}: {other:?}"),
            }
        }
    }
}
