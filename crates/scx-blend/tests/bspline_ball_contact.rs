// Written for solidcorex. Apache-2.0.

//! A NURBS face whose zone is read where the ball touches it, not at the edge (row `PF4093`;
//! the pin's #31740, solidcraft #23594, `issue_2652_ball_on_a_bspline_round.rs`).
//!
//! A face of no natural quadric is read as wide as the ball by its curvature at 17 stations
//! along the edge (pin #2652, `closed::still::focal`). Where the edge's points find the zone
//! open, the face is read again at each station's ball contact: the face's radius at the edge
//! itself is not where the ball rolls, and the round takes that strip away. The second
//! reading only lifts the first. The bodies are the pin test's own, recorded from the pin
//! (its record opened by scx and written as scx record text):
//! - **The leaning two-radius block.** A 10 x 10 x 6 block whose right wall, corner and back
//!   wall lean out 0.5 per unit of depth; the corner is a B-spline of two arcs, radius 2 for
//!   45 degrees then 2.5. Across the top edge the corner's radius of curvature toward the ball
//!   is 2 / cos = 2.236, then 2.5 / cos = 2.795 (cos of the lean), crossing the ball's 2.5. The
//!   ball R2.5 touches the corner 1.382 below the top, where those radii are 3.009 and 3.568:
//!   wider than the ball. It was refused (`OffsetCollapses`), judged at the edge. Its whole
//!   top outline at R2 (the pin builds it too) is refused before and after, a rail on the
//!   walls at a knot line, not this row's reading.
//! - **The wave's crest.** An upright wall cuts a crest, an ellipse of semi-axes 8 along x
//!   and B(y) down; at the edge the crest's radius of curvature is 1.488 at the ends and 0.829
//!   in the middle, crossing the ball's 1. The ball R1 touches the crest where its radius is
//!   4.66 in the middle (2.32 at the ends). scx built it before this row as well (its edge
//!   reading does not find the zone open), the same build.
//! - **The upright two-radius block.** The same corner, upright: at the contacts its radii
//!   are those at the edge, and R2 is still refused (the pin names 2 less the fit margin;
//!   scx names no size, as before).
//!
//! The pin's answers on the same bodies (pin `22ba5d37ce`): leaning R2 builds removing
//! 21.194697843246, R2.5 32.708632135469 (12 faces, 27 edges, 17 vertices, 5 rounds each);
//! the wave R1 builds removing 0.401767653726 (8, 18, 12, 1); the upright block R2 is
//! refused `OffsetCollapses` naming 1.99.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, PlanError, Size, TraceError, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The pin's body `name` (its record, in scx record text).
fn body(name: &str) -> Brep {
    let text = match name {
        "leaning" => include_str!("data/bspline_ball_contact_leaning.txt"),
        "wave" => include_str!("data/bspline_ball_contact_wave.txt"),
        "two" => include_str!("data/bspline_ball_contact_two.txt"),
        _ => panic!("{name}"),
    };
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The edges whose ends both pass `at`.
fn edges_where(body: &Brep, at: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| at(e.start().point()) && at(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The top outline (z = 0).
fn top_outline(body: &Brep) -> Vec<EdgeId> {
    edges_where(body, |p| p.z.abs() < 1e-9)
}

/// The wave's edge between the crest and the upright wall at x = 8 cos 0.2.
fn wave_edge(body: &Brep) -> Vec<EdgeId> {
    let x = 8.0 * scx_num::fmath::cos(0.2);
    edges_where(body, |p| (p.x - x).abs() < 1e-9 && p.z < 0.0)
}

/// One call rounding `edges` at `r`, checked a solid.
fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
    let body = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    Ok(body)
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Faces, edges and vertices.
fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// How far the rounds of `made` (its faces not in `before`) are from rounds of radius `r` on
/// `walls` (faces of `before`), and the points judged (the pin's `round_off_its_faces`). Over
/// a 41 x 9 grid of each round's uv box (a tenth to nine tenths across), a point x with unit
/// normal n has its ball's centre at x + r n or x - r n; each wall's distance from it is read
/// where the centre's foot on it is square (its normal through the centre), else not. A round
/// rolls on the two walls r from the most of its centres; a point is judged where both feet
/// are, its error the larger of the two distances off r.
fn round_off_its_walls(before: &Brep, made: &Brep, walls: &[FaceId], r: f64) -> (f64, usize) {
    let stop = Stop::new();
    let wall_surfaces: Vec<&Surface> = walls
        .iter()
        .map(|&f| before.face(f).unwrap().surface())
        .collect();
    let distance = |s: &Surface, c: Point3| -> Option<f64> {
        let inv = s
            .invert(c, None, None, &mut Budget::unlimited(), &stop)
            .ok()?;
        let at = inv.foot().at;
        let p = s.point(at);
        let n = s.normal(at, [Approach::Above; 2])?.as_vec();
        let d = c - p;
        (d.cross(n).length() <= 1e-6 * d.length().max(1.0)).then(|| d.length())
    };
    let olds: Vec<Surface> = before.faces().map(|f| f.surface().clone()).collect();
    let mut worst = 0.0_f64;
    let mut judged = 0;
    for f in made.faces() {
        if olds.contains(f.surface()) {
            continue;
        }
        let s = f.surface();
        let b = f.uv_box().unwrap();
        let mut points: Vec<[Vec<Option<f64>>; 2]> = Vec::new();
        for i in 0..=40 {
            for j in 1..=9 {
                let uv = Point2::new(
                    b.x_min() + (b.x_max() - b.x_min()) * f64::from(i) / 40.0,
                    b.y_min() + (b.y_max() - b.y_min()) * f64::from(j) / 10.0,
                );
                let x = s.point(uv);
                let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
                    continue;
                };
                let n = n.as_vec();
                points.push([1.0, -1.0].map(|sign| {
                    let c = x + n * (r * sign);
                    wall_surfaces.iter().map(|w| distance(w, c)).collect()
                }));
            }
        }
        let error = |p: &[Vec<Option<f64>>; 2], (one, two): (usize, usize)| {
            p.iter()
                .filter_map(|g| Some((g[one]? - r).abs().max((g[two]? - r).abs())))
                .min_by(f64::total_cmp)
        };
        let pairs =
            (0..walls.len()).flat_map(|one| (one + 1..walls.len()).map(move |two| (one, two)));
        let fits = |pair| {
            points
                .iter()
                .filter(|p| error(p, pair).is_some_and(|e| e <= 1e-3))
                .count()
        };
        let pair = pairs.max_by_key(|&pair| fits(pair)).unwrap();
        for p in &points {
            if let Some(e) = error(p, pair) {
                worst = worst.max(e);
                judged += 1;
            }
        }
    }
    (worst, judged)
}

/// The faces of `b` that are not planes.
fn curved_walls(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The leaning block: R2.5 builds (refused on main, `OffsetCollapses` naming 2.226, the corner's
/// 2.236 at the edge less the fit margin: judged at the edge), with the pin's topology (12
/// faces, 27 edges, 17 vertices), removing the pin's volume (to 1e-6 of it), each round its
/// ball's: off every point of it, the ball's centre 2.5 below the top and 2.5 from the wall it
/// rolls on (to 1e-6). R2, which the pin builds too, is refused before and after (a rail on the
/// walls at a knot line, an open gap).
#[test]
fn a_ball_wider_than_the_nurbs_at_the_edge_only_rolls_where_it_touches() {
    let part = body("leaning");
    assert_eq!(counts(&part), (7, 15, 10));
    // the walls and the top
    let walls: Vec<FaceId> = part.faces().map(scx_brep::Face::id).collect();
    let (r, pin) = (2.5, 32.708_632_135_469);
    let made = round(&part, top_outline(&part), r).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(counts(&made), (12, 27, 17));
    let removed = mass(&part) - mass(&made);
    assert!(
        (removed - pin).abs() <= 1e-6 * pin,
        "{removed} against the pin's {pin}"
    );
    let (worst, judged) = round_off_its_walls(&part, &made, &walls, r);
    assert!(judged > 1000, "judged {judged}");
    assert!(worst <= 1e-6, "worst {worst:e}");
}

/// The wave's crest: R1 builds (as before: the edge's reading does not find it open), one
/// round, with the pin's topology and volume (to 1e-6 of it), the ball's: 1 from the wall and
/// 1 from the crest.
#[test]
fn a_ball_wider_than_a_wave_s_crest_at_the_edge_rounds_where_it_touches() {
    let part = body("wave");
    assert_eq!(counts(&part), (7, 15, 10));
    let edge = wave_edge(&part);
    assert_eq!(edge.len(), 1);
    let made = round(&part, edge, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(counts(&made), (8, 18, 12));
    let pin = 0.401_767_653_726;
    let removed = mass(&part) - mass(&made);
    assert!(
        (removed - pin).abs() <= 1e-6 * pin,
        "{removed} against the pin's {pin}"
    );
    let (worst, judged) = round_off_its_walls(&part, &made, &curved_walls(&part), 1.0);
    assert!(judged > 200, "judged {judged}");
    assert!(worst <= 1e-6, "worst {worst:e}");
}

/// The upright two-radius block's corner edge alone: at the ball's contacts the corner's radii
/// are those at the edge (2, then 2.5), so the zone stays open and R2 is refused
/// `OffsetCollapses`, as by the pin. The pin names 1.99 (2 less the fit margin); scx names no
/// size, as on main (the fit is refused when built, row `PF3343`).
#[test]
fn a_ball_as_wide_as_the_nurbs_where_it_touches_along_part_of_the_edge_is_refused() {
    let part = body("two");
    // the corner: the one top edge whose middle is off its chord
    let corner: Vec<EdgeId> = top_outline(&part)
        .into_iter()
        .filter(|&e| {
            let x = part.edge(e).unwrap();
            let scx_brep::EdgeShape::Curve { curve, interval } = x.shape() else {
                return false;
            };
            let (a, b) = (x.start().point(), x.end().point());
            let mid = curve.point(interval.mid());
            (mid - (a + (b - a) * 0.5)).length() > 0.1
        })
        .collect();
    assert_eq!(corner.len(), 1);
    match round(&part, corner, 2.0) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { .. },
            ..
        })) => {}
        got => panic!("{:?}", got.map(|_| ())),
    }
}
