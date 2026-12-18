// Written for solidcorex. Apache-2.0.
//! Where the largest size on a blend's faces is bound (#24997).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{Feet, FitKind, STEPS, Sized, Touch, largest_size_on_its_faces, least_meeting};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The wall `[0, 30] x [0, 2] x [0, 10]`.
fn wall() -> Brep {
    let doc = Document::default();
    let c = [[0.0, 0.0], [30.0, 0.0], [30.0, 2.0], [0.0, 2.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// A round 3 on one top edge of the 2-wide wall: its rail on the top runs off at the far top
/// edge (y = 0) at radius 2, and the fit names the top face and a point of that edge.
#[test]
fn the_fit_names_the_face_and_the_boundary_point_its_rail_reaches() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let Some(Sized::Fit(fit, site)) = largest_size_on_its_faces(
        Feet::Proved,
        &b,
        e,
        &ball,
        FitKind::Radius,
        3.0,
        [1.0, 1.0],
        None,
        None,
        &mut budget,
        &stop,
    )
    .unwrap() else {
        panic!("no fit");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let top = b.edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0))).unwrap();
    assert!(top.fins().any(|f| f.face == site.face));
    assert!(b.edge(e).unwrap().fins().any(|f| f.face == site.face));
    let at = site.at.unwrap();
    assert!(at.y.abs() < 1e-9 && (at.z - 10.0).abs() < 1e-9, "{at:?}");
    assert!((0.0..=30.0).contains(&at.x), "{at:?}");
}

/// The pin's `only` (`LargestSizeOnItsFaces(pOnly)`): sized on the top alone, the round 3 on
/// the wall's top back edge is bound at 2 as on both faces; on the side alone, whose far edge
/// (z = 0) lies past twice the round, nothing bounds it.
#[test]
fn only_one_face_sizes_only_the_rail_on_it() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let top = b
        .edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0)))
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| ball.faces.contains(f))
        .unwrap();
    let side = *ball.faces.iter().find(|f| **f != top).unwrap();
    let mut sized = |only| {
        largest_size_on_its_faces(
            Feet::Proved,
            &b,
            e,
            &ball,
            FitKind::Radius,
            3.0,
            [1.0, 1.0],
            None,
            Some(only),
            &mut budget,
            &stop,
        )
        .unwrap()
    };
    let Some(Sized::Fit(fit, site)) = sized(top) else {
        panic!("no fit");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    assert_eq!(site.face, top);
    assert!(sized(side).is_none());
}

/// Row PF2896: a plate 0.975 thick on y in `[0, 0.975]` less a ball of radius 0.974 whose pole
/// is turned 0.1 rad off the plate's face into the plate, its seam over the top in the plane
/// x = 0, then drilled by a hole of radius 0.05 along y through the top, which cuts the seam
/// in two: the piece from the hole to the pole lies inside the band a round 0.3 on the rim
/// takes off. The seam is no boundary of the sphere face: nothing bounds the round below
/// its own size (the piece read as a boundary bound it at 0, at the pole).
#[test]
fn a_seam_cut_by_a_hole_bounds_nothing() {
    use scx_boolean::{BooleanOp, boolean};
    let doc = Document::default();
    let made = |f: &dyn Fn(&mut scx_brep::op::Cx<'_>) -> Brep| f(&mut PlainCx::new().cx(&doc));
    let (s, c) = scx_num::fmath::sin_cos(0.1);
    let frame = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            scx_num::vector3d::Vec3::new(z[0], z[1], z[2]),
            scx_num::vector3d::Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    };
    let plate = made(&|cx| {
        let f = frame([-2.4375, 0.0, -2.4375], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::block(&f, [mm(4.875), mm(0.975), mm(4.875)], cx)
            .unwrap()
            .body
    });
    let ball = made(&|cx| {
        let f = frame([0.0; 3], [0.0, s, c], [0.0, c, -s]);
        scx_make::sphere(&f, mm(0.974), cx).unwrap().body
    });
    let drill = made(&|cx| {
        let f = frame([0.0, 0.5, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&f, mm(0.05), mm(1.0), cx).unwrap().body
    });
    let op = |a: &Brep, b: &Brep| made(&|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body);
    let b = op(&op(&plate, &ball), &drill);
    let e = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                p.y.abs() < 1e-9 && (scx_num::fmath::hypot(p.x, p.z) - 0.974).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 0.3, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let fit = largest_size_on_its_faces(
        Feet::Proved,
        &b,
        e,
        &ball,
        FitKind::Radius,
        0.3,
        [1.0, 1.0],
        None,
        None,
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(
        match fit {
            None => true,
            Some(Sized::Fit(f, _) | Sized::Withheld(f)) => f >= 0.3,
        },
        "{fit:?}"
    );
}

/// The face of `ball` whose surface holds `q`, and the other.
fn rails_at(ball: &super::Ball<'_>, q: Point3) -> (usize, usize) {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let k = (0..2)
        .find(|&k| {
            let inv = ball.surfaces[k]
                .invert(q, None, None, &mut budget, &stop)
                .unwrap();
            inv.foot().distance < 1e-9
        })
        .unwrap();
    (k, 1 - k)
}

/// The pin's far test (#27610, solidcore#3553): a point of one face whose foot on the other
/// face's surface lies past twice the farthest a ball up to the largest radius reaches has no
/// ball, found after that one drop (the budget charged one foot, as one drop of it charges),
/// where the search would make up to 94; a point within reach is searched as before, and the
/// ball found is the one through it.
#[test]
fn a_point_past_the_reach_of_every_ball_takes_one_drop() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    // on the top's plane, 52 from the back's (y = 2): past 2 x (3 + 3) and the zone
    let far = Point3::new(15.0, -50.0, 10.0);
    let (k, j) = rails_at(&ball, far);
    let mut one = Budget::unlimited();
    super::foot(ball.surfaces[j], far, None, &mut one, &stop)
        .unwrap()
        .unwrap();
    let mut spent = Budget::unlimited();
    let through = super::ball_through(
        Feet::Proved,
        &ball,
        k,
        far,
        3.0,
        [1.0, 1.0],
        &mut spent,
        &stop,
    )
    .unwrap();
    assert!(through.is_none());
    assert_eq!(spent.used(), one.used());
    // on the top 2 from the back: the ball of radius 2, after the search's drops
    let near = Point3::new(15.0, 0.0, 10.0);
    let mut spent = Budget::unlimited();
    let through = super::ball_through(
        Feet::Proved,
        &ball,
        k,
        near,
        3.0,
        [1.0, 1.0],
        &mut spent,
        &stop,
    )
    .unwrap();
    let Some(Touch::Ball(through)) = through else {
        panic!("{through:?}");
    };
    assert!((through.rho - 2.0).abs() < 1e-9, "{}", through.rho);
    assert!(
        spent.used() > 30 * one.used(),
        "{} {}",
        spent.used(),
        one.used()
    );
}

/// Rows PF3745 and PF5557: a fit's feet run through decision site `FitFoot`, and a ball's
/// centre on a NURBS surface is dropped from its last foot in every mode. The round 3 on the
/// wall's top back edge, its back face's plane as a NURBS surface: the ball through the top's
/// far edge is 2 in every mode. Under Sample (a NURBS surface among the balls') the fit gets
/// the sampled feet and is marked decided (`Owed::FitFoot`); under Prove and Defer the
/// certified feet and no such mark. The centres' drops after the first follow the sheet from
/// the last foot (`Owed::FitSheet`, pending: marked in every mode); with the back as its
/// plane they are its closed form and owe nothing.
#[test]
fn a_ball_s_centre_follows_its_sheet_in_every_mode() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings, decided, settle};
    use scx_num::cert::{Owed, Proofs};
    use scx_num::extent2d::Extent2d;
    use scx_surface::Surface;
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (plain, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let near = Point3::new(15.0, 0.0, 10.0);
    let (k, j) = rails_at(&plain, near);
    let over =
        Extent2d::from_corners(Point2::new(-1000.0, -1000.0), Point2::new(1000.0, 1000.0)).unwrap();
    let Surface::Plane(back) = plain.surfaces[j] else {
        panic!("the back is a plane");
    };
    let nurbs = Surface::Nurbs(back.to_nurbs(&over).unwrap().into());
    for (proofs, with_nurbs, sampled) in [
        (Proofs::Prove, true, false),
        (Proofs::Defer, true, false),
        (Proofs::Sample, false, false),
        (Proofs::Sample, true, true),
    ] {
        let mut surfaces = plain.surfaces;
        if with_nurbs {
            surfaces[j] = &nurbs;
        }
        let ball = super::Ball {
            faces: plain.faces,
            surfaces,
            sides: plain.sides,
            spine: plain.spine,
            zone: plain.zone,
            owes: super::Owing::default(),
        };
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mark = cx.scratch.owed_mark();
        let (took, touch) = super::fit_feet(&mut cx, &[&ball], 1e-5, |feet, _| {
            let mut budget = Budget::unlimited();
            let touch =
                super::ball_through(feet, &ball, k, near, 3.0, [1.0, 1.0], &mut budget, &stop)?;
            Ok((matches!(feet, Feet::Sampled(..)), touch))
        })
        .unwrap();
        assert_eq!(took, sampled, "{proofs:?} {with_nurbs}");
        let Some(Touch::Ball(through)) = touch else {
            panic!("{proofs:?} {with_nurbs}: {touch:?}");
        };
        assert!(
            (through.rho - 2.0).abs() < 1e-9,
            "{proofs:?} {with_nurbs}: {}",
            through.rho
        );
        let mut out = b.clone();
        let _ = settle(&mut out, &mut scratch, mark);
        let owed: Vec<Owed> = decided(&out).iter().map(|(_, o)| *o).collect();
        let marked = |o: Owed| owed.contains(&o) || out.noted().iter().any(|n| n.owed() == Some(o));
        assert_eq!(marked(Owed::FitFoot), sampled, "{proofs:?} {with_nurbs}");
        assert_eq!(
            marked(Owed::FitSheet),
            with_nurbs,
            "{proofs:?} {with_nurbs}"
        );
    }
}

/// Row PF5608: the two balls one exactly at a station (their radii's difference `0.0`
/// there) meet there, and nowhere else. The difference `s - 1/2` is `0.0` at station 16
/// of 32 and changes sign there alone; the mean `1 - s` is least past it. Bracketed by
/// signs alone, the interval from that station to the next (both `+`) was bisected to its
/// far end, `s = 17/32`, where the two balls are not one, and its mean kept as the least.
#[test]
fn two_balls_one_at_a_station_meet_there() {
    assert_eq!(STEPS, 32);
    let found = least_meeting(|s| Ok(Some((s - 0.5, 1.0 - s)))).unwrap();
    assert_eq!(found, Some((0.5, 0.5)));
    // the difference the other way, and one at the edge's start
    let found = least_meeting(|s| Ok(Some((0.5 - s, s)))).unwrap();
    assert_eq!(found, Some((0.5, 0.5)));
    let found = least_meeting(|s| Ok(Some((s, 1.0 - s)))).unwrap();
    assert_eq!(found, Some((1.0, 0.0)));
}

/// Row PF5614 (t2's synthetic): a midpoint that does not read breaks its bracket, as a
/// station that does not read brackets nothing. The difference `s - 0.51` changes sign
/// between stations 16 and 17 of 32 (`0.5`, `0.53125`); the bisection reads `0.515625`
/// (difference `0.005625`, not a meeting) and then `0.5078125`, which does not read. The
/// last midpoint read, mean `0.484375` at `s = 0.515625`, was kept as the meeting.
#[test]
fn a_bisection_meeting_a_point_that_does_not_read_is_no_meeting() {
    assert_eq!(STEPS, 32);
    let holed = |s: f64| Ok((s != 0.507_812_5).then_some((s - 0.51, 1.0 - s)));
    assert_eq!(least_meeting(holed).unwrap(), None);
    // the same difference reading everywhere meets at `0.51`, mean `0.49`
    let (mean, s) = least_meeting(|s| Ok(Some((s - 0.51, 1.0 - s))))
        .unwrap()
        .unwrap();
    assert!(
        (s - 0.51).abs() < 1e-12 && (mean - 0.49).abs() < 1e-12,
        "{mean} {s}"
    );
    // a clean bracket elsewhere on the edge is still the meeting, and the broken one's
    // midpoint no longer undercuts it: the difference `(s - 0.51)(s - 0.8)` changes sign
    // again at `0.8`, mean `s` there `0.8` (the broken bracket's last midpoint `0.515625`)
    let two = |s: f64| Ok((s != 0.507_812_5).then_some(((s - 0.51) * (s - 0.8), s)));
    let (mean, s) = least_meeting(two).unwrap().unwrap();
    assert!(
        (s - 0.8).abs() < 1e-12 && (mean - 0.8).abs() < 1e-12,
        "{mean} {s}"
    );
}

/// Row PF5557: a boundary point sizes a ball only where the blend's own section shows it
/// touches there. The round 3 on the wall's top back edge, confirmed on its section: bound
/// at 2 where the rail reaches the far top edge. With no section ever settling (an accuracy
/// no residual is within: the failed-section control) no point is shown to bound or not, so
/// the size is withheld, no bound below 2, never named.
#[test]
fn a_fit_whose_sections_fail_names_no_size() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let mut sized = |accuracy: f64| {
        let rolled = super::Rolled {
            off: [None, None],
            radius: 3.0,
            tolerance: 1e-6,
            accuracy,
        };
        largest_size_on_its_faces(
            Feet::Proved,
            &b,
            e,
            &ball,
            FitKind::Radius,
            3.0,
            [1.0, 1.0],
            Some(&rolled),
            None,
            &mut budget,
            &stop,
        )
        .unwrap()
    };
    let Some(Sized::Fit(fit, _)) = sized(1e-6) else {
        panic!("no fit confirmed");
    };
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let Some(Sized::Withheld(below)) = sized(f64::NAN) else {
        panic!("a fit named on failed sections");
    };
    assert!((below - 2.0).abs() < 1e-6, "{below}");
}

/// Docs/12 `drop-verdict-takes-a-saddle` (t2's case, review 1218zz30): on `S = (u, u^2, v)`
/// over `[-1, 1]^2`, `p = (0, 1, 0)` is square to the surface at `(0, 0)`, distance 1, a
/// farthest point along u (the nearest are `(+-sqrt(1/2), 0)`, distance `sqrt(3/4)`): no
/// foot, for the search. `p = (0, -1, 0)` there is the nearest: a foot. `p = (4, 1, 0)` from
/// `(0.9, 0)` reaches the end u = 1 pointing out of it, moved from its guess: a candidate
/// for the search (the pin's `MovedFoot`), not the answer.
#[test]
fn a_square_point_is_a_foot_only_where_nearest() {
    use super::{Verdict, verdict};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    let u = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [-1.0, 1.0, -1.0],
        [-1.0, 1.0, 1.0],
        [0.0, -1.0, -1.0],
        [0.0, -1.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, 1.0, 1.0],
    ];
    let s = Surface::Nurbs(
        NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None)
            .unwrap()
            .into(),
    );
    let at = Point2::new(0.0, 0.0);
    assert!((s.point(at) - Point3::ORIGIN).length() < 1e-12);
    let up = Point3::new(0.0, 1.0, 0.0);
    assert_eq!(verdict(&s, up, at, at), Verdict::Refused);
    assert_eq!(
        verdict(&s, Point3::new(0.0, -1.0, 0.0), at, at),
        Verdict::Foot
    );
    let end = Point2::new(1.0, 0.0);
    let p = Point3::new(4.0, 1.0, 0.0);
    assert_eq!(verdict(&s, p, Point2::new(0.9, 0.0), end), Verdict::Moved);
    assert_eq!(verdict(&s, p, end, end), Verdict::Foot);
}
