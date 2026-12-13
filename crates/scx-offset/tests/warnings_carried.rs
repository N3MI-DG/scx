// Written for solidcorex. Apache-2.0.
//! An offset made of steps keeps every step's warnings (row PF3482): a feature thinner than
//! the resolution that a step removes is named by its `FeatureRemoved` warning in the result's
//! report, not only by the record on the body. Each test takes one composing route with a
//! step under the resolution inside it: a step's tread raised to within half a zone of its
//! top (`step_landing`), which lands on the top with a warning on the riser.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Removal, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_make::Turn;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};

use crate::sc_b11::{
    extrude_xy, face_at, fillet, frame, mm, polygon, sound, sphere, union, vol, with_cx,
};

/// An L-section bar 10 deep: a floor 20 wide at `y = 10`, its left half raised by a riser 3
/// zones tall; with its tread, its riser and the tread's raise that leaves half a zone.
fn step() -> (Brep, FaceId, FaceId, f64) {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * zone, 5.0]);
    (b, tread, riser, 2.5 * zone)
}

/// The faces `warnings` name as removed (collapsed).
fn removed(made: &scx_brep::op::Done<scx_offset::Offset>) -> Vec<Entity> {
    made.report
        .warnings
        .iter()
        .filter(|w| {
            w.kind
                == WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                }
        })
        .map(|w| w.entity)
        .collect()
}

/// A round on the bar's far bottom edge, its end face asked with the tread: the round is
/// carried (taken off, the faces moved, made again: `blends::follow`) and the move lands the
/// tread. The move's warning on the riser reaches the result.
#[test]
fn the_move_under_a_carried_round_keeps_its_warning() {
    let (bar, _, _, d) = step();
    let b = fillet(&bar, &[[20.0, 0.0, 5.0]], 1.0);
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * d / 2.5, 5.0]);
    let end = face_at(&b, [20.0, 5.0, 5.0]);
    let made =
        with_cx(|cx| offset_faces(&b, &[(tread, mm(d)), (end, mm(d))], Join::Extend, cx)).unwrap();
    sound("round", &made.body);
    assert_eq!(
        removed(&made),
        vec![Entity::Face(riser)],
        "{:?}",
        made.report
    );
    assert_eq!(made.body.removed().len(), 1, "{:?}", made.body.removed());
}

/// A ball of radius 3 at `c`, beside the bar (a lump of its own).
fn ball_beside(bar: &Brep, c: [f64; 3]) -> (Brep, FaceId) {
    let b = union(bar, &sphere(c, 3.0));
    let ball = face_at(&b, [c[0] + 3.0, c[1], c[2]]);
    (b, ball)
}

/// The ball asked with the tread, both at 2.5 zones (row PF3839): the tread lands on the top
/// with the warning on the riser, and the ball, no level, moves on after on the landed body
/// (`passes::squeezed`). On main the ball kept the landing from being read and the joined move
/// refused `TopologyChanges` on the riser and tread. Volume: the bar to its top less the
/// riser's sliver (the record bounds it) and the ball of `3 + d`, exact.
#[test]
fn the_ball_moves_on_after_the_tread_lands() {
    let (bar, _, _, d) = step();
    let zone = d / 2.5;
    let top = 10.0 + 3.0 * zone;
    let (b, ball) = ball_beside(&bar, [40.0, 5.0, 5.0]);
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * zone, 5.0]);
    let made =
        with_cx(|cx| offset_faces(&b, &[(tread, mm(d)), (ball, mm(d))], Join::Extend, cx)).unwrap();
    sound("ball and tread", &made.body);
    assert_eq!(made.body.faces().len(), 7);
    assert_eq!(
        removed(&made),
        vec![Entity::Face(riser)],
        "{:?}",
        made.report
    );
    let [r] = made.body.removed() else {
        panic!("{:?}", made.body.removed());
    };
    let r_ball = 3.0 + d;
    let ball_v = 4.0 / 3.0 * core::f64::consts::PI * r_ball * r_ball * r_ball;
    let raised = 10.0 * (20.0 * (10.0 + d) + 10.0 * (top - 10.0 - d));
    let moved = (vol(&made.body) - ball_v - raised).abs();
    assert!(
        (moved - 100.0 * (top - 10.0 - d)).abs() <= 1e-10 * raised,
        "moved {moved}"
    );
    assert!(r.bound >= moved, "{r:?} moved {moved}");
}

/// The oblate spheroid of semi-axes 3, 3, 2 about the z axis through `c`: two faces of
/// revolution, a closed group (`crate::revolved`, research 74 §104).
fn spheroid(c: [f64; 3]) -> Brep {
    let p = Point2::new;
    let (a, h) = (3.0, 2.0);
    let q = |s: Point2, e: Point2| {
        Segment::ellipse(
            p(0.0, 0.0),
            Vec2::new(a, 0.0),
            h / a,
            [s, e],
            Sense::Forward,
        )
    };
    let region = Region::new(
        vec![
            q(p(0.0, -h), p(a, 0.0)),
            q(p(a, 0.0), p(0.0, h)),
            Segment::line(p(0.0, h), p(0.0, -h)),
        ],
        vec![],
        scx_brep::Document::default().resolution(),
    )
    .unwrap();
    let axis = frame(c, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        scx_make::revolve(&region, &axis, Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// A spheroid beside the bar, asked whole with the tread: the spheroid is carried (offset
/// whole on its revolutions, `revolved::carry`) and the join lands the tread on the carried
/// body. The landing's warning on the riser reaches the result through the carry's
/// composition (row PF3482's revolved-carry route).
#[test]
fn the_landing_after_a_carried_revolution_keeps_its_warning() {
    let (bar, _, _, d) = step();
    let zone = d / 2.5;
    let b = union(&bar, &spheroid([40.0, 5.0, 5.0]));
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * zone, 5.0]);
    let mut asks: Vec<(FaceId, Length)> = b
        .faces()
        .filter(|f| scx_surface::revolution_axis(f.surface()).is_some())
        .map(|f| (f.id(), mm(d)))
        .collect();
    assert_eq!(asks.len(), 2);
    asks.push((tread, mm(d)));
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    sound("spheroid and tread", &made.body);
    assert_eq!(made.body.faces().len(), 8);
    assert_eq!(
        removed(&made),
        vec![Entity::Face(riser)],
        "{:?}",
        made.report
    );
    assert_eq!(made.body.removed().len(), 1, "{:?}", made.body.removed());
}
