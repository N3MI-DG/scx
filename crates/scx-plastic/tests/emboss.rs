// Written for solidcorex. Apache-2.0.
//! The emboss (`scx_plastic::emboss`, research 88 PT38) against closed-form volumes: a
//! raised and a sunk rectangle on a block's top, a rectangle on a cylinder's wall (the
//! prism's strip between the wall and the raised radius), and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, check};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::FeatureError;
use scx_plastic::emboss::{DEPTH, Emboss, EmbossCause, emboss, emboss_anchor};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn rect(w: f64, h: f64) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [(-a, -b), (a, -b), (a, b), (-a, b)];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A 40 x 30 x 10 block and its top face.
fn slab() -> (Brep, FaceId) {
    let m = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap();
    (m.body, m.faces.top)
}

fn cause<T: core::fmt::Debug>(r: Result<T, FeatureError<EmbossCause>>) -> EmbossCause {
    match r.unwrap_err() {
        FeatureError::Op { cause, .. } => cause,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_raised_rectangle_adds_its_prism_over_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    // the sketch lies above the face: the prism reaches down onto it
    for z in [10.0, 25.0] {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([20.0, 15.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: top,
            at: p(20.0, 15.0, 10.0),
            depth: 2.0,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        near(
            volume(out.body.body()),
            40.0 * 30.0 * 10.0 + 6.0 * 4.0 * 2.0,
            1e-7,
        );
    }
}

#[test]
fn a_sunk_rectangle_removes_its_prism_from_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: -3.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        40.0 * 30.0 * 10.0 - 6.0 * 4.0 * 3.0,
        1e-7,
    );
}

#[test]
fn two_profiles_are_applied_together() {
    let (body, top) = slab();
    let at = |cx: f64, w: f64, h: f64| {
        let (a, b) = (0.5 * w, 0.5 * h);
        let c = [(cx - a, -b), (cx + a, -b), (cx + a, b), (cx - a, b)];
        let segs = (0..4)
            .map(|i| {
                Segment::line(
                    Point2::new(c[i].0, c[i].1),
                    Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
                )
            })
            .collect();
        Region::new(segs, Vec::new(), doc().resolution()).unwrap()
    };
    let regions = [at(-8.0, 6.0, 4.0), at(8.0, 5.0, 5.0)];
    let e = Emboss {
        regions: &regions,
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(volume(out.body.body()), 12_000.0 + 24.0 + 25.0, 1e-7);
    // one of them off the face names it
    let off = [at(-8.0, 6.0, 4.0), at(40.0, 5.0, 5.0)];
    let e = Emboss { regions: &off, ..e };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![2] }
    );
}

/// The area of the annular strip `|y| <= w` between circles of radii `r1 < r2` (on one side).
fn strip(r1: f64, r2: f64, w: f64) -> f64 {
    let f = |r: f64| w * (r * r - w * w).sqrt() + r * r * (w / r).asin();
    f(r2) - f(r1)
}

#[test]
fn a_rectangle_on_a_cylinder_wall_is_the_prism_between_the_wall_and_the_raised_radius() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let body = m.body;
    let r = rect(2.0, 3.0);
    // tangent plane at x = 10: its x runs round the wall (+y), its y along the axis
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let base = PI * 100.0 * 20.0;
    // the straight prism of width 2 through the ring, 3 high, outside the wall
    near(
        volume(out.body.body()),
        base + 3.0 * strip(10.0, 11.0, 1.0),
        1e-6,
    );
    // sunk by the same depth removes the strip between radii 9 and 10
    let e = Emboss { depth: -1.0, ..e };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        base - 3.0 * strip(9.0, 10.0, 1.0),
        1e-6,
    );
}

/// The rod of `radius` about z, 20 long, its wall one face with its seam at angle 0, or in two half
/// turns that meet at angles 0 and pi, or the bore of `radius` through a rod 10 thicker.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Round {
    Rod,
    Halves,
    Bore,
}

fn round(kind: Round, radius: f64) -> Brep {
    let upright = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = |f: &Frame, r: f64, h: f64| {
        cylinder(f, Length::from_mm(r), Length::from_mm(h), &doc())
            .unwrap()
            .body
    };
    match kind {
        Round::Rod => rod(&upright, radius, 20.0),
        Round::Halves => {
            let (a, b) = (Point2::new(radius, 0.0), Point2::new(-radius, 0.0));
            let half = |s, e| Segment::arc(Point2::new(0.0, 0.0), s, e, Sense::Forward);
            let reg =
                Region::new(vec![half(a, b), half(b, a)], Vec::new(), doc().resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
            with_cx(|cx| extrude(&reg, &upright, span, cx))
                .unwrap()
                .body
        }
        Round::Bore => {
            let hole = frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let (outer, hole) = (rod(&upright, radius + 10.0, 20.0), rod(&hole, radius, 22.0));
            with_cx(|cx| boolean(&outer, &hole, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        }
    }
}

/// `width` x 3 put on `kind`'s wall by `depth`, on the plane that touches the wall at `angle`, on
/// each face of the wall in turn (the answer must not depend on which half is picked): the volume
/// it changes, its body clean under the full check, or the cause it is refused by.
fn on_round(
    kind: Round,
    radius: f64,
    width: f64,
    depth: f64,
    angle: f64,
) -> Vec<Result<f64, EmbossCause>> {
    let body = round(kind, radius);
    let before = volume(&body);
    let (st, ct) = angle.sin_cos();
    let r = rect(width, 3.0);
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), if kind == Round::Halves { 2 } else { 1 });
    walls
        .into_iter()
        .map(|face| {
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame(
                    [radius * ct, radius * st, 10.0],
                    [ct, st, 0.0],
                    [-st, ct, 0.0],
                ),
                face,
                at: p(radius * ct, radius * st, 10.0),
                depth,
            };
            match with_cx(|cx| emboss(&body, &e, cx)) {
                Ok(out) => {
                    let found = with_cx(|cx| check(out.body.body(), cx, Scope::Full)).unwrap();
                    assert!(
                        found.is_clean(),
                        "{kind:?} {width} by {depth} at {angle}: {found:?}"
                    );
                    Ok(volume(out.body.body()) - before)
                }
                Err(FeatureError::Op { cause, .. }) => Err(cause),
                Err(other) => panic!("{other:?}"),
            }
        })
        .collect()
}

/// The volume a rectangle `width` x 3 changes: the straight prism through the ring between the
/// wall and the raised or sunk radius.
fn ring_part(kind: Round, radius: f64, width: f64, depth: f64) -> f64 {
    let inward = (depth < 0.0) != (kind == Round::Bore);
    let (a, b) = if inward {
        (radius - depth.abs(), radius)
    } else {
        (radius, radius + depth.abs())
    };
    depth.signum() * 3.0 * strip(a, b, 0.5 * width)
}

/// A profile wide beside its wall: under its sides the wall falls far from the tangent plane at
/// its middle, and the emboss must still cover it there. On a rod of radius 30 a rectangle 40
/// wide has sides that land 7.6 below that plane. The same holds in a bore, and wherever the
/// wall's seam runs: through the profile's middle (angle 0), off it (1), beside it (pi / 2) and
/// opposite (pi).
#[test]
fn a_wide_rectangle_is_raised_and_sunk_over_its_whole_width() {
    for kind in [Round::Rod, Round::Halves, Round::Bore] {
        for angle in [0.0, 1.0, FRAC_PI_2, PI] {
            for depth in [1.0, -1.0] {
                let want = ring_part(kind, 30.0, 40.0, depth);
                for got in on_round(kind, 30.0, 40.0, depth, angle) {
                    near(got.unwrap(), want, 1e-6);
                }
            }
        }
    }
}

/// The pin's own cases (`a_projected_emboss_reaches_the_wall_at_a_wide_profiles_ends`): shallow,
/// narrow, deep, sunk, and 58 wide by 10, past the ring's inner circle on the overlap's side.
#[test]
fn a_projected_emboss_reaches_the_wall_at_a_wide_profile_s_ends() {
    for (width, depth) in [
        (40.0, 0.5),
        (4.0, 0.5),
        (40.0, 3.0),
        (50.0, -3.0),
        (58.0, 10.0),
    ] {
        for got in on_round(Round::Rod, 30.0, width, depth, 0.0) {
            near(
                got.unwrap(),
                ring_part(Round::Rod, 30.0, width, depth),
                1e-6,
            );
        }
    }
}

/// Almost as wide, and exactly as wide, as what it lands on: the rod where the depth leaves the axis, the floor's or
/// cap's circle where it goes towards it.
#[test]
fn a_rectangle_as_wide_as_the_wall_is_whole() {
    for (kind, width, depth) in [
        (Round::Rod, 19.0, 1.0),
        (Round::Rod, 19.98, 1.0),
        (Round::Rod, 15.98, -2.0),
        (Round::Bore, 19.98, -1.0),
        (Round::Bore, 15.98, 2.0),
        (Round::Rod, 20.0, 1.0),
        (Round::Rod, 16.0, -2.0),
        (Round::Halves, 20.0, 1.0),
        (Round::Bore, 20.0, -1.0),
        (Round::Bore, 16.0, 2.0),
    ] {
        for angle in [0.0, 1.0] {
            for got in on_round(kind, 10.0, width, depth, angle) {
                near(got.unwrap(), ring_part(kind, 10.0, width, depth), 1e-6);
            }
        }
    }
}

/// A profile wider than the wall it is put on does not land on it whole, and is refused: one wider
/// than the rod or bore where the depth leaves the axis, one wider than the floor's or cap's
/// circle where it goes towards it.
#[test]
fn a_profile_wider_than_the_wall_does_not_fit() {
    for (kind, width, depth) in [
        (Round::Rod, 21.0, 1.0),
        (Round::Rod, 17.0, -2.0),
        (Round::Halves, 21.0, 1.0),
        (Round::Bore, 21.0, -1.0),
        (Round::Bore, 17.0, 2.0),
    ] {
        for got in on_round(kind, 10.0, width, depth, 0.0) {
            assert_eq!(
                got.unwrap_err(),
                EmbossCause::NotFitting { profiles: vec![1] },
                "{kind:?} {width} by {depth}"
            );
        }
    }
    // within the floor's circle, of radius 8
    for got in on_round(Round::Rod, 10.0, 14.0, -2.0, 0.0) {
        near(got.unwrap(), ring_part(Round::Rod, 10.0, 14.0, -2.0), 1e-6);
    }
}

/// A boss on a plate over a blind bore of the same radius and axis: two walls, not one, so a
/// profile laid at the bore's height with the boss picked lies off the boss.
#[test]
fn a_bore_under_a_boss_of_its_radius_is_another_wall() {
    let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = |z: f64, r: f64, h: f64| {
        cylinder(&at(z), Length::from_mm(r), Length::from_mm(h), &doc())
            .unwrap()
            .body
    };
    let op = |a: &Brep, b: &Brep, how| with_cx(|cx| boolean(a, b, how, cx)).unwrap().body;
    let plate = op(
        &rod(0.0, 20.0, 12.0),
        &rod(-1.0, 10.0, 11.0),
        BooleanOp::Subtract,
    );
    let body = op(&plate, &rod(12.0, 10.0, 10.0), BooleanOp::Union);
    let boss = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9)
                && f.bounding_box().is_some_and(|b| b.min().z > 11.0)
        })
        .unwrap()
        .id();
    let r = rect(6.0, 3.0);
    let on = |z: f64| {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face: boss,
            at: p(10.0, 0.0, 17.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&body, &e, cx))
    };
    let out = on(17.0).unwrap();
    near(
        volume(out.body.body()) - volume(&body),
        3.0 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    assert_eq!(
        cause(on(5.0)),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
}

/// A sketch turned on its plane is laid square to the axis, by its x across the wall or along it,
/// whichever it is nearer: the fit is read in the prism's frame, not off the turned sketch. On a
/// rod of radius 10, 13 x 18 fits however it is turned, though its turned box is 20.3 wide, and
/// 20.4 x 1 never does, though its turned box is 18.2 wide.
#[test]
fn a_turned_sketch_is_read_as_it_is_laid() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &doc(),
    )
    .unwrap();
    let base = volume(&m.body);
    let raise = |w: f64, h: f64, degrees: f64| {
        let r = rect(w, h);
        let (s, c) = degrees.to_radians().sin_cos();
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, c, s]),
            face: m.faces.wall,
            at: p(10.0, 0.0, 20.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&m.body, &e, cx)).map(|out| volume(out.body.body()) - base)
    };
    let want = 18.0 * strip(10.0, 11.0, 6.5);
    for degrees in [0.0, 30.0, -30.0, 180.0] {
        near(raise(13.0, 18.0, degrees).unwrap(), want, 1e-6);
        assert_eq!(
            cause(raise(20.4, 1.0, degrees)),
            EmbossCause::NotFitting { profiles: vec![1] },
            "{degrees}"
        );
    }
    // nearer the axis than across it: the sketch's x runs along the wall
    for degrees in [90.0, 60.0, -90.0, -120.0] {
        near(raise(18.0, 13.0, degrees).unwrap(), want, 1e-6);
        assert_eq!(
            cause(raise(1.0, 20.4, degrees)),
            EmbossCause::NotFitting { profiles: vec![1] },
            "{degrees}"
        );
    }
}

/// The rod of radius 30 with a hole of radius 0.5 drilled along x at (`y`, `z`), from x = `from`
/// out through its wall, and each face of its wall.
fn drilled_from(kind: Round, y: f64, z: f64, from: f64) -> (Brep, Vec<FaceId>) {
    let drill = cylinder(
        &frame([from, y, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(0.5),
        Length::from_mm(40.0 - from),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&round(kind, 30.0), &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), if kind == Round::Halves { 2 } else { 1 });
    (body, walls)
}

fn drilled(kind: Round, y: f64) -> (Brep, Vec<FaceId>) {
    drilled_from(kind, y, 10.8, 20.0)
}

/// Whether `q` is outside the solid.
fn open_at(body: &Brep, q: Point3) -> bool {
    classify_point(body, q, &mut Budget::unlimited(), &Stop::new()).unwrap()
        == PointClass::In(body.outside().id())
}

/// A circular hole of a sketch, of radius `r`.
fn void(at: Point2, r: f64) -> Vec<Segment> {
    let (a, b) = (at + Vec2::new(r, 0.0), at - Vec2::new(r, 0.0));
    vec![
        Segment::arc(at, a, b, Sense::Reversed),
        Segment::arc(at, b, a, Sense::Reversed),
    ]
}

/// A wide profile sunk over a small hole through the wall, away from its middle and its corners,
/// removes the ring less the hole, and the hole stays open. A profile with a hole of its own there
/// leaves that part of the wall as it was, raised or sunk. The same whether the wall is one face or
/// two, with the hole beside the edge the two share or across it.
#[test]
fn a_profile_sunk_over_an_opening_leaves_it_open() {
    for kind in [Round::Rod, Round::Halves] {
        for y in [7.0, 0.0] {
            let (body, walls) = drilled(kind, y);
            let before = volume(&body);
            let plain = rect(40.0, 3.0);
            let pierced = Region::new(
                plain.outer().segments().to_vec(),
                vec![void(Point2::new(y, 0.8), 0.6)],
                doc().resolution(),
            )
            .unwrap();
            for face in walls {
                let on = |r: &Region, depth: f64| {
                    let e = Emboss {
                        regions: std::slice::from_ref(r),
                        plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                        face,
                        at: p(30.0, 0.0, 10.0),
                        depth,
                    };
                    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
                    let out = out.body.body();
                    let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
                    assert!(found.is_clean(), "{kind:?} {y} {depth}: {found:?}");
                    for x in [25.0, 28.5, 29.5] {
                        assert!(open_at(out, p(x, y, 10.8)), "{kind:?} {y} {depth} {x}");
                    }
                    volume(out) - before
                };
                // the ring between the two radii, less its part over a hole of radius `r`
                let want = |depth: f64, r: f64| {
                    let (a, b) = if depth > 0.0 {
                        (30.0, 31.0)
                    } else {
                        (29.0, 30.0)
                    };
                    ring_part(Round::Rod, 30.0, 40.0, depth)
                        - depth.signum() * (round_part(b, y, r) - round_part(a, y, r))
                };
                near(on(&plain, -1.0), want(-1.0, 0.5), 1e-6);
                for depth in [1.0, -1.0] {
                    near(on(&pierced, depth), want(depth, 0.6), 1e-6);
                }
            }
        }
    }
}

/// Simpson's rule over `[a, b]` in 400 steps.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400_u32;
    let step = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|k| {
            let weight = match k {
                0 | 400 => 1.0,
                _ if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + step * f64::from(k))
        })
        .sum();
    sum * step / 3.0
}

/// The volume between the circles of radii `r1 < r2` along x, over the part of the disc of radius
/// `r` centred `y` off their axis that lies below `y + r sin(t1)` and above `y + r sin(t0)`: over
/// `s = y + r sin(t)` the integrand is smooth in `t`.
fn disc_part((r1, r2): (f64, f64), y: f64, r: f64, (t0, t1): (f64, f64)) -> f64 {
    integral(t0, t1, |t| {
        let (sin, cos) = t.sin_cos();
        let s = y + r * sin;
        2.0 * r * cos * r * cos * ((r2 * r2 - s * s).sqrt() - (r1 * r1 - s * s).sqrt())
    })
}

/// The volume under the circle of `radius` along x, over the disc of radius `r` centred `y` off its
/// axis.
fn round_part(radius: f64, y: f64, r: f64) -> f64 {
    disc_part((0.0, radius), y, r, (-FRAC_PI_2, FRAC_PI_2))
}

/// `w` x `h` put by `depth` on the plane touching the rod at (30, 0, `z`).
fn put(body: &Brep, face: FaceId, w: f64, h: f64, z: f64, depth: f64) -> Result<Brep, EmbossCause> {
    let r = rect(w, h);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([30.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face,
        at: p(30.0, 0.0, z),
        depth,
    };
    match with_cx(|cx| emboss(body, &e, cx)) {
        Ok(out) => {
            let out = out.body.body().clone();
            let found = with_cx(|cx| check(&out, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{w} x {h} at {z} by {depth}: {found:?}");
            Ok(out)
        }
        Err(FeatureError::Op { cause, .. }) => Err(cause),
        Err(other) => panic!("{other:?}"),
    }
}

/// Raised over an opening a profile would close it with a skin: the wall must be under the whole of
/// it. The opening is off the profile's middle and corners, inside it or across its side.
#[test]
fn a_profile_raised_over_an_opening_does_not_fit() {
    for kind in [Round::Rod, Round::Halves] {
        for (y, width) in [(7.0, 40.0), (0.0, 40.0), (2.5, 5.0), (0.0, 5.0)] {
            let (body, walls) = drilled(kind, y);
            for face in walls {
                assert_eq!(
                    put(&body, face, width, 3.0, 10.0, 1.0).unwrap_err(),
                    EmbossCause::NotFitting { profiles: vec![1] },
                    "{kind:?} {y} {width}"
                );
            }
        }
    }
}

/// Sunk across an opening, whichever way the opening lies to the profile, removes the ring under
/// the profile less the opening, and the opening stays open: across the profile's side, touching
/// that side from inside, and wider than the profile, which it cuts in two.
#[test]
fn a_profile_sunk_across_an_opening_s_rim_removes_what_is_there() {
    let ring = (29.0, 30.0);
    let part = |h: f64| h * strip(29.0, 30.0, 2.5);
    // 0.4 = 0.5 sin(t): the strip 0.8 high leaves the disc there
    let t = 0.6_f64.asin();
    let wide = 0.8 * strip(29.0, 30.0, 0.3) + 2.0 * disc_part(ring, 0.0, 0.5, (t, FRAC_PI_2));
    for (y, h, z, want) in [
        (
            2.5,
            3.0,
            10.0,
            part(3.0) - disc_part(ring, 2.5, 0.5, (-FRAC_PI_2, 0.0)),
        ),
        (
            2.0,
            3.0,
            10.0,
            part(3.0) - disc_part(ring, 2.0, 0.5, (-FRAC_PI_2, FRAC_PI_2)),
        ),
        (0.0, 0.8, 10.8, part(0.8) - wide),
    ] {
        for (kind, from) in [
            (Round::Rod, 20.0),
            (Round::Halves, 20.0),
            (Round::Rod, -40.0),
        ] {
            let (body, walls) = drilled_from(kind, y, 10.8, from);
            for face in walls {
                let out = put(&body, face, 5.0, h, z, -1.0).unwrap();
                near(volume(&body) - volume(&out), want, 1e-6);
                for x in [25.0, 28.5, 29.5] {
                    assert!(open_at(&out, p(x, y, 10.8)), "{kind:?} {y} {x}");
                }
                // on the far side the wall is as it was
                assert!(!open_at(&out, p(-29.5, 1.5, 10.0)));
            }
        }
    }
}

/// A profile wholly in an opening removes nothing, and is named: beside one that does land, too.
#[test]
fn a_profile_sunk_in_an_opening_misses() {
    let (body, walls) = drilled(Round::Rod, 0.0);
    for depth in [1.0, -1.0] {
        assert_eq!(
            put(&body, walls[0], 0.4, 0.4, 10.8, depth).unwrap_err(),
            EmbossCause::NotFitting { profiles: vec![1] }
        );
    }
    let regions = [rect(5.0, 3.0), rect(0.4, 0.4)];
    let e = Emboss {
        regions: &regions,
        plane: frame([30.0, 0.0, 10.8], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: walls[0],
        at: p(30.0, 0.0, 10.8),
        depth: -1.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![2] }
    );
}

/// Where the wall ends is no opening: a sunk profile past a rod's end does not fit, nor one over a
/// notch in that end; short of the notch it does.
#[test]
fn a_sunk_profile_does_not_run_off_the_wall() {
    let missed = EmbossCause::NotFitting { profiles: vec![1] };
    for kind in [Round::Rod, Round::Halves] {
        // the hole's middle is on the rod's end
        let (body, walls) = drilled_from(kind, 0.0, 20.0, 20.0);
        for face in walls {
            assert_eq!(put(&body, face, 5.0, 3.0, 19.0, -1.0).unwrap_err(), missed);
            assert_eq!(put(&body, face, 5.0, 3.0, 18.2, -1.0).unwrap_err(), missed);
            let out = put(&body, face, 5.0, 3.0, 17.9, -1.0).unwrap();
            near(
                volume(&body) - volume(&out),
                3.0 * strip(29.0, 30.0, 2.5),
                1e-6,
            );
        }
    }
}

/// A fit that is not read is no fit: with the work capped, or stopped, a profile raised over an
/// opening is refused by that cause or found not to fit, and never built.
#[test]
fn a_fit_cut_short_is_not_taken_for_one() {
    let (body, walls) = drilled(Round::Rod, 7.0);
    let r = rect(40.0, 3.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: walls[0],
        at: p(30.0, 0.0, 10.0),
        depth: 1.0,
    };
    let run = |settings: &Settings, stop: &Stop| {
        let (d, mut scratch) = (doc(), Scratch::new());
        let mut cx = Cx::new(&d, settings, &mut scratch, stop, &NoTrace);
        cause(emboss(&body, &e, &mut cx))
    };
    let mut short = 0;
    for limit in 0..200 {
        match run(&Settings::new().with_budget(limit), &Stop::new()) {
            EmbossCause::Fit(BodyqError::Exhausted { limit: l }) => {
                assert_eq!(l, limit);
                short += 1;
            }
            EmbossCause::NotFitting { profiles } => assert_eq!(profiles, vec![1]),
            other => panic!("{limit}: {other:?}"),
        }
    }
    assert!((5..200).contains(&short), "{short}");
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&Settings::new(), &stop),
        EmbossCause::Fit(BodyqError::Cancelled)
    );
}

/// The slab with a hole of radius 1 drilled down through its top at (20, 15), and the top.
fn drilled_slab() -> (Brep, FaceId) {
    let drill = cylinder(
        &frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&slab().0, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.0))
        .unwrap()
        .id();
    (body, top)
}

/// The rule of a cylinder's wall on a flat face: a sunk profile removes what is there and leaves
/// the opening open, a raised one needs the face under the whole of it. The sketch looks down on
/// the face, up at it from below, or down at a slant, along which the profile is stretched.
#[test]
fn a_flat_face_s_openings_and_edges_are_read_as_a_wall_s() {
    let (body, top) = drilled_slab();
    let before = volume(&body);
    let missed = EmbossCause::NotFitting { profiles: vec![1] };
    let (sin, cos) = (PI / 6.0).sin_cos();
    // the disc of radius 1 between the lines half a unit either side of its middle
    let strip = 0.75_f64.sqrt() + 2.0 * 0.5_f64.asin();
    let views = [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 1.0),
        ([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], 1.0),
        ([sin, 0.0, cos], [cos, 0.0, -sin], cos),
    ];
    // the profile, its middle's x on the face, the area sunk, whether it can be raised
    let cases = [
        (6.0, 4.0, 20.0, Some(24.0 - PI), false),
        (6.0, 4.0, 23.0, Some(24.0 - FRAC_PI_2), false),
        (6.0, 1.0, 20.0, Some(6.0 - strip), false),
        (6.0, 2.0, 20.0, Some(12.0 - PI), false),
        (0.5, 0.5, 20.0, None, false),
        (6.0, 4.0, 39.0, None, false),
        (6.0, 4.0, 37.0, Some(24.0), true),
        (6.0, 4.0, 10.0, Some(24.0), true),
    ];
    for (z, x, stretch) in views {
        for (w, h, at, area, raised) in cases {
            for depth in [-2.0, 2.0] {
                let r = rect(w * stretch, h);
                let e = Emboss {
                    regions: std::slice::from_ref(&r),
                    plane: frame([at, 15.0, 10.0], z, x),
                    face: top,
                    at: p(5.0, 5.0, 10.0),
                    depth,
                };
                let got = with_cx(|cx| emboss(&body, &e, cx));
                // aslant, the prism leaves the opening's rim and the block's side as it goes down
                if stretch < 1.0 && (matches!(at, 23.0 | 37.0) || h < 3.0) {
                    continue;
                }
                match area {
                    Some(area) if depth < 0.0 || raised => {
                        let out =
                            got.unwrap_or_else(|e| panic!("{w} x {h} at {at} by {depth}: {e:?}"));
                        let out = out.body.body();
                        near(volume(out) - before, depth * area, 1e-6);
                        assert!(
                            with_cx(|cx| check(out, cx, Scope::Full))
                                .unwrap()
                                .is_clean()
                        );
                        for z in [5.0, 8.5, 9.5] {
                            assert!(open_at(out, p(20.0, 15.0, z)));
                        }
                    }
                    _ => assert_eq!(cause(got), missed, "{w} x {h} at {at} by {depth}"),
                }
            }
        }
    }
}

/// A hole of the profile over the opening passes raised and sunk; a sketch standing square to the
/// face lands nowhere on it.
#[test]
fn a_profile_with_a_hole_over_a_flat_face_s_opening_passes_both_ways() {
    let (body, top) = drilled_slab();
    let pierced = Region::new(
        rect(6.0, 4.0).outer().segments().to_vec(),
        vec![void(Point2::new(0.0, 0.0), 1.5)],
        doc().resolution(),
    )
    .unwrap();
    for depth in [-2.0, 2.0] {
        let e = Emboss {
            regions: std::slice::from_ref(&pierced),
            plane: frame([20.0, 15.0, 12.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: top,
            at: p(5.0, 5.0, 10.0),
            depth,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        near(
            volume(out.body.body()) - volume(&body),
            depth * (24.0 - 2.25 * PI),
            1e-6,
        );
        let e = Emboss {
            plane: frame([20.0, 15.0, 12.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            ..e
        };
        assert_eq!(
            cause(with_cx(|cx| emboss(&body, &e, cx))),
            EmbossCause::NotFitting { profiles: vec![1] }
        );
    }
}

/// The straight edges of a wall: a trough of radius 15 cut half a turn round along the top of a
/// block (the pin's `projected_emboss_on_concave_and_convex_cylinders`). A square at its bottom is
/// whole; one laid past the trough's edge, and one laid short of it whose far side lands past it,
/// do not fit. Flush with a rod's end, a rectangle fits; 0.01 past it, it does not.
#[test]
fn a_profile_is_held_to_the_wall_s_straight_edges() {
    let cube = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0; 3].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &frame([20.0, -1.0, 40.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(15.0),
        Length::from_mm(42.0),
        &doc(),
    )
    .unwrap()
    .body;
    let trough = with_cx(|cx| boolean(&cube, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = trough
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let shifted = |x0: f64, x1: f64| {
        let c = [(x0, -3.0), (x1, -3.0), (x1, 3.0), (x0, 3.0)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    let missed = EmbossCause::NotFitting { profiles: vec![1] };
    for depth in [1.0, -1.0] {
        let on = |r: &Region| {
            let e = Emboss {
                regions: std::slice::from_ref(r),
                plane: frame([20.0, 20.0, 45.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: wall,
                at: p(20.0, 20.0, 25.0),
                depth,
            };
            with_cx(|cx| emboss(&trough, &e, cx))
        };
        let out = on(&shifted(-3.0, 3.0)).unwrap();
        near(
            volume(out.body.body()) - volume(&trough),
            2.0 * ring_part(Round::Bore, 15.0, 6.0, depth),
            1e-6,
        );
        assert_eq!(cause(on(&shifted(20.0, 26.0))), missed);
        assert_eq!(cause(on(&shifted(1.0, 23.0))), missed);
    }
    let rod = round(Round::Rod, 10.0);
    let face = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let r = rect(6.0, 4.0);
    let at = |z: f64| {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face,
            at: p(10.0, 0.0, 10.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&rod, &e, cx))
    };
    let out = at(18.0).unwrap();
    near(
        volume(out.body.body()) - volume(&rod),
        4.0 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    assert_eq!(cause(at(18.01)), missed);
}

#[test]
fn profiles_that_miss_the_face_are_named() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([100.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
    // and a rectangle beyond the end of a cylinder's wall
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 19.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
}

#[test]
fn bad_parameters_are_refused_by_cause() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let base = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    for depth in [0.0, f64::NAN, 1e-9, 2e6] {
        assert!(!DEPTH.contains(&depth.abs()) || depth.is_nan());
        let e = Emboss { depth, ..base };
        assert_eq!(
            cause(with_cx(|cx| emboss(&body, &e, cx))),
            EmbossCause::Params
        );
    }
    let none = Emboss {
        regions: &[],
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &none, cx))),
        EmbossCause::Params
    );
    let far = Emboss {
        at: p(f64::NAN, 0.0, 0.0),
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &far, cx))),
        EmbossCause::Frame
    );
    // a wall deeper than its radius
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let deep = Emboss {
        face: m.faces.wall,
        depth: 9.9,
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &deep, cx))),
        EmbossCause::DepthPastRadius
    );
}

#[test]
fn a_pick_is_put_on_its_surface() {
    let (body, top) = slab();
    let q = emboss_anchor(&body, top, p(20.0, 15.0, 10.0004)).unwrap();
    near(q.z, 10.0, 1e-12);
    assert!(matches!(
        emboss_anchor(&body, top, p(20.0, 15.0, 11.0)),
        Err(FeatureError::Op {
            cause: EmbossCause::Pick,
            ..
        })
    ));
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let q = emboss_anchor(&m.body, m.faces.wall, p(10.02, 0.0, 5.0)).unwrap();
    near(q.x, 10.0, 1e-12);
    assert!(emboss_anchor(&m.body, m.faces.wall, p(0.0, 0.0, 5.0)).is_err());
}
