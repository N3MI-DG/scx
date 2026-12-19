// Written for solidcorex. Apache-2.0.
//! The pin's `form_clearance/tests.rs` (#32523) whose bodies are made by booleans or are sheets,
//! through the public clearance and raise: `scx-forms-clearance` is an earlier layer than
//! `scx-boolean` and `scx-make`, so these live with a feature crate that has both. The rest are
//! in the crate's own `clearance_tests.rs` and `raise_tests.rs`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_forms_clearance::clearance::{Answer, Clearance, MAX_LOOKS, Want, Why, clearance};
use scx_forms_clearance::error::ClearanceError;
use scx_forms_clearance::raise::raise;
use scx_forms_model::cage::{Primitive, build};
use scx_forms_model::cells::Cell;
use scx_forms_model::{Cage, Crease};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{block, cylinder, sphere};

const T: f64 = 0.005;

fn want(offset: f64) -> Want {
    Want {
        offset,
        tolerance: T,
    }
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` with the world's axes.
fn at(o: Vec3) -> Frame {
    Frame::new(Point3::ORIGIN + o, Vec3::Z, Vec3::X).unwrap()
}

/// A cage and the bound on its coordinates' rounding (the pin's `ControlCage`).
#[derive(Clone)]
struct Form {
    cage: Cage,
    error: f64,
}

impl Form {
    fn of(points: Vec<Point3>, faces: Vec<Vec<usize>>) -> Self {
        Self {
            cage: Cage::new(points, faces),
            error: 0.0,
        }
    }

    fn points(&mut self) -> &mut Vec<Point3> {
        &mut self.cage.points
    }

    fn map(mut self, f: impl Fn(Point3) -> Point3) -> Self {
        for q in self.points() {
            *q = f(*q);
        }
        self
    }
}

/// A flat square panel of `spans` x `spans` faces at height `z`, `size` across.
fn panel(size: f64, spans: usize, z: f64) -> Form {
    let made = build(Primitive::Plane, [size; 3], [spans; 3], [0.0; 2], &[]).unwrap();
    Form::of(made.points, made.faces).map(|q| p(q.x, q.y, z))
}

fn ball(size: f64, spans: usize) -> Form {
    let made = build(Primitive::Quadball, [size; 3], [spans; 3], [0.0; 2], &[]).unwrap();
    Form::of(made.points, made.faces)
}

fn on(body: &Brep, form: &Form, faces: &[usize], offset: f64, looks: &mut usize) -> Clearance {
    let stop = Stop::new();
    clearance(
        body,
        (&form.cage, form.error),
        faces,
        want(offset),
        looks,
        &stop,
    )
    .unwrap()
}

fn ask(body: &Brep, form: &Form, offset: f64) -> Clearance {
    let faces: Vec<usize> = (0..form.cage.faces.len()).collect();
    on(body, form, &faces, offset, &mut { MAX_LOOKS })
}

fn doc() -> Document {
    Document::default()
}

/// A block from `corner` along `frame`'s axes (the world's for [`at`]).
fn cuboid(frame: &Frame, size: [f64; 3]) -> Brep {
    block(frame, size.map(mm), &doc()).unwrap().body
}

fn rod(base: Vec3, radius: f64, height: f64) -> Brep {
    cylinder(&at(base), mm(radius), mm(height), &doc())
        .unwrap()
        .body
}

fn combined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// A sheet of one region in `frame`'s x, y plane.
fn sheet(frame: &Frame, outer: Vec<Segment>) -> Brep {
    let d = doc();
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_make::sheet(&[region], frame, &mut cx).unwrap().body
}

/// The square sheet `[x, x + w] x [y, y + h]` in z = 0 (the pin's `create_plane`).
fn square(x: f64, y: f64, w: f64, h: f64) -> Brep {
    let c = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)].map(|(a, b)| Point2::new(a, b));
    let sides = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    sheet(&Frame::WORLD, sides)
}

/// A 300 mm plate whose top is z = 0.
/// A turn about Y: `x` to `(c, 0, -s)` and `z` to `(s, 0, c)`.
fn about_y(angle: f64, q: Vec3) -> Vec3 {
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    v(c * q.x + s * q.z, q.y, -s * q.x + c * q.z)
}

/// A frame at `o` turned with [`about_y`].
fn turned_frame(angle: f64, o: Vec3) -> Frame {
    Frame::new(
        Point3::ORIGIN + about_y(angle, o),
        about_y(angle, Vec3::Z),
        about_y(angle, Vec3::X),
    )
    .unwrap()
}

fn plate() -> Brep {
    cuboid(&at(v(-150.0, -150.0, -20.0)), [300.0, 300.0, 20.0])
}

#[test]
fn a_pin_through_a_panel_is_found_however_thin() {
    for radius in [2.0, 0.2, 0.02] {
        let pin = rod(v(31.7, 47.3, -5.0), radius, 14.0);
        let b = combined(&plate(), &pin, BooleanOp::Union);
        let found = ask(&b, &panel(200.0, 4, 1.0), 1.0);
        assert_eq!(found.answer, Answer::Broken, "radius {radius}");
        assert!(found.cells < 4_000, "radius {radius}: {found:?}");
        // over the pin's top (z = 9) by the offset it is kept
        let found = ask(&b, &panel(200.0, 4, 10.0), 1.0);
        assert_eq!(found.answer, Answer::Kept, "radius {radius}: {found:?}");
    }
}

#[test]
fn a_ridge_through_a_panel_is_found_however_narrow() {
    for width in [0.2, 0.02] {
        let ridge = cuboid(&at(v(31.7, -20.0, -5.0)), [width, 30.0, 10.0]);
        let b = combined(&plate(), &ridge, BooleanOp::Union);
        let found = ask(&b, &panel(200.0, 4, 1.0), 1.0);
        assert_eq!(found.answer, Answer::Broken, "width {width}");
        let found = ask(&b, &panel(200.0, 4, 6.0), 1.0);
        assert_eq!(found.answer, Answer::Kept, "width {width}: {found:?}");
    }
}

/// A plate and, 40 mm over it, a ball of radius 20 about (0, 0, 60). A panel half a millimetre
/// over the ball's top is asked for 1 mm: broken, 0.5 mm measured; half way between plate and
/// ball, 20 mm from either, kept. (The pin's second half, the ball's face losing its loop, is
/// not built here: scx makes no face without a boundary to walk; `Target::new` answers `None`
/// for one, `walked`.)
#[test]
fn a_ball_over_a_plate_is_judged_by_its_one_face() {
    let ball = sphere(&at(v(0.0, 0.0, 60.0)), mm(20.0), &doc())
        .unwrap()
        .body;
    let b = combined(&plate(), &ball, BooleanOp::Union);
    let over = |z: f64| panel(6.0, 4, z);
    let all: Vec<usize> = (0..16).collect();
    let near = on(&b, &over(80.5), &all, 1.0, &mut 3000);
    assert_eq!(near.answer, Answer::Broken, "{near:?}");
    // (a place x and y beside the top is farther by (x^2 + y^2) / 41: 0.001 at 0.2 mm)
    assert!((near.least.unwrap().0 - 0.5).abs() < 1e-3, "{near:?}");
    let between = on(&b, &over(20.0), &all, 1.0, &mut 3000);
    assert_eq!(between.answer, Answer::Kept, "{between:?}");
}

#[test]
#[ignore = "PF5753 split asked: the slant cut leaves the rod's wall an angle-wave trim, which the target cannot clip (trim_segments None), so the wall's pieces stay whole and reach past the edge: unproven (WorkLimit), never a wrong answer"]
fn a_form_leaning_over_a_round_edge_is_kept_at_its_offset() {
    // A rod of radius 10 cut off square and at a slant: round the edge the trim curves of both
    // faces bend, and the rod's face has weights other than 1. The rod is convex, so a flat panel
    // square to the sum of both faces' normals at a point of the edge is nearest there.
    for tilt in [0.0, 0.5] {
        let r = rod(v(0.0, 0.0, -20.0), 10.0, 40.0);
        let off = cuboid(
            &turned_frame(tilt, v(-50.0, -50.0, 5.0)),
            [100.0, 100.0, 100.0],
        );
        let cut = about_y(tilt, Vec3::Z);
        let b = combined(&r, &off, BooleanOp::Subtract);
        for angle in [0.2, 1.0, 1.9, 3.4, 5.5] {
            let out = v(fmath::cos(angle), fmath::sin(angle), 0.0);
            let edge = out * 10.0 + Vec3::Z * ((5.0 - 10.0 * out.dot(cut)) / cut.z);
            let normal = *(out + cut).normalized().unwrap();
            let along = *normal.cross(Vec3::X).normalized().unwrap();
            let up = normal.cross(along);
            for (distance, answer) in [(2.0, Answer::Kept), (1.99, Answer::Broken)] {
                let cage = panel(20.0, 4, 0.0)
                    .map(|q| Point3::ORIGIN + edge + normal * distance + along * q.x + up * q.y);
                let found = ask(&b, &cage, 2.0);
                assert_eq!(found.answer, answer, "{tilt} {angle}: {found:?}");
                let least = found.least.unwrap().0;
                assert!((least - distance).abs() < 1e-3, "{tilt} {angle}: {found:?}");
                assert!(found.cells < 1_000, "{tilt} {angle}: {found:?}");
            }
        }
    }
}

#[test]
fn the_rim_of_a_single_round_sheet_is_seen() {
    // A disc of radius 25 in z = 0, one face and nothing else at its rim. A panel standing beside
    // it crosses its plane; the middles of the panel's own faces are 7.5 mm and more off it. By
    // hand the panel's surface is x - 25 from the rim where it passes y = z = 0.
    let disc = Segment::circle(Point2::new(0.0, 0.0), 25.0, Sense::Forward);
    let b = sheet(&Frame::WORLD, vec![disc]);
    assert_eq!(b.faces().len(), 1);
    // At 1.4 the pieces at the place are crossed by an arc that begins and ends beyond them.
    for (x, angle, answer) in [
        (26.0, 0.0, Answer::Kept),
        (26.0, 1.4, Answer::Kept),
        (25.98, 0.0, Answer::Broken),
        (25.3, 0.0, Answer::Broken),
    ] {
        let out = v(fmath::cos(angle), fmath::sin(angle), 0.0);
        let cage = panel(60.0, 4, 0.0)
            .map(|q| Point3::ORIGIN + out * x + Vec3::Z.cross(out) * q.x + Vec3::Z * q.y);
        let found = ask(&b, &cage, 1.0);
        assert_eq!(found.answer, answer, "{x} {angle}: {found:?}");
        assert!(found.cells < 1_000, "{x} {angle}: {found:?}");
    }
    // lying over the rim, 1 mm up and 0.9 mm up
    for (z, answer) in [(1.0, Answer::Kept), (0.9, Answer::Broken)] {
        let cage = panel(10.0, 4, z).map(|q| p(q.x + 24.0, q.y, q.z));
        let found = ask(&b, &cage, 1.0);
        assert_eq!(found.answer, answer, "z {z}: {found:?}");
    }
}

#[test]
fn the_corner_of_a_trimmed_face_is_seen_to_a_hair() {
    // A square sheet with a corner at (10, 10, 0), and a flat panel square to (1, 1, 1) off it. By
    // hand the corner is the sheet's nearest point and the panel's distance is `d`.
    let b = square(-10.0, -10.0, 20.0, 20.0);
    let out = *v(1.0, 1.0, 1.0).normalized().unwrap();
    let along = *v(1.0, -1.0, 0.0).normalized().unwrap();
    for (d, answer) in [
        (1.0, Answer::Kept),
        (0.9955, Answer::Kept),
        (0.9951, Answer::Kept),
        (0.9949, Answer::Broken),
    ] {
        let cage = panel(6.0, 3, 0.0).map(|q| {
            p(10.0, 10.0, 0.0) + out * d + along * (q.x + 0.3) + out.cross(along) * (q.y + 0.2)
        });
        let found = ask(&b, &cage, 1.0);
        assert_eq!(found.answer, answer, "{d}: {found:?}");
        assert!(found.cells < 1_000, "{d}: {found:?}");
    }
}

#[test]
fn the_edge_of_a_hole_is_seen_and_its_middle_is_not() {
    // A plate with a hole of radius 20: a small panel lying in the hole, level with the plate,
    // is clear of it by the distance to the hole's edge; one that reaches over the edge is not.
    let drill = rod(v(0.0, 0.0, -30.0), 20.0, 60.0);
    let b = combined(&plate(), &drill, BooleanOp::Subtract);
    // a 4 x 4 panel 20 mm across: its limit surface's corner is at most 10 sqrt 2 = 14.14 out
    let found = ask(&b, &panel(20.0, 4, -10.0), 5.0);
    assert_eq!(found.answer, Answer::Kept, "{found:?}");
    let found = ask(&b, &panel(20.0, 4, -10.0), 7.5);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
    let found = ask(&b, &panel(60.0, 4, 0.0), 1.0);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
    // wholly in the plate's material beside the hole: far from every face, on the wrong side
    let inside = panel(20.0, 2, -10.0).map(|q| p(q.x + 80.0, q.y, q.z));
    let found = ask(&b, &inside, 5.0);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
    assert!((found.least.unwrap().0 + 10.0).abs() < 1e-6);
}

#[test]
fn a_sheet_keeps_a_distance_and_has_no_side() {
    let b = square(-50.0, -50.0, 100.0, 100.0);
    for (z, offset, answer) in [
        (1.0, 1.0, Answer::Kept),
        (-1.0, 1.0, Answer::Kept),
        (0.9, 1.0, Answer::Broken),
        (0.0, 0.0, Answer::Unproven(Why::Sheet)),
    ] {
        let found = ask(&b, &panel(60.0, 4, z), offset);
        assert_eq!(found.answer, answer, "z {z}: {found:?}");
    }
}

/// The surface's smallest distance from a body by the body's own formula, on the limits of the
/// middles of every cell down to `halvings` halvings of each face.
fn densest(form: &Form, halvings: usize, distance: impl Fn(Point3) -> f64) -> f64 {
    let inc = form.cage.incidence().unwrap();
    let mut cells: Vec<Cell> = (0..form.cage.faces.len())
        .map(|f| Cell::of_face(&form.cage, form.error, &inc, f).unwrap())
        .collect();
    let mut least = f64::INFINITY;
    for _ in 0..halvings {
        for cell in &cells {
            least = least.min(distance(cell.centre().unwrap()));
        }
        cells = cells
            .iter()
            .flat_map(|c| c.split(1e-9).unwrap())
            .map(|(_, c)| c)
            .collect();
    }
    least
}

/// A cylinder of radius 10 and height 24 about Z with a hole of radius 4 about X through it.
fn crossed() -> Brep {
    let r = rod(v(0.0, 0.0, -12.0), 10.0, 24.0);
    let along = Frame::new(p(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let drill = cylinder(&along, mm(4.0), mm(40.0), &doc()).unwrap().body;
    combined(&r, &drill, BooleanOp::Subtract)
}

/// The signed distance from that body: the nearest of its faces' own nearest points that are on
/// it and of the two curves the hole leaves, each searched finely; inside by its definition.
fn crossed_distance(q: Point3) -> f64 {
    let q = q - Point3::ORIGIN;
    let on = |q: Vec3, slack: f64| {
        fmath::hypot(q.x, q.y) <= 10.0 + slack
            && q.z.abs() <= 12.0 + slack
            && fmath::hypot(q.y, q.z) >= 4.0 - slack
    };
    let mut feet = Vec::new();
    let across = fmath::hypot(q.x, q.y).max(1e-300);
    let z = q.z.clamp(-12.0, 12.0);
    feet.push(v(10.0 * q.x / across, 10.0 * q.y / across, z));
    let shrink = (10.0 / across).min(1.0);
    feet.push(v(q.x * shrink, q.y * shrink, 12.0));
    feet.push(v(q.x * shrink, q.y * shrink, -12.0));
    let from_x = fmath::hypot(q.y, q.z).max(1e-300);
    let (y, z) = (4.0 * q.y / from_x, 4.0 * q.z / from_x);
    let end = (100.0 - y * y).sqrt();
    feet.push(v(q.x.max(-end).min(end), y, z));
    feet.retain(|&f| on(f, 1e-9));
    for side in [-1.0, 1.0] {
        let rim = |a: f64| {
            let y = 4.0 * fmath::cos(a);
            v(side * (100.0 - y * y).sqrt(), y, 4.0 * fmath::sin(a))
        };
        let step = std::f64::consts::TAU / 64.0;
        let start = (0..64)
            .map(|i| step * f64::from(i))
            .min_by(|&a, &b| (q - rim(a)).length().total_cmp(&(q - rim(b)).length()))
            .unwrap();
        let (mut low, mut high) = (start - step, start + step);
        for _ in 0..60 {
            let (a, b) = (low + 0.4 * (high - low), low + 0.6 * (high - low));
            if (q - rim(a)).length() < (q - rim(b)).length() {
                high = b;
            } else {
                low = a;
            }
        }
        feet.push(rim(0.5 * (low + high)));
    }
    let distance = feet
        .into_iter()
        .map(|f| (q - f).length())
        .fold(f64::INFINITY, f64::min);
    if on(q, 0.0) { -distance } else { distance }
}

/// Trims on curved faces: the rod's side is cut by the hole's rim, the hole's wall by the rod.
#[test]
#[ignore = "PF5753 split asked: the cylinders meet in on-chart trims, which have no certified rational form, so the target cannot clip them and the pieces stay whole: unproven (WorkLimit), never a wrong answer (the hole wall's 1.5-turn box is gone, PF5826)"]
fn round_a_drilled_rod_whatever_is_kept_holds() {
    let b = crossed();
    assert_eq!(b.faces().len(), 4);
    for (spans, stretch) in [(2, 1.0), (3, 1.2), (4, 0.95)] {
        // (the rod's edge is 15.6 mm from its middle; a 44 mm ball's surface stays outside it)
        let mut cage = ball(44.0, spans);
        for (i, q) in cage.points().iter_mut().enumerate() {
            let s = 1.0 + 0.01 * ((i * 5 % 7) as f64 - 3.0);
            *q = p(q.x * s, q.y * stretch * s, q.z * s);
        }
        // and a Form through the hole: thin, along X
        let pin = cage.clone().map(|q| p(q.x * 1.5, q.y * 0.12, q.z * 0.12));
        for form in [cage, pin] {
            let least = densest(&form, 9 - spans / 2, crossed_distance);
            assert!(least > 0.3, "{least}");
            let more = ask(&b, &form, least + T + 1e-4);
            assert_eq!(more.answer, Answer::Broken, "{least} {more:?}");
            let less = ask(&b, &form, least + T - 0.02);
            assert_eq!(less.answer, Answer::Kept, "{least} {less:?}");
        }
    }
    // a Form in the wall of the hole, level with nothing: through material and air
    let through = ball(6.0, 2).map(|q| p(q.x, q.y, q.z + 5.0));
    let found = ask(&b, &through, 0.1);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
}

/// PF5826: the hole wall's uv box is 1.5 turns (its on-chart trims' enclosure); the target
/// takes one turn of it with the trims moved a period either side, so a Form through the wall
/// is proved to break it.
#[test]
fn a_form_through_a_drilled_hole_s_wall_is_broken() {
    let b = crossed();
    let through = ball(6.0, 2).map(|q| p(q.x, q.y, q.z + 5.0));
    let found = ask(&b, &through, 0.1);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
}

#[test]
fn a_request_is_refused_before_anything_is_left_unproved() {
    // At no offset a sheet has no side to keep to: not proved, whatever the surface. A face the
    // cage does not have and an offset that is none are refused all the same.
    let b = square(-50.0, -50.0, 100.0, 100.0);
    let cage = panel(60.0, 4, 0.0);
    let looks = &mut { MAX_LOOKS };
    let go = Stop::new();
    let none = Want {
        offset: f64::NAN,
        ..want(0.0)
    };
    let of = |c: &Form| (c.cage.clone(), c.error);
    let run = |c: &Form, faces: &[usize], w: Want, looks: &mut usize| {
        let (cage, error) = of(c);
        clearance(&b, (&cage, error), faces, w, looks, &go)
    };
    let found = run(&cage, &[0], want(0.0), looks).unwrap();
    assert_eq!(found.answer, Answer::Unproven(Why::Sheet));
    assert!(run(&cage, &[999], want(0.0), looks).is_err());
    assert!(run(&cage, &[0], none, looks).is_err());
    // So is a crease whose sharpness is none or over 10 (the pin looked at it only after the
    // answers that leave the request unproved, so on this sheet it was never refused).
    for sharpness in [f64::NAN, 11.0, -1.0] {
        let mut creased = cage.clone();
        creased.cage.creases = vec![Crease {
            edge: [0, 1],
            sharpness,
        }];
        let found = run(&creased, &[0], want(0.0), looks);
        assert!(
            matches!(found, Err(ClearanceError::Cage(_))),
            "edge {sharpness}"
        );
        let mut creased = cage.clone();
        creased.cage.corners = vec![scx_forms_model::Corner {
            vertex: 0,
            sharpness,
        }];
        let found = run(&creased, &[0], want(0.0), looks);
        assert!(
            matches!(found, Err(ClearanceError::Cage(_))),
            "vertex {sharpness}"
        );
    }
    // A sharpness of 10, the most there is, is no reason to refuse.
    let mut creased = cage.clone();
    creased.cage.creases = vec![Crease {
        edge: [0, 1],
        sharpness: 10.0,
    }];
    let found = run(&creased, &[0], want(0.0), looks).unwrap();
    assert_eq!(found.answer, Answer::Unproven(Why::Sheet));
}

/// The second half of the pin's `raises_of_what_is_not_there_are_refused`: a face the cage does
/// not have is refused also where there is nothing to raise for another reason (at no offset a
/// sheet has no side, and the answer is "no raises").
#[test]
fn raises_over_a_sheet_at_no_offset_are_none_and_a_missing_face_is_refused() {
    let b = square(-50.0, -50.0, 100.0, 100.0);
    let made = build(Primitive::Plane, [40.0; 3], [2; 3], [0.0; 2], &[]).unwrap();
    let panel = Cage::new(made.points, made.faces);
    let none = want(0.0);
    let raises = [vec![(0, Vec3::Z)]];
    let looks = &mut { MAX_LOOKS };
    let stop = Stop::new();
    let found = raise(&b, (&panel, 0.0), &[0], none, (&raises, 1.0), looks, &stop).unwrap();
    assert!(!found.enough && found.raises == [0.0], "{found:?}");
    let missing = raise(&b, (&panel, 0.0), &[99], none, (&raises, 1.0), looks, &stop);
    assert!(missing.is_err());
}
