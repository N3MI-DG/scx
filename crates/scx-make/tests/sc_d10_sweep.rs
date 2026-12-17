// Written for solidcorex. Apache-2.0.
//! solidcore swept-volume tests of batch D10 (row PF5057), restated over `sweep_solid` and
//! `sweep_solid_pieces` and judged by brep-bench's closed forms (`cases/swept/`, the values the
//! pin's `solidcore-ops/tests/swept_volume.rs` asserts to 1e-6):
//!
//! - `a_short_bar_screwed_through_a_rod`: a bar short enough that its corners, not only its
//!   edges, carry the groove's walls.
//! - `a_square_thread_with_a_run_out`: the square thread's screw, then the bar slid straight
//!   out of its groove; the pieces' union cut from the rod.
//! - `a_flat_end_mill_slotting_round_a_corner`: the pin carries the mill along a line, a quarter
//!   arc and a line as curves (`swept_volume_along_curve`, not in scx: PF4857); a body of
//!   revolution about a line along the arc's axis carried round the arc is its turn about the
//!   arc's centre (the two differ by a turn about its own line), so here the arc is a
//!   [`Motion::Turn`] piece.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Motion, block, cylinder, sweep_solid, sweep_solid_pieces};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The box from corner `at`, sized `size` (the pin's `make_box`).
fn boxed(at: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(p(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    block(
        &f,
        [mm(size[0]), mm(size[1]), mm(size[2])],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The cylinder of radius `r`, height `h`, standing on `at` along z (the pin's `make_cylinder`).
fn upright(at: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(p(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The bench's rod: radius 5, z 0 to 20.
fn rod() -> Brep {
    upright([0.0; 3], 5.0, 20.0)
}

fn moved(body: &Brep, by: &Affine) -> Brep {
    let doc = doc();
    let mut d = body.edit();
    d.transform(by, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// The pin's `placed_screw`: `body` turned `from` degrees about z and raised by the pitch's
/// share of that turn, and the screw about z from there to `to` degrees, `pitch` a turn.
fn placed_screw(body: &Brep, from: f64, to: f64, pitch: f64) -> (Brep, Motion) {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, from.to_radians()).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, pitch * from / 360.0));
    let placed = moved(&moved(body, &turn), &rise);
    let screw = Motion::Screw {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        angle: (to - from).to_radians(),
        pitch,
    };
    (placed, screw)
}

fn cut(stock: &Brep, tool: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(stock, tool, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `body` is a sound solid with the closed form's volume and area, to 1e-6 of them (the pin's
/// `matches`).
fn matches(case: &str, body: &Brep, want_volume: f64, want_area: f64) {
    let d = doc();
    let report =
        scx_check::check(body, &mut PlainCx::new().cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{case}: {:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid, "{case}");
    let (v, a) = (volume(body), area(body));
    assert!(
        (v - want_volume).abs() <= 1e-6 * want_volume,
        "{case}: volume {v}, closed form {want_volume}"
    );
    assert!(
        (a - want_area).abs() <= 1e-6 * want_area,
        "{case}: area {a}, closed form {want_area}"
    );
}

/// The pin's `a_short_bar_screwed_through_a_rod` (brep-bench
/// `swept/short-bar-screwed-through-rod`): the bar x 4 to 12, y -1.5 to 1.5, z -1 to 1 screwed
/// about z from -90 to 1350 degrees at pitch 6, cut from the rod. The bar is short enough
/// (3 across) that its corners, not only its edges, carry the groove's walls. The bench's
/// closed form (the pin asserts it to 1e-6, by `swept_volume` and by `screw_cut`): volume
/// 1326.8635603592684, area 882.290972524117.
#[test]
fn a_short_bar_screwed_through_a_rod_leaves_the_benchs_thread() {
    let bar = boxed([4.0, -1.5, -1.0], [8.0, 3.0, 2.0]);
    let (placed, screw) = placed_screw(&bar, -90.0, 1350.0, 6.0);
    let swept = with_cx(|cx| sweep_solid(&placed, &screw, cx)).unwrap();
    matches(
        "short bar screwed through a rod",
        &cut(&rod(), &swept.body),
        1_326.863_560_359_268_4,
        882.290_972_524_117,
    );
}

/// The pin's `a_square_thread_with_a_run_out` (brep-bench `swept/square-thread-with-a-run-out`):
/// the bar x 4 to 12, y -8 to 8, z -1 to 1 screwed from -90 to 900 degrees at pitch 6, which
/// leaves it turned 900 degrees and raised 15, then slid straight out of its groove along -x
/// by 3. The two pieces' union cut from the rod has the bench's volume 1364.02421385 and area
/// 822.6335769893.
#[test]
fn a_square_thread_with_a_run_out_leaves_the_benchs_thread() {
    let bar = boxed([4.0, -8.0, -1.0], [8.0, 16.0, 2.0]);
    let (placed, screw) = placed_screw(&bar, -90.0, 900.0, 6.0);
    let path = [screw, Motion::Translate(Vec3::new(-3.0, 0.0, 0.0))];
    let tool = with_cx(|cx| sweep_solid_pieces(&placed, &path, cx)).unwrap();
    matches(
        "square thread with a run-out",
        &cut(&rod(), &tool.body),
        1_364.024_213_85,
        822.633_576_989_3,
    );
}

/// The pin's `a_flat_end_mill_slotting_round_a_corner`: a flat end mill of radius 2 (z -1.5 to
/// 5) run 10 along x, a quarter turn of radius 8 about `(10, 8)` and 10 along y, in the top
/// face of the plate x, y -15 to 30, z -5 to 0. The slot is the path's 2D canal `2 r L + pi r^2`
/// carried 1.5 down (`L = 20 + 8 pi/2`): the plate loses that times 1.5, and its area gains the
/// slot's walls, 1.5 times the canal's outline `2 L + 2 pi r` (the floor replaces the opening).
#[test]
fn a_flat_end_mill_slotting_round_a_corner_takes_the_slots_closed_form() {
    let (r, depth) = (2.0, 1.5);
    let length = 20.0 + 8.0 * FRAC_PI_2;
    let mill = upright([0.0, 0.0, -1.5], r, 6.5);
    let path = [
        Motion::Translate(Vec3::new(10.0, 0.0, 0.0)),
        Motion::Turn {
            origin: p(10.0, 8.0, 0.0),
            axis: Vec3::Z,
            angle: FRAC_PI_2,
        },
        Motion::Translate(Vec3::new(0.0, 10.0, 0.0)),
    ];
    let swept = with_cx(|cx| sweep_solid_pieces(&mill, &path, cx)).unwrap();
    let plate = boxed([-15.0, -15.0, -5.0], [45.0, 45.0, 5.0]);
    matches(
        "flat end mill round a corner",
        &cut(&plate, &swept.body),
        45.0 * 45.0 * 5.0 - depth * (2.0 * r * length + PI * r * r),
        2.0 * 45.0 * 45.0 + 4.0 * 45.0 * 5.0 + depth * (2.0 * length + 2.0 * PI * r),
    );
}
