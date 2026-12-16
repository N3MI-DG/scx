// Written for solidcorex. Apache-2.0.
//! A band cut by a sleeve whose pocket wall pinches to under the resolution at the rim
//! (PF4608, SolidCraft's debossed pocket whose chamfer meets the rim).
//!
//! The sleeve is a cylinder of radius 22 less a pocket: a round wall (radius 0.5 about a line
//! along `y`) above a floor (a cylinder of radius 10 about a line along `x`), built at a
//! resolution of 1e-8 and read into the default document, as a saved design is. The floor
//! rises to `delta` under the sleeve's cylinder at the wall's top, so the wall pinches there:
//! its edge on the floor, a NURBS curve, touches the sleeve's cylinder within `delta` of its
//! edge on that cylinder, the rim, with no vertex at the pinch. The band, the tube between
//! radii 21 and 22 over `4 <= z <= 10`, holds the pocket, its outer wall on the sleeve's; the
//! rim lies on it. The band less the sleeve is the pocket, one solid.
//!
//! The pin classifies the floor edge's touch on the band against the sleeve's own edges and
//! finds the rim (`IIREdgeBrep`). scx refused the touch inside the rim's kept piece as no lone
//! point (`NonManifold`); with the touch cut into the rim (PF4608) the wall's loop no longer
//! winds once (`Winds`), refused at the rim as a NURBS imprint. SolidCraft's own case builds;
//! this one is the follow-up (PF4701).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

const R: f64 = 22.0;
/// The pocket's round wall: radius `HOLE` about the line `x = 0, z = MID` along `y`.
const HOLE: f64 = 0.5;
const MID: f64 = 8.0;
/// The floor: a cylinder of radius `FLOOR` about a line along `x`, rising `SLOPE` in `y` per unit
/// of `z` where it meets the wall's top, `z = MID + HOLE`.
const FLOOR: f64 = 10.0;
const SLOPE: f64 = 0.4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn zcyl(r: f64, z: [f64; 2], doc: &Document) -> Brep {
    let f = frame([0.0, 0.0, z[0]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(&f, mm(r), mm(z[1] - z[0]), doc).unwrap().body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    run_in(Document::default(), a, b, op)
}

fn run_in(doc: Document, a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    scx_check::contract(&done.body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    Ok(done)
}

/// The floor's axis, `(y, z)`, for the pinch `delta`: its top at the wall's top is
/// `R - delta`, rising `SLOPE` there.
fn floor_axis(delta: f64) -> (f64, f64) {
    // At the wall's top the floor's normal is (0, 1, -SLOPE): the axis lies along it, FLOOR away.
    let n = SLOPE.hypot(1.0);
    (R - delta - FLOOR / n, MID + HOLE + FLOOR * SLOPE / n)
}

/// The floor's height at `z`.
fn floor_at(delta: f64, z: f64) -> f64 {
    let (yc, zc) = floor_axis(delta);
    yc + (FLOOR * FLOOR - (z - zc) * (z - zc)).sqrt()
}

/// The sleeve less the round pocket whose wall pinches to `delta` at its top. The seams of the
/// wall and the floor lie away from the pinch, so no vertex is there.
fn sleeve(delta: f64) -> Brep {
    let doc = Document::with_resolution(Resolution::new(mm(1e-8)).unwrap());
    let (yc, zc) = floor_axis(delta);
    let f = frame([-5.0, yc, zc], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    let floor = cylinder(&f, mm(FLOOR), mm(10.0), &doc).unwrap().body;
    let f = frame([0.0, 15.0, MID], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let wall = cylinder(&f, mm(HOLE), mm(15.0), &doc).unwrap().body;
    let tool = run_in(doc, &wall, &floor, BooleanOp::Subtract)
        .unwrap()
        .body;
    let fine = run_in(doc, &zcyl(R, [0.0, 20.0], &doc), &tool, BooleanOp::Subtract)
        .unwrap()
        .body;
    // Read into the default document, as a design saved and opened again: the pinch, under
    // the default resolution, is then the operand's own.
    let bytes = scx_record::encode(&fine).unwrap();
    scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn band() -> Brep {
    let doc = Document::default();
    run(
        &zcyl(R, [4.0, 10.0], &doc),
        &zcyl(21.0, [3.0, 11.0], &doc),
        BooleanOp::Subtract,
    )
    .unwrap()
    .body
}

/// `int_{-a}^{a} sqrt(r^2 - x^2) dx`.
fn segment(r: f64, a: f64) -> f64 {
    a * (r * r - a * a).sqrt() + r * r * (a / r).asin()
}

/// The pocket's volume: over the wall's disc, from the floor up to the sleeve's wall. Across
/// `x` in closed form; along `z = MID + HOLE sin(phi)` by Simpson's rule (smooth in `phi`).
fn pocket(delta: f64) -> f64 {
    let at = |phi: f64| {
        let (s, c) = phi.sin_cos();
        let z = MID + HOLE * s;
        let a = HOLE * c;
        (segment(R, a) - 2.0 * a * floor_at(delta, z)) * HOLE * c
    };
    let n = 4000_u32;
    let (lo, hi) = (-core::f64::consts::FRAC_PI_2, core::f64::consts::FRAC_PI_2);
    let h = (hi - lo) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * at(lo + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
#[ignore = "PF4701: the pinched wall face's loop does not wind once the rim is cut at the touch"]
fn a_pocket_wall_pinched_at_the_rim_cuts_out_of_the_band_as_one_solid() {
    let band = band();
    for delta in [6.5e-7, 2e-6] {
        let what = format!("delta {delta}");
        let done = run(&band, &sleeve(delta), BooleanOp::Subtract)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let body = &done.body;
        let solid: Vec<_> = body.regions().filter(|r| r.is_solid()).collect();
        assert_eq!(solid.len(), 1, "{what}");
        assert_eq!(solid[0].shells().count(), 1, "{what}");
        let (got, want) = (volume(body), pocket(delta));
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{what}: volume {got} against {want}"
        );
    }
}
