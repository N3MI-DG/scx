// Written for solidcorex. Apache-2.0.
//! PF6263/PF6264: two pieces of one sphere either side of its parametric pole. A ball
//! (radius 10) less the strip `|x| < d` is two caps, `x >= d` and `x <= -d`, each bounded by
//! its own circle; in the frame (Z, X) the ball's pole (0, 0, -10) lies in the strip, `d` from
//! each circle, and in (Y, Z) at (0, -10, 0) by the strip's end. The caps' faces are one
//! sphere, and their boxes' corners close in about the poles: the closed forms read the
//! pair undecided there and left it to the general method, which cannot trace a sphere
//! against itself. The union of the two caps was refused at `d` 1e-3 and did not finish at
//! 1e-4 (a hang); the check left the strip's two caps undecided (`SsiRefused` at the pole).
//! The closed forms now read such a pair piece by piece of latitude (`scx_ssi` coaxial
//! `polar`): no shared piece with width, only touches of the boxes about the poles.
//!
//! Truth: two caps of height `h = r - d`, each `pi h^2 (3r - h) / 3`, apart by `2d`.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // the closed form; the tested paths use fmath
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 10.0;

/// The work allowed each Boolean: about a hundred times what the unions and cuts use, so a
/// pair that cannot settle refuses instead of running on (the union at `d` 1e-3 ran its 5e6
/// units out on main).
const UNITS: u64 = 2_000_000;

/// The frames: (Z, X) puts the pole in the strip, (Y, Z) by its end.
const FRAMES: [(&str, Vec3, Vec3, Point3); 2] = [
    ("ZX", Vec3::Z, Vec3::X, Point3::new(0.0, 0.0, -R)),
    ("YZ", Vec3::Y, Vec3::Z, Point3::new(0.0, -R, 0.0)),
];

/// The half-widths of the strip: the reported 2e-3 and 2e-4 gaps, and 2e-5 (two zones).
const HALF: [f64; 3] = [1e-3, 1e-4, 2e-5];

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame, size, &doc).unwrap().body
}

fn ball(z: Vec3, x: Vec3, doc: Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
    sphere(&frame, Length::from_mm(R), &doc).unwrap().body
}

/// `a` with `b` by `which` within [`UNITS`], checked Full clean.
fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document, tag: &str) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(UNITS);
    let body = cx
        .metered(&mut budget, |cx| boolean(a, b, which, cx))
        .unwrap_or_else(|e| panic!("{tag} {which:?}: {e}"))
        .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag} {which:?}: {:?} {:?}",
        found.list,
        found.undecided
    );
    body
}

/// The cap `x >= d` (`side` 1) or `x <= -d` (`side` -1) of the ball in the frame `(z, x)`.
fn cap(z: Vec3, x: Vec3, side: f64, d: f64, doc: Document, tag: &str) -> Brep {
    let big = 2.0 * R;
    let away = if side > 0.0 {
        cuboid([-big, -big, -big], [d, big, big], doc)
    } else {
        cuboid([-d, -big, -big], [big, big, big], doc)
    };
    op(&ball(z, x, doc), &away, BooleanOp::Subtract, doc, tag)
}

fn two_caps(d: f64) -> f64 {
    let h = R - d;
    2.0 * PI * h * h * (3.0 * R - h) / 3.0
}

/// The two caps' faces, a sphere face and a plane face each, and no vertex within `d / 2`
/// of the ball's pole (each circle passes `d` from it); the volume in closed form.
fn assert_two_caps(body: &Brep, d: f64, pole: Point3, tag: &str) {
    assert_eq!(body.faces().len(), 4, "{tag}");
    for v in body.vertices() {
        assert!(
            v.point().distance(pole) > 0.5 * d,
            "{tag}: a vertex at {:?}, by the pole",
            v.point()
        );
    }
    let (got, want) = (volume(body), two_caps(d));
    // The result is the made caps' faces, whose volume each comes within 2e-11 of its closed
    // form here (the circles' fits); 1e-9 is far under any piece of a cap lost or doubled.
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{tag}: volume {got}, want {want}"
    );
}

/// The reported pair: the union of the two caps, either way round, is the two caps, Full
/// clean (main refused at `d` 1e-3, `SsiPair Sphere/Sphere Unresolved` at the pole, and ran
/// on at 1e-4; at 2e-5 it built in 6 s with the pair undecided by the check).
#[test]
fn two_caps_of_one_ball_across_its_pole_unite() {
    let doc = Document::default();
    for (name, z, x, pole) in FRAMES {
        for d in HALF {
            let tag = format!("{name} d {d:e}");
            let hi = cap(z, x, 1.0, d, doc, &tag);
            let lo = cap(z, x, -1.0, d, doc, &tag);
            for (a, b) in [(&hi, &lo), (&lo, &hi)] {
                let united = op(a, b, BooleanOp::Union, doc, &tag);
                assert_two_caps(&united, d, pole, &tag);
            }
        }
    }
}

/// The ball less the strip `|x| < d` is the two caps, Full clean (main built them, but the
/// check left the caps' pair undecided at the pole).
#[test]
fn a_ball_less_a_strip_across_its_pole_is_two_caps() {
    let doc = Document::default();
    let big = 2.0 * R;
    for (name, z, x, pole) in FRAMES {
        for d in HALF {
            let tag = format!("{name} d {d:e}");
            let strip = cuboid([-d, -big, -big], [d, big, big], doc);
            let cut = op(&ball(z, x, doc), &strip, BooleanOp::Subtract, doc, &tag);
            assert_two_caps(&cut, d, pole, &tag);
        }
    }
}

/// PF6219: at `d` one zone (1e-5), the reach, the pole stands the reach from both walls of
/// the strip. Taken onto both, it pinched the two caps at one vertex (frame (Z, X):
/// `VertexNotManifold`, built silently). Coincidence is not transitive: the walls are `2d`
/// apart, more than the reach, so the pole is on neither and goes with the strip
/// (`contact::between_faces`). The cut is two caps, Full clean, volume in closed form, each
/// its own shell. The `+x` circle crosses the ball's seam `d` along it from the pole, one
/// resolution: that crossing is the pole (no edge shorter than the resolution), so the pole
/// stays a vertex of that cap's circle, the reach from the circle as built, of that cap only.
#[test]
fn a_ball_about_z_less_a_strip_one_zone_wide_each_side_is_two_caps() {
    let doc = Document::default();
    let big = 2.0 * R;
    let d = 1e-5;
    let (name, z, x, pole) = FRAMES[0];
    let tag = format!("{name} d {d:e}");
    let strip = cuboid([-d, -big, -big], [d, big, big], doc);
    let cut = op(&ball(z, x, doc), &strip, BooleanOp::Subtract, doc, &tag);
    assert_eq!(cut.faces().len(), 4, "{tag}");
    // Shells of two faces each (a cap's sphere and plane faces; no face of the strip).
    let shells: Vec<usize> = cut.shells().map(|s| s.faces().count()).collect();
    assert!(
        shells.len() >= 2 && shells.iter().all(|&n| n == 2),
        "{tag}: {shells:?}"
    );
    for v in cut.vertices() {
        // On a circle `x = d` or `x = -d` to within the reach (the pole: `d` exactly).
        let off = (v.point().x.abs() - d).abs();
        assert!(off <= d, "{tag}: a vertex at {:?}", v.point());
        if v.point().distance(pole) <= 0.5 * d {
            let caps: Vec<f64> = v
                .edges()
                .filter_map(|e| match e.shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } => {
                        Some(curve.point(interval.mid()).x.signum())
                    }
                    scx_brep::EdgeShape::Collapsed => None,
                })
                .collect();
            assert!(
                caps.windows(2).all(|w| w[0] == w[1]),
                "{tag}: the pole on both circles {caps:?}"
            );
        }
    }
    let (got, want) = (volume(&cut), two_caps(d));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{tag}: volume {got}, want {want}"
    );
}

/// PF6219, still owed: in the frame (Y, Z) the ball's seam (the meridian in `x = 0`) lies
/// the reach from both walls, along its length, and is read lying on both: the cut refuses,
/// "a lying piece ends at no merged point", located at the seam. Reading the seam on
/// neither (as the pole) built the whole ball (the strip's circles lost): not taken.
#[test]
#[ignore = "PF6219: the seam lies the reach from both walls of the strip (refused, located)"]
fn a_ball_about_y_less_a_strip_one_zone_wide_each_side_is_two_caps() {
    let doc = Document::default();
    let big = 2.0 * R;
    let d = 1e-5;
    let (name, z, x, pole) = FRAMES[1];
    let tag = format!("{name} d {d:e}");
    let strip = cuboid([-d, -big, -big], [d, big, big], doc);
    let cut = op(&ball(z, x, doc), &strip, BooleanOp::Subtract, doc, &tag);
    assert_two_caps(&cut, d, pole, &tag);
}
