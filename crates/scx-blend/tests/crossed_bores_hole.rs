// Written for solidcorex. Apache-2.0.
//! Row `PF6009` (found by the case lab's `crossed_bores`, rb 4 r 1 round): a 20 mm cube with
//! bore A (radius 6, along z) and bore B (radius 4, along y) through its centre, the edges
//! where the bores meet rounded r 1. Bore A's wall keeps bore B's rounded holes; a point of
//! A's cylinder inside bore B (`x^2 + z^2 < 16`) is air, so no face of the result holds it.
//! Main answered `Inside` for the face of A's wall at 6 of 473 sampled points: the wall's
//! outer loop runs over `u` in `-2 pi 6..0` and both holes' loops are drawn a period over,
//! in `0..2 pi 6`, so the lift inside the outer loop missed the hole. Every point of A's
//! cylinder on a grid is checked against the closed form: out of every face inside bore B,
//! in A's wall clear of the holes and their rounds (`x^2 + z^2 > (4 + 3)^2`, past the
//! round's foot), away from the cube's faces.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, UvSide};
use scx_make::{block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

const RA: f64 = 6.0;
const RB: f64 = 4.0;
const R: f64 = 1.0;

/// The cube less both bores, the edges between them rounded `R`, as the case builds it
/// (frames with the case's x hints: bore A's seam at `+x`, bore B's at `+x`).
fn crossed_bores() -> Brep {
    with_cx(|cx| {
        let f = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
            Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap()
        };
        let cube = block(
            &f([-10.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(20.0); 3],
            cx,
        )
        .unwrap()
        .body;
        let za = cylinder(
            &f([0.0, 0.0, -11.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(RA),
            mm(22.0),
            cx,
        )
        .unwrap()
        .body;
        let zb = cylinder(
            &f([0.0, -20.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            mm(RB),
            mm(40.0),
            cx,
        )
        .unwrap()
        .body;
        let once = boolean(&cube, &za, BooleanOp::Subtract, cx).unwrap().body;
        let body = boolean(&once, &zb, BooleanOp::Subtract, cx).unwrap().body;
        // The edges between A's wall and B's: both faces cylinders, of the two radii.
        let radius = |s: &Surface| match s {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        };
        let edges: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                let mut rs: Vec<f64> = e
                    .fins()
                    .filter_map(|fin| body.face(fin.face).and_then(|f| radius(f.surface())))
                    .collect();
                rs.sort_by(f64::total_cmp);
                rs == [RB, RA]
            })
            .map(|e| e.id())
            .collect();
        assert_eq!(edges.len(), 2, "one meeting curve at each of B's ends");
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(R)),
            section: Section::Circle,
        }];
        blend(&body, &asks, cx).unwrap().done.body
    })
}

/// Row `PF6009`: no face of A's wall holds a point of A's cylinder inside bore B, and the
/// wall holds each point clear of B's holes and rounds, at every place on a grid round A.
#[test]
fn a_point_in_bore_b_is_on_no_face_of_bore_a() {
    let body = crossed_bores();
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == RA))
        .collect();
    assert!(!walls.is_empty(), "bore A's wall");
    let stop = Stop::new();
    let (mut holed, mut held) = (0, 0);
    // The sample lab-nurbs-2 found (put on A's cylinder: it was printed to 4 places), then a
    // grid of 72 turns (off the seam at +x, a boundary of the wall's loop) by 37 heights.
    let (sx, sy) = (-1.0415_f64, -5.9089_f64);
    let s = RA / fmath::hypot(sx, sy);
    let sample = Point3::new(sx * s, sy * s, -1.6667);
    let grid = (0..72).flat_map(|i| {
        (0..37).map(move |j| {
            let a = core::f64::consts::TAU * (f64::from(i) + 0.5) / 72.0;
            Point3::new(
                RA * fmath::cos(a),
                RA * fmath::sin(a),
                -9.0 + 0.5 * f64::from(j),
            )
        })
    });
    for p in core::iter::once(sample).chain(grid) {
        let reach = p.x * p.x + p.z * p.z;
        let truth = if reach < RB * RB {
            UvSide::Outside
        } else if reach > (RB + 3.0 * R) * (RB + 3.0 * R) {
            UvSide::Inside
        } else {
            continue;
        };
        let sides: Vec<UvSide> = walls
            .iter()
            .map(|f| {
                let inv = f
                    .surface()
                    .invert(p, None, None, &mut Budget::unlimited(), &stop)
                    .unwrap();
                assert!(inv.foot().distance < 1e-9, "{p:?} lies on A's cylinder");
                f.contains_uv(inv.foot().at).unwrap()
            })
            .collect();
        match truth {
            UvSide::Outside => {
                holed += 1;
                assert!(
                    sides.iter().all(|&s| s == UvSide::Outside),
                    "{p:?} in bore B: {sides:?}"
                );
            }
            _ => {
                held += 1;
                assert_eq!(
                    sides.iter().filter(|&&s| s == UvSide::Inside).count(),
                    1,
                    "{p:?} on A's wall: {sides:?}"
                );
            }
        }
    }
    assert!(holed > 50 && held > 500, "{holed} in B, {held} on the wall");
}
