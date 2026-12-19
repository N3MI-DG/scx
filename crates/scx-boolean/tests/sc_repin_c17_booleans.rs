// Written for solidcorex. Apache-2.0.
//! Booleans from the pin's repin-c17 range (a04dce878a), ported as geometry checks: each
//! result passes the contract (Full check) and matches its closed form or a reference
//! integral.
//!
//! - #32933 (`issue_32800_viviani_cylinder_inward_near_sphere_pole`): a ball less a cylinder of
//!   half its radius whose wall passes a hair inside the ball's poles.
//! - #33647 (`a_leaning_drill_keeps_its_carried_trims_within_tolerance` and
//!   `intersection_edges_carry_trims_within_tolerance_on_a_tangent_torus`): a plate drilled at
//!   a lean, and a box less a torus tangent to its bottom.

#![allow(
    clippy::disallowed_methods, // the closed forms and the reference integral; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, o, &mut cx)
        .map_err(|e| format!("{o:?}: {e:?}"))?
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .map_err(|e| format!("{o:?} contract: {e:?}"))?;
    Ok(body)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `q` turned `angle` about the unit `axis` (Rodrigues).
fn turn(q: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let n = axis * (1.0 / axis.length());
    let (s, c) = (angle.sin(), angle.cos());
    q * c + n.cross(q) * s + n * (n.dot(q) * (1.0 - c))
}

/// Where the pin's test places its two bodies: turned about an axis through the origin, then
/// moved by `shift`.
#[derive(Clone, Copy)]
struct Pose {
    turn: Option<(Vec3, f64)>,
    shift: Vec3,
}

impl Pose {
    fn point(self, p: Point3) -> Point3 {
        let v = p - Point3::ORIGIN;
        let v = self.turn.map_or(v, |(a, t)| turn(v, a, t));
        Point3::ORIGIN + v + self.shift
    }

    fn dir(self, d: Vec3) -> Vec3 {
        self.turn.map_or(d, |(a, t)| turn(d, a, t))
    }
}

/// The volume of a ball of radius `r_sph` at the origin less the z cylinder of radius
/// `r_cyl` whose axis is at x = `r_cyl + g`: the ball less the cylinder's part inside it, by
/// Simpson's rule over the cylinder's section (4000 steps), as the pin's test reckons it.
fn ball_less_cylinder(r_sph: f64, r_cyl: f64, g: f64) -> f64 {
    let d = r_cyl + g;
    let integrand = |u: f64| -> f64 {
        let x = d + r_cyl * u.sin();
        let y = r_cyl * u.cos();
        let a2 = (r_sph * r_sph - x * x).max(0.0);
        let y2 = y * y;
        let a = a2.sqrt();
        let ratio = if a > 0.0 { (y / a).min(1.0) } else { 0.0 };
        let area = 2.0 * (y * (a2 - y2).max(0.0).sqrt() + a2 * ratio.asin());
        area * y
    };
    let n = 4000_usize;
    let h = PI / n as f64;
    let mut total = integrand(-0.5 * PI) + integrand(0.5 * PI);
    for i in 1..n {
        let weight = if i % 2 == 1 { 4.0 } else { 2.0 };
        total += weight * integrand(-0.5 * PI + i as f64 * h);
    }
    4.0 / 3.0 * PI * r_sph.powi(3) - total * h / 3.0
}

/// #32933 (#32800): a ball of radius R less a cylinder of radius R / 2 whose wall passes `g`
/// inside the ball's poles (its axis at x = R / 2 + g), at R 10000, 10 and 0.1, at the origin,
/// moved far, turned and skewed, with g from -1e-3 to 0. Each cut is one solid passing the
/// contract at the reference volume (1e-6, the pin's), and where the wall passes the poles by
/// more than 1.2e-5 no vertex of the cylinder's faces lies within a quarter of `g` of a pole
/// (the pole stays the ball's, not the cylinder's).
fn cut_balls_by_cylinders_a_hair_inside_their_poles(cases: &[(f64, f64, &str)]) {
    let poses = |r: f64| {
        let shift = Vec3::new(100.0, -200.0, 50.0) * (r / 10.0);
        let none = Vec3::new(0.0, 0.0, 0.0);
        let turned = Some((Vec3::new(1.0, 2.0, 2.0), 0.7));
        let skew = Some((Vec3::new(2.0, -1.0, 3.0), 1.13));
        [
            (
                "origin",
                Pose {
                    turn: None,
                    shift: none,
                },
            ),
            ("far", Pose { turn: None, shift }),
            (
                "turned",
                Pose {
                    turn: turned,
                    shift: none,
                },
            ),
            (
                "turned+far",
                Pose {
                    turn: turned,
                    shift,
                },
            ),
            (
                "skew",
                Pose {
                    turn: skew,
                    shift: none,
                },
            ),
            ("skew+far", Pose { turn: skew, shift }),
        ]
    };
    let doc = Document::default();
    let mut failures = Vec::new();
    for &(r, g, pose_name) in cases {
        let pose = poses(r)
            .into_iter()
            .find(|(n, _)| *n == pose_name)
            .unwrap()
            .1;
        let label = format!("R {r} g {g} {pose_name}");
        let rc = r / 2.0;
        let ball_frame = Frame::new(
            pose.point(Point3::ORIGIN),
            pose.dir(Vec3::new(0.0, 0.0, 1.0)),
            pose.dir(Vec3::new(1.0, 0.0, 0.0)),
        )
        .unwrap();
        let ball = made::sphere(&ball_frame, mm(r), &doc).unwrap().body;
        // The pin's cylinder: a circle starting at 0.6131 rad (SolidCraft's seam angle),
        // extruded 3R up from z = -1.5R.
        let seam = 0.6131_f64;
        let cyl_frame = Frame::new(
            pose.point(Point3::new(rc + g, 0.0, -1.5 * r)),
            pose.dir(Vec3::new(0.0, 0.0, 1.0)),
            pose.dir(Vec3::new(seam.cos(), seam.sin(), 0.0)),
        )
        .unwrap();
        let cyl = made::cylinder(&cyl_frame, mm(rc), mm(3.0 * r), &doc)
            .unwrap()
            .body;
        let poles = [
            pose.point(Point3::new(0.0, 0.0, r)),
            pose.point(Point3::new(0.0, 0.0, -r)),
        ];
        let cut = match op(&ball, &cyl, BooleanOp::Subtract) {
            Ok(c) => c,
            Err(e) => {
                failures.push(format!("{label}: {e}"));
                continue;
            }
        };
        if g.abs() > 1.2e-5 {
            let on_cyl = cut
                .edges()
                .filter(|e| {
                    e.fins().any(|fin| {
                        cut.face(fin.face)
                            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
                    })
                })
                .flat_map(|e| [e.start().point(), e.end().point()])
                .any(|q| poles.iter().any(|&p| (q - p).length() < 0.25 * g.abs()));
            if on_cyl {
                failures.push(format!("{label}: a cylinder face took a pole vertex"));
            }
        }
        let want = ball_less_cylinder(r, rc, g);
        let got = volume(&cut);
        if (got - want).abs().is_nan() || (got - want).abs() > 1e-6 * want {
            failures.push(format!("{label}: volume {got} vs {want}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// #33647: a 60 x 60 x 10 plate drilled through its middle by a cylinder of radius 3 leaning
/// 30 degrees: the plate less the drill's slanted section, `π r^2 t / cos 30°`.
#[test]
fn a_leaning_drill_cuts_its_closed_form() {
    let (r, t, lean) = (3.0_f64, 10.0_f64, 30.0_f64.to_radians());
    let doc = Document::default();
    let plate = made::block(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(60.0), mm(60.0), mm(t)],
        &doc,
    )
    .unwrap()
    .body;
    // The pin's drill: from z = -40 to 40 on the z axis, turned `lean` about x, moved to the
    // plate's middle.
    let axis = turn(Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0), lean);
    let base = Point3::new(30.0, 30.0, 0.5 * t) + axis * -40.0;
    let drill = made::cylinder(
        &Frame::new(base, axis, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        mm(r),
        mm(80.0),
        &doc,
    )
    .unwrap()
    .body;
    let cut = op(&plate, &drill, BooleanOp::Subtract).unwrap();
    let want = 60.0 * 60.0 * t - PI * r * r * t / lean.cos();
    let got = volume(&cut);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}

/// The area of the torus face of [`a_box_less_a_tangent_torus_keeps_its_face_area`]'s
/// result: the pin test's closed form (30-point Gauss-Legendre on 20 pieces between the
/// breaks of an integrand analytic on each, stable to 1e-15 when the pieces double).
const TORUS_FACE: f64 = 24.322_249_641_618_5;

/// #33647 (`issue383_seed4_box_difference_tangent_torus`): a 7.5 x 7.5 x 27.5 box at (22.5,
/// 25, 22.5) less the z torus at (20, 22.5, 25) of radii 10 and 2.5, tangent to the box's
/// bottom. One torus face of the result, the one inside x in [22.5, 30], y in [25, 32.5],
/// has the closed-form area [`TORUS_FACE`].
#[test]
#[ignore = "PF5775: scx's subtract builds a non-manifold edge (four fins) where the torus touches the box's bottom; the pin cuts it (#33647)"]
fn a_box_less_a_tangent_torus_keeps_its_face_area() {
    let doc = Document::default();
    let up = |o: Point3| Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let block = made::block(
        &up(Point3::new(22.5, 25.0, 22.5)),
        [mm(7.5), mm(7.5), mm(27.5)],
        &doc,
    )
    .unwrap()
    .body;
    let torus = made::torus(&up(Point3::new(20.0, 22.5, 25.0)), mm(10.0), mm(2.5), &doc)
        .unwrap()
        .body;
    let cut = op(&block, &torus, BooleanOp::Subtract).unwrap();
    let best = cut
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(|f| {
            scx_mass::face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .min_by(|a, b| (a - TORUS_FACE).abs().total_cmp(&(b - TORUS_FACE).abs()))
        .unwrap();
    assert!((best - TORUS_FACE).abs() <= 1e-9, "{best} vs {TORUS_FACE}");
}

/// The cases scx cuts: the wall 1e-3, 3e-5 and 1.5e-5 inside the poles of a ball of radius
/// 10000, through them (0), and 2e-5 inside at R 10 and 0.1.
#[test]
fn a_cylinder_wall_a_hair_inside_a_balls_poles_cuts_it() {
    cut_balls_by_cylinders_a_hair_inside_their_poles(&[
        (10_000.0, -1e-3, "origin"),
        (10_000.0, -3e-5, "origin"),
        (10_000.0, -1.5e-5, "origin"),
        (10_000.0, 0.0, "origin"),
        (10.0, -2e-5, "origin"),
        (10.0, -2e-5, "turned+far"),
        (0.1, -2e-5, "origin"),
    ]);
}

/// The cases scx refuses where the pin cuts them: at R 10000 the wall 2e-5 inside the poles
/// in every pose (`SectionBesidePole`) and 1e-5 inside (`SsiPair` unresolved).
#[test]
#[ignore = "PF5776: scx refuses SectionBesidePole / SsiPair Unresolved at R 10000, g -2e-5 and -1e-5; the pin cuts them (#32933)"]
fn a_cylinder_wall_a_hair_inside_a_big_balls_poles_cuts_it() {
    let mut cases: Vec<(f64, f64, &str)> =
        ["origin", "far", "turned", "turned+far", "skew", "skew+far"]
            .into_iter()
            .map(|p| (10_000.0, -2e-5, p))
            .collect();
    cases.push((10_000.0, -1e-5, "origin"));
    cut_balls_by_cylinders_a_hair_inside_their_poles(&cases);
}
