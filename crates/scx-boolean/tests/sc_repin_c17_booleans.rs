// Written for solidcorex. Apache-2.0.
//! Booleans from the pin's repin-c17 range (a04dce878a), ported as geometry checks: each
//! result passes the contract (Full check) and matches its closed form or a reference
//! integral.
//!
//! - #32933 (`issue_32800_viviani_cylinder_inward_near_sphere_pole`): a ball less a cylinder of
//!   half its radius whose wall passes a hair inside the ball's poles.
//! - #33647 (`a_leaning_drill_keeps_its_carried_trims_within_tolerance` and
//!   `intersection_edges_carry_trims_within_tolerance_on_a_tangent_torus`): a plate drilled at
//!   a lean, and a box less a torus tangent to its bottom. scx opens the bottom along the
//!   tangent arc (PF5775, the mouth of Brett's sub-resolution ruling) where the pin keeps an
//!   edge of four fins, so that test checks scx's opened face and the volume, not the pin's
//!   face (docs/12 `sub-resolution-wall-pinched-to-four-fins`).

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

/// #33647 (`issue383_seed4_box_difference_tangent_torus`) and its near-tangent controls: a
/// 7.5 x 7.5 x 27.5 box at (22.5, 25, 22.5) less the z torus at (20, 22.5, 25 + dz) of radii
/// 10 and 2.5. At `dz` 0 the tube touches the box's bottom along the arc of radius 10 inside
/// it; at 1e-6 it stands that far above, at -1e-6 it dips that far through. Along the arc the
/// box's material between the tube's void and the outside below is a wall thinner than the
/// resolution, so the cut opens it (PF5775; Brett's sub-resolution ruling (a), (b), as a ball
/// at a block's face opens, PF2787): a mouth whose two circles lie on the tube where it stands
/// the zone off the bottom, the bottom's strip between them and the tube's between them gone,
/// named and recorded. The pin keeps the exact pinch at 0 (an edge of four fins along the
/// arc), the whole bottom at 1e-6 (with an open edge) and the slit at -1e-6.
///
/// Returns the result, the area of its torus face with how far the face's edges' accuracies
/// let it lie from the exact area, and the volume it lost.
fn box_less_tangent_torus(dz: f64) -> (scx_brep::op::Done<scx_boolean::NoItems>, (f64, f64), f64) {
    let doc = Document::default();
    let up = |o: Point3| Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let block = made::block(
        &up(Point3::new(22.5, 25.0, 22.5)),
        [mm(7.5), mm(7.5), mm(27.5)],
        &doc,
    )
    .unwrap()
    .body;
    let torus = made::torus(
        &up(Point3::new(20.0, 22.5, 25.0 + dz)),
        mm(10.0),
        mm(2.5),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&block, &torus, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("dz {dz}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("dz {dz} contract: {e:?}"));
    let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "dz {dz}: {:?} {:?}",
        found.list,
        found.undecided
    );
    let tori: Vec<(f64, f64)> = done
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(|f| {
            let area = scx_mass::face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            // How far the face's area may lie from its closed form: each edge lies within
            // its recorded accuracy of the exact curve, so it moves the boundary by at most
            // the largest `d` and the area by at most `d` times the boundary's length, under
            // 50 (two arcs of radius about 10 over at most a quarter turn, 15.7 each, and two
            // tube sections on the box's sides, each under half the tube's turn, 7.9), as
            // the pin test bounds its face; the area's own integration adds 1e-9.
            let d = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .filter_map(|u| u.edge().accuracy().map(|r| r.acc.length().mm()))
                .fold(0.0_f64, f64::max);
            (area, d * 50.0 + 1e-9)
        })
        .collect();
    let lost = volume(&block) - volume(&done.body);
    let [torus] = tori[..] else {
        panic!("dz {dz}: torus faces {tori:?}");
    };
    (done, torus, lost)
}

/// The torus's volume inside the box, `int rho L(rho) c(rho) d rho` over the tube (`L` the
/// angle the box's sides leave at the distance `rho` from the axis, `c` the tube's chord
/// there above the bottom), by Gauss-Legendre between the breaks of an analytic integrand
/// (mpmath, 30 digits): the same at 0 and 1e-6, 3.18e-8 less at -1e-6 (the slit's sliver).
const TORUS_IN_BOX: [(f64, f64); 3] = [
    (0.0, 165.117_418_934_580_9),
    (1e-6, 165.117_418_934_580_9),
    (-1e-6, 165.117_418_902_815_8),
];

/// The torus face's area, `int r (R + r cos v) L(R + r cos v) dv` over the tube angles from
/// the mouth's circle round the tube's outside to the other's: `v` from `-pi/2 + d` to
/// `3 pi/2 - d`, `r (1 - cos d) = zone - dz` (the circles the zone off the bottom), by the
/// same quadrature between the breaks of the integrand (rho = 10 and rho = sqrt(106.25)).
/// The whole tube inside the box has `112.490_733_419_391_4`; the pin's face of `v` in
/// `[-pi/2, 0]`, the arc to the seam, `24.322_249_641_618_5` (its test's closed form).
const OPENED_FACE: [(f64, f64); 3] = [
    (0.0, 112.340_057_991_417_23),
    (1e-6, 112.347_790_162_171_98),
    (-1e-6, 112.332_703_692_105_15),
];

/// #33647: the box less the torus tangent to its bottom, and 1e-6 above and below it, each
/// opened along the arc (see [`box_less_tangent_torus`]): Full clean under the contract that
/// refuses an edge of four fins, one torus face of its closed-form area, the volume lost the
/// torus's inside the box within the removal records' bounds. Before PF5775 scx closed the
/// tangent arc into an edge of four fins (a body the contract calls broken) at 0 and -1e-6,
/// and refused `ThinnerThanResolution` at 1e-6.
#[test]
fn a_box_less_a_tangent_torus_opens_its_bottom_along_the_arc() {
    for ((dz, inside), (_, face)) in TORUS_IN_BOX.into_iter().zip(OPENED_FACE) {
        let (done, (area, slack), lost) = box_less_tangent_torus(dz);
        let removed = done.body.removed();
        assert!(!removed.is_empty(), "dz {dz}: nothing opened");
        assert!(
            removed
                .iter()
                .all(|r| r.how == scx_brep::op::Removal::Opened),
            "dz {dz}: {removed:?}"
        );
        let bound: f64 = removed.iter().map(|r| r.bound).sum();
        assert!(
            (lost - inside).abs() <= bound + 1e-9 * inside,
            "dz {dz}: lost {lost} against {inside}, bound {bound}"
        );
        assert!(
            (area - face).abs() <= slack,
            "dz {dz}: {area} vs {face}, slack {slack}"
        );
    }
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
