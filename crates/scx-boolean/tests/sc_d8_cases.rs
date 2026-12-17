// Written for solidcorex. Apache-2.0.
//! solidcore boolean tests of batch D8 (row PF5057) as scx library tests, each a plain
//! solid pair and a closed form (no recorded body):
//!
//! - `boolean.rs::a_ball_a_hair_past_touching_the_wall_round_it_cuts_the_body_in_two`: a cone
//!   or cylinder less a ball whose rim circles lie a hair either side of touching the wall
//!   (SolidCraft #16637): the cut is two solids once the ball clears the wall.
//! - `issue_31718_notch_through_cone_apex_and_axis`: a notch box whose wall holds a cone's
//!   apex and axis, in every operation and operand order, at three seam turns.
//! - `issue_31833_crossing_cylinders_far_from_origin_seam_test_36`: two perpendicular
//!   cylinders of radii a few 1e-5 apart, far from the origin, seams at 0.6131.
//! - `issue_31831_viviani_cylinder_breakout_near_sphere_pole`: a sphere less a cylinder that
//!   passes `g` (2e-5, 1e-4) from both poles.
//! - `issue_31839_sphere_nearly_tangent_to_cone_base_circle_step_nurb`: a cone and a sphere
//!   about its apex dipping 2e-5 through the base plane.
//! - `issue_32155_linked_tori_touching_along_two_circles_intersect_empty`: two linked tori
//!   touching along two circles share no volume, at three scales and four poses.
//! - `issue_32157_thin_spherical_shell_passes_inner_shell_check`: a hollow block cut to a
//!   shell 2e-5 thick.
//! - `issue_32272_torus_cut_near_seam_meridian_at_scale_1000`: a torus cut by a plane a
//!   hair off the meridian plane of its seam.
//! - `cylinder_cut_by_top_tangent_torus_satisfies_volume_identities` (#30925): the volume
//!   of the common part against the pin's slice integral (the pieces are `sc_d6_cuts`).
//!
//! The pin runs each of these with its opt-in fixes on and off; scx has the one behaviour.
//! The pin's own checks of record internals (vertex tolerances, vertices near a pole) have
//! no scx counterpart; the Full check and the closed volume stand for them.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A rigid placement: turned about the unit `axis` by `angle`, then moved by `to`.
#[derive(Clone, Copy)]
struct Place {
    name: &'static str,
    axis: Vec3,
    angle: f64,
    to: Vec3,
}

impl Place {
    fn v(&self, v: Vec3) -> Vec3 {
        let (s, c) = (self.angle.sin(), self.angle.cos());
        let u = self.axis;
        v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c))
    }

    fn frame(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let p = self.v(Vec3::new(o[0], o[1], o[2])) + self.to;
        Frame::new(
            Point3::new(p.x, p.y, p.z),
            self.v(Vec3::new(z[0], z[1], z[2])),
            self.v(Vec3::new(x[0], x[1], x[2])),
        )
        .unwrap()
    }

    fn point(&self, o: [f64; 3]) -> Vec3 {
        self.v(Vec3::new(o[0], o[1], o[2])) + self.to
    }
}

/// The pin's poses: in place, turned (about (1, 2, 2) by 0.7), moved far, and both.
fn places() -> [Place; 4] {
    let axis = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap().as_vec();
    let (z, still) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 0.0));
    let far = Vec3::new(100_000.0, -200_000.0, 50_000.0);
    let at = |name, axis, angle, to| Place {
        name,
        axis,
        angle,
        to,
    };
    [
        at("origin", z, 0.0, still),
        at("turned", axis, 0.7, still),
        at("far", z, 0.0, far),
        at("turned+far", axis, 0.7, far),
    ]
}

const O: [f64; 3] = [0.0; 3];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// `a op b`, or what went wrong.
fn run(a: &Brep, b: &Brep, how: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx)
        .map(|d| d.body)
        .map_err(|e| format!("{how:?}: {e:?}"))
}

fn volume(b: &Brep) -> f64 {
    if b.faces().count() == 0 {
        return 0.0;
    }
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is Full clean, a solid, of `solids` solid shells (any number for `None`) and of volume
/// `want` within the relative `rel`; or what is wrong with it.
fn judge_of(b: &Brep, solids: Option<usize>, want: f64, rel: f64) -> Result<(), String> {
    judge_under(b, Proofs::Prove, solids, want, rel)
}

/// [`judge_of`] with the Full check run under `proofs`.
fn judge_under(
    b: &Brep,
    proofs: Proofs,
    solids: Option<usize>,
    want: f64,
    rel: f64,
) -> Result<(), String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).map_err(|e| format!("check: {e:?}"))?;
    if !report.list.is_empty() || !report.undecided.is_empty() || report.class != Class::Solid {
        return Err(format!("not Full clean: {report:?}"));
    }
    // solid regions: a hollow solid is one region bounded by two shells
    let n = b.regions().filter(|r| r.is_solid()).count();
    let v = volume(b);
    if solids.is_some_and(|k| k != n) || (v - want).abs() > rel * want.abs() {
        return Err(format!(
            "{n} solids (want {solids:?}) of {v}, closed form {want}"
        ));
    }
    Ok(())
}

fn judge(b: &Brep, solids: usize, want: f64, rel: f64) -> Result<(), String> {
    judge_of(b, Some(solids), want, rel)
}

/// `b` is clean under [`Scope::Import`] (structure, gaps, clearance and the radial order of
/// every edge, without the face pairs), a solid of volume `want` within the relative `rel`.
fn import_clean(b: &Brep, want: f64, rel: f64) {
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Import).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty() && report.class == Class::Solid,
        "not Import clean: {report:?}"
    );
    let v = volume(b);
    assert!((v - want).abs() <= rel * want, "{v} against {want}");
}

fn note(wrong: &mut Vec<String>, what: &str, r: Result<(), String>) {
    if let Err(e) = r {
        wrong.push(format!("{what}: {e}"));
    }
}

fn nothing(wrong: &mut Vec<String>, what: &str, r: Result<Brep, String>) {
    match r {
        Ok(b) if b.faces().count() == 0 => {}
        Ok(b) => wrong.push(format!(
            "{what}: a body of volume {}, not nothing",
            volume(&b)
        )),
        Err(e) => wrong.push(format!("{what}: {e}")),
    }
}

fn no_fails(wrong: &[String]) {
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

fn doc() -> Document {
    Document::default()
}

// ---------------------------------------------------------------------------------------
// a ball a hair past touching a cone's or a cylinder's wall

/// With k the wall's slope and z₁ < z₂ the ball's circles on the wall, the ball has
/// π (1 + k²) (z₂ − z₁)³ / 6 outside the wall. The cut is two solids (the body's volume
/// less the ball's and plus that) once the ball clears the wall; the upper is what the body
/// has above z₂ less the ball's cap there; the union is one solid of the body and that.
#[test]
fn a_ball_a_hair_past_touching_the_wall_round_it_cuts_the_body_in_two() {
    let mut wrong = Vec::new();
    for (scale, slope) in [(1.0, 0.75), (1e-3, 0.75), (1.0, 0.0), (1e-3, 0.0)] {
        let (base, height, up, touch) = (
            if slope > 0.0 { 30000.0 } else { 12000.0 } * scale,
            40000.0 * scale,
            20000.0 * scale,
            12000.0 * scale,
        );
        let body = || {
            let f = Place::frame(&places()[0], O, Z, X);
            if slope > 0.0 {
                cone(&f, [mm(base), mm(0.0)], mm(height), &doc())
                    .unwrap()
                    .body
            } else {
                cylinder(&f, mm(base), mm(height), &doc()).unwrap().body
            }
        };
        // the sine and cosine of the wall's angle to the axis
        let (sin, cos) = if slope > 0.0 { (0.6, 0.8) } else { (0.0, 1.0) };
        let above = |z: f64| {
            let rest = height - z;
            if slope > 0.0 {
                PI * slope * slope * rest * rest * rest / 3.0
            } else {
                PI * base * base * rest
            }
        };
        for eps in [
            -2e-5, 5e-6, 1e-5, 1.1e-5, 1.5e-5, 1.9e-5, 2e-5, 2.1e-5, 2.5e-5, 3e-5, 1e-4, 1e-3,
        ] {
            let r = touch + eps;
            let middle = up + touch * sin;
            let half = (eps.max(0.0) * (r + touch)).sqrt() * cos;
            let cap = up + r - (middle + half);
            let upper = above(middle + half) - PI * cap * cap * (3.0 * r - cap) / 3.0;
            let outside = PI * (1.0 + slope * slope) * 8.0 * half * half * half / 6.0;
            let ball = 4.0 / 3.0 * PI * r * r * r;
            let what = format!("scale {scale} slope {slope} eps {eps}");
            let round = || {
                let f = Place::frame(&places()[0], [0.0, 0.0, up], Z, X);
                sphere(&f, mm(r), &doc()).unwrap().body
            };
            let cut = run(&body(), &round(), BooleanOp::Subtract);
            match &cut {
                Ok(c) => note(
                    &mut wrong,
                    &format!("{what} cut"),
                    judge(
                        c,
                        if eps > 0.0 { 2 } else { 1 },
                        above(0.0) - ball + outside,
                        1e-9,
                    ),
                ),
                Err(e) => wrong.push(format!("{what} cut: {e}")),
            }
            if eps <= 0.0 {
                continue;
            }
            if let Ok(c) = cut {
                // Everything below the circles' middle taken off leaves the upper piece.
                let side = 4.0 * base;
                let f = Place::frame(&places()[0], [-0.5 * side, -0.5 * side, -base], Z, X);
                let below = block(&f, [mm(side), mm(side), mm(middle + base)], &doc())
                    .unwrap()
                    .body;
                match run(&c, &below, BooleanOp::Subtract) {
                    Ok(u) => note(
                        &mut wrong,
                        &format!("{what} upper"),
                        judge(&u, 1, upper, 1e-9),
                    ),
                    Err(e) => wrong.push(format!("{what} upper: {e}")),
                }
            }
            match run(&body(), &round(), BooleanOp::Union) {
                Ok(u) => note(
                    &mut wrong,
                    &format!("{what} union"),
                    judge(&u, 1, above(0.0) + outside, 1e-9),
                ),
                Err(e) => wrong.push(format!("{what} union: {e}")),
            }
        }
    }
    no_fails(&wrong);
}

/// The case above reduced (PF5220): a cone of slope 0.75 (base 30,000, height 40,000) less a
/// ball 5e-6 past touching its wall round it, in place and turned and moved far. The ball meets
/// the wall in two circles about the cone's axis, the faces leaving each
/// `asin(sqrt(r^2 - touch^2) / r)`, 2.9e-5 rad, apart all round (the ball's and the cone's
/// normals at a circle part by its angle from the touching circle, seen from the ball's centre,
/// `touch` from the wall). The check reads each circle's order
/// at its middle by the faces' symmetry about the axis (`radial/coaxial.rs`): Full clean, two
/// solids, of the cone's volume less the ball's and plus the ball's part outside the wall,
/// `pi (1 + k^2) (z2 - z1)^3 / 6`.
#[test]
fn a_ball_a_hair_past_a_cone_wall_keeps_the_order_round_its_contact_circles() {
    let (base, height, up, touch, eps): (f64, f64, f64, f64, f64) =
        (30000.0, 40000.0, 20000.0, 12000.0, 5e-6);
    let (slope, cos) = (0.75, 0.8);
    let r = touch + eps;
    let half = (eps * (r + touch)).sqrt() * cos;
    let outside = PI * (1.0 + slope * slope) * 8.0 * half * half * half / 6.0;
    let want = PI * base * base * height / 3.0 - 4.0 / 3.0 * PI * r * r * r + outside;
    let mut wrong = Vec::new();
    for pl in [&places()[0], &places()[3]] {
        let body = cone(
            &Place::frame(pl, O, Z, X),
            [mm(base), mm(0.0)],
            mm(height),
            &doc(),
        )
        .unwrap()
        .body;
        let ball = sphere(&Place::frame(pl, [0.0, 0.0, up], Z, X), mm(r), &doc())
            .unwrap()
            .body;
        match run(&body, &ball, BooleanOp::Subtract) {
            Ok(c) => note(&mut wrong, pl.name, judge(&c, 2, want, 1e-9)),
            Err(e) => wrong.push(format!("{}: {e}", pl.name)),
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a notch through a cone's apex and axis

/// A cone (radius `r`, height `h`, apex up) and the box `[0, 20] x [-15, 15] x [z, h + 5]`
/// whose wall `x = 0` holds the cone's axis and apex, its floor between base and tip: all
/// three operations (and both orders for the first case) build one solid of the half tip's
/// volume `pi r_floor^2 (h - z) / 6` (the part of the cone above the floor, halved), at any
/// seam turn of the cone, the seam on the wall (a quarter turn) included.
#[test]
fn issue_31718_notch_through_cone_apex_and_axis() {
    // (radius, height, floor, seam turn, every order and operation)
    let cases = [
        (5.0, 25.0, 10.0, 0.0, true),
        (5.0, 25.0, 10.0, 0.6131, true),
        (5.0, 25.0, 10.0, FRAC_PI_2, true),
        (5.0, 25.0, 5.0, 0.0, false),
        (5.0, 25.0, 15.0, 0.0, false),
        (6.0, 15.0, 6.0, 0.0, false),
        (10.0, 20.0, 8.0, 0.0, false),
    ];
    let mut wrong = Vec::new();
    for (r, h, floor, seam, all) in cases {
        let what = format!("R {r} H {h} floor {floor} seam {seam}");
        let at = Place::frame(&places()[0], O, Z, [seam.cos(), seam.sin(), 0.0]);
        let cone = cone(&at, [mm(r), mm(0.0)], mm(h), &doc()).unwrap().body;
        let f = Place::frame(&places()[0], [0.0, -15.0, floor], Z, X);
        let notch = block(&f, [mm(20.0), mm(30.0), mm(h + 5.0 - floor)], &doc())
            .unwrap()
            .body;
        let v_cone = PI * r * r * h / 3.0;
        let v_box = 20.0 * 30.0 * (h + 5.0 - floor);
        let tip = h - floor;
        let v_inter = PI * (r * tip / h).powi(2) * tip / 6.0;
        let mut ops = vec![
            ("cone - box", false, BooleanOp::Subtract, v_cone - v_inter),
            ("cone & box", false, BooleanOp::Intersect, v_inter),
            (
                "cone | box",
                false,
                BooleanOp::Union,
                v_cone + v_box - v_inter,
            ),
        ];
        if all {
            ops.extend([
                ("box - cone", true, BooleanOp::Subtract, v_box - v_inter),
                ("box & cone", true, BooleanOp::Intersect, v_inter),
                (
                    "box | cone",
                    true,
                    BooleanOp::Union,
                    v_cone + v_box - v_inter,
                ),
            ]);
        }
        for (name, swap, how, want) in ops {
            let (a, b) = if swap {
                (&notch, &cone)
            } else {
                (&cone, &notch)
            };
            match run(a, b, how) {
                Ok(res) => note(
                    &mut wrong,
                    &format!("{what} {name}"),
                    judge(&res, 1, want, 1e-8),
                ),
                Err(e) => wrong.push(format!("{what} {name}: {e}")),
            }
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// two perpendicular cylinders far from the origin

/// Cylinder A (radius 5, 30 long) along x, cylinder B (radius 5 + `dr`) along y with its
/// axis `dz` above A's, both through `offset`, seams at 0.6131: the common part is the
/// closed-form section integral `4 a b` over the heights both span; the cut is A less that
/// (two halves where the larger B severs A).
#[test]
#[ignore = "PF5218: far poses refused, SsiPair Cylinder/Cylinder Unresolved"]
fn issue_31833_crossing_cylinders_far_from_origin_seam_test_36() {
    let seam = 0.6131_f64;
    let (r1, len) = (5.0_f64, 30.0_f64);
    // The intersection of orthogonal cylinders, z = mid + half sin(theta) removing the
    // roots at the ends.
    let inter = |r2: f64, dz: f64| -> f64 {
        let (lo, hi) = ((-r1).max(dz - r2), r1.min(dz + r2));
        let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        let n = 2000usize;
        let h = PI / n as f64;
        let mut sum = 0.0;
        for i in 0..=n {
            let theta = -0.5 * PI + i as f64 * h;
            let z = mid + half * theta.sin();
            let a = (r1 * r1 - z * z).max(0.0).sqrt();
            let b = (r2 * r2 - (z - dz) * (z - dz)).max(0.0).sqrt();
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            sum += w * 4.0 * a * b * half * theta.cos();
        }
        sum * h / 3.0
    };
    let far = [100_000.0, -200_000.0, 50_000.0];
    let cases: &[(&str, [f64; 3], f64, f64, BooleanOp)] = &[
        (
            "origin dr=-2e-5 intersect",
            O,
            -2e-5,
            0.0,
            BooleanOp::Intersect,
        ),
        (
            "far dr=-2e-5 intersect",
            far,
            -2e-5,
            0.0,
            BooleanOp::Intersect,
        ),
        (
            "far dr=+2e-5 intersect",
            far,
            2e-5,
            0.0,
            BooleanOp::Intersect,
        ),
        (
            "far dr=-1e-5 intersect",
            far,
            -1e-5,
            0.0,
            BooleanOp::Intersect,
        ),
        (
            "far dr=+1e-5 intersect",
            far,
            1e-5,
            0.0,
            BooleanOp::Intersect,
        ),
        ("far dr=-2e-5 cut", far, -2e-5, 0.0, BooleanOp::Subtract),
        ("far dr=+1e-5 cut", far, 1e-5, 0.0, BooleanOp::Subtract),
        (
            "far dz=+1e-5 intersect",
            far,
            0.0,
            1e-5,
            BooleanOp::Intersect,
        ),
    ];
    let mut wrong = Vec::new();
    let pl = places()[0];
    // A cylinder along `axis` whose seam is `seam` turned from `reference` about it.
    let rod = |base: [f64; 3], axis: [f64; 3], reference: [f64; 3], r: f64| {
        let a = Vec3::new(axis[0], axis[1], axis[2]);
        let t = Vec3::new(reference[0], reference[1], reference[2]);
        let x = t * seam.cos() + a.cross(t) * seam.sin();
        cylinder(
            &pl.frame(base, axis, [x.x, x.y, x.z]),
            mm(r),
            mm(len),
            &doc(),
        )
        .unwrap()
        .body
    };
    for &(what, off, dr, dz, how) in cases {
        let r2 = r1 + dr;
        let a = rod([off[0] - 0.5 * len, off[1], off[2]], X, Y, r1);
        let b = rod(
            [off[0], off[1] - 0.5 * len, off[2] + dz],
            Y,
            [-1.0, 0.0, 0.0],
            r2,
        );
        let v_inter = inter(r2, dz);
        let (want, solids) = match how {
            BooleanOp::Intersect => (v_inter, 1),
            // a larger cutting cylinder severs the smaller into two halves
            _ => (PI * r1 * r1 * len - v_inter, if dr > 0.0 { 2 } else { 1 }),
        };
        match run(&a, &b, how) {
            Ok(res) => note(&mut wrong, what, judge(&res, solids, want, 1e-6)),
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a sphere less a cylinder breaking out past its poles

/// The sphere's volume less the cylinder-sphere intersection (closed-form `y`-slice area
/// over `x in [g, x_*]` via `x = g + (x_* - g) sin^2 t`, plus the cap beyond `x_*`), with
/// `d = r + g` the cylinder's axis from the poles' axis.
fn sphere_minus_cylinder(r_sph: f64, r_cyl: f64, g: f64) -> f64 {
    let d = r_cyl + g;
    let x_star = (r_sph * r_sph - r_cyl * r_cyl + d * d) / (2.0 * d);
    let cap = PI
        * ((r_sph * r_sph * r_sph * (2.0 / 3.0))
            - (r_sph * r_sph * x_star - x_star * x_star * x_star / 3.0));
    let integrand = |t: f64| -> f64 {
        let (s, c) = (t.sin(), t.cos());
        let x = g + (x_star - g) * s * s;
        let a2 = (r_sph * r_sph - x * x).max(0.0);
        let y2 = (r_cyl * r_cyl - (x - d) * (x - d)).max(0.0);
        let (y, a) = (y2.sqrt(), a2.sqrt());
        let ratio = if a > 0.0 { (y / a).min(1.0) } else { 0.0 };
        let area = 2.0 * (y * (a2 - y2).max(0.0).sqrt() + a2 * ratio.asin());
        area * 2.0 * (x_star - g) * s * c
    };
    let n = 4000_usize;
    let h = (PI * 0.5) / (n as f64);
    let mut total = integrand(0.0) + integrand(PI * 0.5);
    for i in 1..n {
        let weight = if i % 2 == 1 { 4.0 } else { 2.0 };
        total += weight * integrand((i as f64) * h);
    }
    (4.0 / 3.0) * PI * r_sph * r_sph * r_sph - (cap + total * h / 3.0)
}

/// The cases of `issue_31831`: name, sphere radius `R`, gap `g`, pose.
type Viviani = (&'static str, f64, f64, usize);

/// The six cases of the pin's `issue_31831` matrix.
const VIVIANI_CASES: [Viviani; 6] = [
    ("R10 g=2e-5", 10.0, 2e-5, 0),
    ("R10 g=2e-5 turned", 10.0, 2e-5, 1),
    ("R10 g=2e-5 turned+far", 10.0, 2e-5, 3),
    ("R10000 g=2e-5", 10_000.0, 2e-5, 0),
    ("R10000 g=1e-4", 10_000.0, 1e-4, 0),
    ("R10000 g=2e-5 turned+far", 10_000.0, 2e-5, 3),
];

/// A sphere of radius `R` less the cylinder of radius `R/2` whose wall lies `g` past the
/// sphere's polar axis: one solid of the closed-form volume, the poles `g` (above the
/// zone) from the cylinder, for each of `cases`, its Full check run under `proofs` (the
/// mode is fixed by the caller; never switched on a failure).
fn viviani_cases(proofs: Proofs, cases: &[Viviani]) {
    let mut wrong = Vec::new();
    for &(what, r_sph, g, place) in cases {
        // far poses move both operands by `to` (the pin's pose moves its far case by 100 /
        // -200 / 50 of its own sizes; the placement is the same one for both operands)
        match viviani(r_sph, g, place) {
            Ok(res) => note(
                &mut wrong,
                what,
                judge_under(
                    &res,
                    proofs,
                    Some(1),
                    sphere_minus_cylinder(r_sph, r_sph * 0.5, g),
                    1e-6,
                ),
            ),
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    }
    no_fails(&wrong);
}

/// PF5336: the whole six-case matrix with the Full check under `Proofs::Sample` (the pin
/// samples its check of the cut beside the poles; the march's sampled span test): every case
/// one solid, Full clean, of the closed-form volume.
#[test]
fn issue_31831_viviani_cylinder_breakout_near_sphere_pole() {
    viviani_cases(Proofs::Sample, &VIVIANI_CASES);
}

/// PF5336: the five cases whose Full check is clean under `Proofs::Prove` today, checked
/// under Prove. The sixth, R10000 g=2e-5 turned+far, is
/// `issue_31831_viviani_r10000_turned_far_proved`.
#[test]
fn issue_31831_viviani_cylinder_breakout_near_sphere_pole_proved() {
    viviani_cases(Proofs::Prove, &VIVIANI_CASES[..5]);
}

/// R10000 g=2e-5 turned+far with the Full check under `Proofs::Prove`. The sphere/cylinder
/// pair's run reaches the seam nodes `2e-5` from the pole, where the sphere's `u` sweeps
/// about a quarter turn over `1e-4` mm and the Krawczyk test in the sphere's own chart does
/// not contract: the span is `Uncertified` and the pair is held `FacesCross` `AtAllowance`
/// (4.39e-4).
#[test]
#[ignore = "PF5343: the Prove arm cannot certify the R10000 g=2e-5 turned+far span beside the sphere pole in the sphere's own chart (FacesCross AtAllowance 4.39e-4)"]
fn issue_31831_viviani_r10000_turned_far_proved() {
    viviani_cases(Proofs::Prove, &VIVIANI_CASES[5..]);
}

/// The ball less the cylinder of `issue_31831_viviani_cylinder_breakout_near_sphere_pole`
/// at `R` and `g` in pose `place`.
fn viviani(r_sph: f64, g: f64, place: usize) -> Result<Brep, String> {
    let seam = 0.6131_f64;
    let pl = places()[place];
    let r_cyl = r_sph * 0.5;
    let ball = sphere(&pl.frame(O, Z, X), mm(r_sph), &doc()).unwrap().body;
    let rod = cylinder(
        &pl.frame(
            [r_cyl + g, 0.0, -1.5 * r_sph],
            Z,
            [seam.cos(), seam.sin(), 0.0],
        ),
        mm(r_cyl),
        mm(3.0 * r_sph),
        &doc(),
    )
    .unwrap()
    .body;
    run(&ball, &rod, BooleanOp::Subtract)
}

/// PF5274: the ball's face, a loop from each pole down a `2e-5` stub of its seam, round
/// both lobes of the cut and back, turned and moved `2.3e5` from the origin. Its traced
/// pcurves' parts beside the vertex `2e-5` from the pole are not enclosed at the last
/// uniform cut, so the sign of its area shows only once the adaptive halving takes them
/// (it gave up on a part not enclosed, and counted the 4288 parts of the cut against its
/// own 4096): one solid, Full clean, of the closed-form volume (the pin: one solid, check
/// clean, 2983.2866580).
#[test]
fn viviani_r10_turned_far_ball_face_decides_its_loop() {
    let res = viviani(10.0, 2e-5, 3).unwrap();
    judge(&res, 1, sphere_minus_cylinder(10.0, 5.0, 2e-5), 1e-6).unwrap();
}

/// PF5274: at `R = 1e4` the traced curve's end at the seam vertex `2e-5` from a pole stands
/// `3.7e-9` of a turn from the seam's end, which the larger speed took for a jump along the
/// pole's line (`PoleNeedsEdge`, a `Defect(Loops)`); it is the rounding of the turn read
/// `2e-5` from the axis. The subtract builds one body of the closed-form volume (the pin:
/// 3 faces, check clean).
///
/// PF5303: and its Full check is clean. The cylinder's far wall passes `2e-5` outside the
/// sphere by `(R, 0, 0)`, so the two meet there at about `sqrt(2 R g) / R = 6.3e-5` rad; the
/// check's trace of the pair, proved by the march to `4.3e-6` (the enclosures' rounding over
/// that angle), was refused for missing its `6.25e-7` bar and written instead by the dense
/// cubic, `6.7e-5` from the intersection, whose claim held the pair `FacesCross` at the
/// allowance. The proof's bar is now the larger of that bar and the run's rounding floor,
/// the Krawczyk test's radius at rounding-only residuals over that angle (`8.0e-6` and
/// `8.5e-6` on the two runs, read from the traced points before the march): the proofs
/// (`4.3e-6`, `4.6e-6`) are kept and the pair is decided clean.
#[test]
fn viviani_r10000_seam_vertex_beside_the_pole_joins() {
    let res = viviani(10_000.0, 2e-5, 0).unwrap();
    judge(
        &res,
        1,
        sphere_minus_cylinder(10_000.0, 5_000.0, 2e-5),
        1e-6,
    )
    .unwrap();
}

/// PF5322: at a gap of `1e-4` the check's trace of the sphere/cylinder pair has a 313 mm run
/// of 51,381 traced points beside the grazing contact. The march kept 1,302 of them, and
/// their spans, loose there, each split six times before keeping their looser bound: about
/// 190 units a span, where the proof's share was two units a traced point. It ran out one
/// unit short, and the dense cubic wrote the run `1.86e-5` off, holding `FacesCross` at
/// `2.86e-5`. The share now adds each kept span's refinement to the certifier's depth: the
/// run is proved (`1.85e-6`, within its rounding floor) and the Full check is clean, with the
/// closed-form volume.
#[test]
fn viviani_r10000_a_gap_of_1e4_proves_its_dense_run() {
    let res = viviani(10_000.0, 1e-4, 0).unwrap();
    judge(
        &res,
        1,
        sphere_minus_cylinder(10_000.0, 5_000.0, 1e-4),
        1e-6,
    )
    .unwrap();
}

/// PF5304: turned and moved `2.3e5` from the origin, the cut's traced sphere/cylinder edge
/// beside the grazing contact by `(R, 0, 0)` (407 spans; the faces part there by `6.3e-5`
/// rad as the edge turns `0.4` rad per mm) has its radial order certified over the whole
/// edge: the centred form's slope read from the curve's and pcurves' control hulls, not
/// the interval evaluator's jet, whose width over a piece 2.6e-4 long was 4000 times the
/// order's sine (`RadialOrder` `Exhausted` on that edge). Import clean (the face pairs are
/// the `FacesCross` row's), one solid of the closed-form volume; the pin's check is clean.
#[test]
fn viviani_r10000_turned_far_certifies_the_order_beside_the_grazing_contact() {
    let res = viviani(10_000.0, 2e-5, 3).unwrap();
    import_clean(&res, sphere_minus_cylinder(10_000.0, 5_000.0, 2e-5), 1e-6);
}

// ---------------------------------------------------------------------------------------
// a sphere about a cone's apex dipping through its base

/// A cone of base radius 30000 and height 40000 and the sphere of radius 40000.00002 about
/// its apex, dipping 2e-5 through the base plane and cutting a circle of radius about 1.26
/// at a graze of about 3e-5 rad: one solid, the sphere's sector less the dipping cap.
#[test]
fn issue_31839_sphere_nearly_tangent_to_cone_base_circle_step_nurb() {
    let (r_cone, h_cone, dip) = (30_000.0_f64, 40_000.0_f64, 0.00002_f64);
    let r_sphere = h_cone + dip;
    let cos_alpha = 4.0 / 5.0;
    let v_sector = (2.0 * PI / 3.0) * r_sphere * r_sphere * r_sphere * (1.0 - cos_alpha);
    let v_cap = (PI / 3.0) * dip * dip * (3.0 * r_sphere - dip);
    let want = v_sector - v_cap;
    let mut wrong = Vec::new();
    for pl in [places()[0], places()[1], places()[3]] {
        let what = pl.name;
        let tip = pl.point([0.0, 0.0, h_cone]);
        let cone = cone(
            &pl.frame(O, Z, X),
            [mm(r_cone), mm(0.0)],
            mm(h_cone),
            &doc(),
        )
        .unwrap()
        .body;
        let f = Frame::new(
            Point3::new(tip.x, tip.y, tip.z),
            pl.v(Vec3::new(0.0, 0.0, 1.0)),
            pl.v(Vec3::new(1.0, 0.0, 0.0)),
        )
        .unwrap();
        let ball = sphere(&f, mm(r_sphere), &doc()).unwrap().body;
        match run(&cone, &ball, BooleanOp::Intersect) {
            Ok(res) => note(&mut wrong, what, judge(&res, 1, want, 1e-9)),
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// linked tori touching along two circles

/// Torus A about z (major 30 s, minor 15 s) and torus B about the y line through
/// `(30 s, 0, 0)` (the circle of radius 15 s at `(60 s, 0, 0)` revolved): each passes
/// through the other's hole and they touch along two circles, sharing no volume. The
/// intersection is nothing, in both orders, at scales 0.01, 1 and 1000 and four poses.
#[test]
fn issue_32155_linked_tori_touching_along_two_circles_intersect_empty() {
    let mut wrong = Vec::new();
    for s in [0.01, 1.0, 1000.0] {
        for pl in places() {
            let what = format!("scale {s} {}", pl.name);
            let a = torus(&pl.frame(O, Z, X), mm(30.0 * s), mm(15.0 * s), &doc())
                .unwrap()
                .body;
            let b = torus(
                &pl.frame([30.0 * s, 0.0, 0.0], Y, X),
                mm(30.0 * s),
                mm(15.0 * s),
                &doc(),
            )
            .unwrap()
            .body;
            nothing(
                &mut wrong,
                &format!("{what} a*b"),
                run(&a, &b, BooleanOp::Intersect),
            );
            nothing(
                &mut wrong,
                &format!("{what} b*a"),
                run(&b, &a, BooleanOp::Intersect),
            );
        }
    }
    no_fails(&wrong);
}

/// The pair of `issue_32155_...` with A's seam meridian turned a quarter off the contact
/// circle `C_1` (A's frame's `x` along `y`): the same two tori, so the same answer, nothing.
/// The tubes share no volume: a point's distances from the two centre circles add up to at
/// least their distance `R = 30 s`, which is the sum of the tube radii, and equal it only on
/// the two contact circles (`scx_ssi::analytic` `linked.rs`). The pin answers nothing for
/// the pair at these scales and poses (its `issue_32155` test).
#[test]
fn issue_32155_linked_tori_with_seams_off_the_contact_intersect_empty() {
    let mut wrong = Vec::new();
    for s in [0.01, 1.0, 1000.0] {
        for pl in places() {
            let what = format!("scale {s} {}", pl.name);
            let a = torus(&pl.frame(O, Z, Y), mm(30.0 * s), mm(15.0 * s), &doc())
                .unwrap()
                .body;
            let b = torus(
                &pl.frame([30.0 * s, 0.0, 0.0], Y, X),
                mm(30.0 * s),
                mm(15.0 * s),
                &doc(),
            )
            .unwrap()
            .body;
            nothing(
                &mut wrong,
                &format!("{what} a*b"),
                run(&a, &b, BooleanOp::Intersect),
            );
            nothing(
                &mut wrong,
                &format!("{what} b*a"),
                run(&b, &a, BooleanOp::Intersect),
            );
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a hollow block cut to a shell 2e-5 thick

/// A block with a spherical void (radius `r`) intersected with the ball of radius
/// `r + 2e-5` about the same centre: the shell, one solid of volume
/// `4/3 pi dr (ro^2 + ro r + r^2)`, within 1e-3 of itself (the pin's bound) at four sizes.
#[test]
fn issue_32157_thin_spherical_shell_passes_inner_shell_check() {
    let cases: &[(&str, f64, f64, f64, [f64; 3])] = &[
        ("scale 1000 origin", 40_000.0, 10_000.0, 0.00002, O),
        (
            "scale 1000 far",
            40_000.0,
            10_000.0,
            0.00002,
            [100_000.0, -200_000.0, 50_000.0],
        ),
        ("scale 1 origin", 40.0, 10.0, 0.00002, O),
        ("scale 0.01 origin", 0.4, 0.1, 0.00002, O),
    ];
    let mut wrong = Vec::new();
    let pl = places()[0];
    for &(what, side, r, dr, shift) in cases {
        let c = [
            shift[0] + 0.5 * side,
            shift[1] + 0.5 * side,
            shift[2] + 0.5 * side,
        ];
        let cube = block(&pl.frame(shift, Z, X), [mm(side); 3], &doc())
            .unwrap()
            .body;
        let void = sphere(&pl.frame(c, Z, X), mm(r), &doc()).unwrap().body;
        let ball = sphere(&pl.frame(c, Z, X), mm(r + dr), &doc()).unwrap().body;
        let hollow = match run(&cube, &void, BooleanOp::Subtract) {
            Ok(h) => h,
            Err(e) => {
                wrong.push(format!("{what} hollow: {e}"));
                continue;
            }
        };
        let ro = r + dr;
        let want = (4.0 / 3.0) * PI * dr * (ro * ro + ro * r + r * r);
        match run(&hollow, &ball, BooleanOp::Intersect) {
            Ok(res) => note(&mut wrong, what, judge(&res, 1, want, 1e-3)),
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a torus cut a hair off its seam meridian plane

/// The torus (R 30000, r 8000) less the half-space `y > g`, `g` from -1e-4 to 3e-3 and at
/// three poses: Full clean, one solid of volume `pi^2 R r^2 + 2 pi r^2 g` (the half torus
/// and the two near-meridian slices; the quadratic correction is under 1e-13), and exactly
/// two planar faces, each on `y = g` (not collapsed onto the seam's plane `y = 0`).
#[test]
#[ignore = "PF5217: turned poses refused LoopSense, the check refuses SSI at the seam"]
fn issue_32272_torus_cut_near_seam_meridian_at_scale_1000() {
    let (big, small, half) = (30_000.0_f64, 8_000.0_f64, 46_000.0_f64);
    let mut wrong = Vec::new();
    let mut one = |pl: Place, big: f64, small: f64, half: f64, g: f64, what: String| {
        let ring = torus(&pl.frame(O, Z, X), mm(big), mm(small), &doc())
            .unwrap()
            .body;
        let cutter = block(
            &pl.frame([-half, g, -half], Z, X),
            [mm(2.0 * half), mm(half - g), mm(2.0 * half)],
            &doc(),
        )
        .unwrap()
        .body;
        let want = PI * PI * big * small * small + 2.0 * PI * small * small * g;
        match run(&ring, &cutter, BooleanOp::Subtract) {
            Ok(res) => {
                note(&mut wrong, &what, judge(&res, 1, want, 1e-9));
                // every planar face lies on y = g of the placed frame
                let (o, y) = (pl.point(O), pl.v(Vec3::new(0.0, 1.0, 0.0)));
                let mut planes = 0;
                for f in res.faces() {
                    if let Surface::Plane(p) = f.surface() {
                        planes += 1;
                        let at = p.frame().origin();
                        let d = (at.x - o.x) * y.x + (at.y - o.y) * y.y + (at.z - o.z) * y.z;
                        if (d - g).abs() > 1e-6 {
                            wrong.push(format!("{what}: a planar face on y = {d}, not {g}"));
                        }
                    }
                }
                if planes != 2 {
                    wrong.push(format!("{what}: {planes} planar faces, two wanted"));
                }
            }
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    };
    for g in [-1e-4, -2e-5, 0.0, 2e-5, 1e-4, 2e-4, 5e-4, 1e-3, 3e-3] {
        one(places()[0], big, small, half, g, format!("origin g={g}"));
    }
    for pl in &places()[1..] {
        for g in [-2e-5, 2e-5, 1e-4] {
            one(*pl, big, small, half, g, format!("{} g={g}", pl.name));
        }
    }
    for s in [1.0, 0.01] {
        for g in [-2e-5, 2e-5] {
            one(
                places()[0],
                30.0 * s,
                8.0 * s,
                46.0 * s,
                g,
                format!("scale {s} g={g}"),
            );
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// the cylinder and the torus that touch at its top

/// #30925: the cylinder (radius 2.5, 27.5 along y from `(5, 0, 10)`) and the torus (centre
/// `(15, 10, 7.5)` about z, radii 10 and 5) touching at `(5, 10, 12.5)`: the common part's
/// volume against the 1D slice integral over the cylinder's heights `z = 10 + 2.5 sin a`
/// (the annulus of the torus at that height cut by the cylinder's chord, by the closed
/// form of the integral of `sqrt(R^2 - x^2)`), the union by inclusion-exclusion, the cut by
/// difference; the seam at 0.6131 from -x and at -x.
#[test]
fn cylinder_cut_by_top_tangent_torus_satisfies_volume_identities() {
    let cap_area = |r: f64, x_lo: f64, x_hi: f64, y_max: f64| -> f64 {
        let x_hi = x_hi.min(r);
        if r <= 0.0 || x_lo >= x_hi {
            return 0.0;
        }
        let x_flat = (r * r - y_max * y_max).max(0.0).sqrt();
        let mut area = 0.0;
        if x_lo < x_flat {
            area += (x_hi.min(x_flat) - x_lo) * y_max;
        }
        let lo = x_lo.max(x_flat);
        if lo < x_hi {
            let anti = |x: f64| {
                let xc = x.clamp(-r, r);
                0.5 * (xc * (r * r - xc * xc).max(0.0).sqrt() + r * r * (xc / r).asin())
            };
            area += anti(x_hi) - anti(lo);
        }
        area
    };
    let v_a = PI * 2.5 * 2.5 * 27.5;
    let v_b = 2.0 * PI * PI * 10.0 * 25.0;
    let n = 4_000usize;
    let da = PI / n as f64;
    let v_inter: f64 = (0..n)
        .map(|i| {
            let a = -FRAC_PI_2 + (i as f64 + 0.5) * da;
            let ca = a.cos();
            let z = 10.0 + 2.5 * a.sin();
            let dz = z - 7.5;
            let hr = (25.0 - dz * dz).max(0.0).sqrt();
            let (r_lo, r_hi) = (10.0 - hr, 10.0 + hr);
            let w = 2.5 * ca;
            let (dx_lo, dx_hi) = (10.0 - w, 10.0 + w);
            let slice = cap_area(r_hi, dx_lo, dx_hi, 10.0) - cap_area(r_lo, dx_lo, dx_hi, 10.0)
                + cap_area(r_hi, dx_lo, dx_hi, 17.5)
                - cap_area(r_lo, dx_lo, dx_hi, 17.5);
            slice * (2.5 * ca) * da
        })
        .sum();
    let pl = places()[0];
    let ring = torus(
        &pl.frame([15.0, 10.0, 7.5], Z, X),
        mm(10.0),
        mm(5.0),
        &doc(),
    )
    .unwrap()
    .body;
    let mut wrong = Vec::new();
    for seam in [0.6131_f64, 0.0] {
        let x = [-seam.cos(), 0.0, seam.sin()];
        let rod = cylinder(&pl.frame([5.0, 0.0, 10.0], Y, x), mm(2.5), mm(27.5), &doc())
            .unwrap()
            .body;
        let what = format!("seam {seam}");
        // the common part (one solid) and the union; the cut's two pieces are `sc_d6_cuts`
        match run(&rod, &ring, BooleanOp::Intersect) {
            Ok(c) => {
                let v = volume(&c);
                if (v - v_inter).abs() > 1e-6 * v_a {
                    wrong.push(format!("{what} common: {v} against {v_inter}"));
                }
            }
            Err(e) => wrong.push(format!("{what} common: {e}")),
        }
        match run(&rod, &ring, BooleanOp::Union) {
            Ok(u) => {
                let v = volume(&u);
                if (v - (v_a + v_b - v_inter)).abs() > 1e-6 * v_b {
                    wrong.push(format!("{what} union: {v} against {}", v_a + v_b - v_inter));
                }
            }
            Err(e) => wrong.push(format!("{what} union: {e}")),
        }
        match run(&rod, &ring, BooleanOp::Subtract) {
            Ok(c) => {
                let v = volume(&c);
                if (v - (v_a - v_inter)).abs() > 1e-6 * v_a {
                    wrong.push(format!("{what} cut: {v} against {}", v_a - v_inter));
                }
            }
            Err(e) => wrong.push(format!("{what} cut: {e}")),
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a ball whose pole lies on a post's wall

/// The area two circles of radii `r` and `rho`, `c` between their centres, share.
fn lens(r: f64, rho: f64, c: f64) -> f64 {
    if rho <= 0.0 || c >= r + rho {
        return 0.0;
    }
    if c <= (r - rho).abs() {
        return PI * r.min(rho).powi(2);
    }
    let a1 = ((c * c + r * r - rho * rho) / (2.0 * c * r))
        .clamp(-1.0, 1.0)
        .acos();
    let a2 = ((c * c + rho * rho - r * r) / (2.0 * c * rho))
        .clamp(-1.0, 1.0)
        .acos();
    let k = ((-c + r + rho) * (c + r - rho) * (c - r + rho) * (c + r + rho))
        .max(0.0)
        .sqrt();
    r * r * a1 + rho * rho * a2 - 0.5 * k
}

/// `f` over `[a, b]` by tanh-sinh quadrature at step `h` (endpoint singularities included).
fn tanh_sinh(f: impl Fn(f64) -> f64, a: f64, b: f64, h: f64) -> f64 {
    let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
    let mut sum = 0.0;
    for k in 0..10_000 {
        let t = f64::from(k) * h;
        let u = PI / 2.0 * t.sinh();
        let (x, w) = (u.tanh(), PI / 2.0 * t.cosh() / u.cosh().powi(2));
        if w < 1e-300 || 1.0 - x < 1e-17 {
            break;
        }
        sum += w * f(mid + half * x);
        if k > 0 {
            sum += w * f(mid - half * x);
        }
    }
    sum * h * half
}

/// The volume the radius `big` ball about (0, ±`r`, `z`) shares with the radius `r` post about
/// the z axis from z = 0 to `h`: the lens areas of the ball's section and the post's circle,
/// whose centres are `r` apart, integrated over z between the heights where the ball begins and
/// ends (its poles) and where its section's radius is the post's diameter.
fn ball_on_wall_inside(r: f64, h: f64, big: f64, z: f64) -> f64 {
    let wide = (big * big - 4.0 * r * r).max(0.0).sqrt();
    let cuts = [z - big, z - wide, z + wide, z + big].map(|c| c.clamp(0.0, h));
    cuts.windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| {
            let section = |at: f64| (big * big - (at - z) * (at - z)).max(0.0).sqrt();
            tanh_sinh(|at| lens(r, section(at), r), w[0], w[1], 1.0 / 64.0)
        })
        .sum()
}

/// The cases of the radius `r` post of height `h` about the z axis (its seam 0.6131 past +x,
/// as SolidCraft makes a cylinder) and the radius `big` ball about (0, `y`, `big` + 1), for
/// each of `ops` (with `true`, the ball first) that do not give a Full clean solid of the
/// closed-form volume within 1e-9 relative.
fn ball_on_wall_failures(
    r: f64,
    h: f64,
    big: f64,
    y: f64,
    ops: &[(BooleanOp, bool)],
) -> Vec<String> {
    let z = big + 1.0;
    let pl = places()[0];
    let seam = 0.6131_f64;
    let post = || {
        cylinder(
            &pl.frame(O, Z, [seam.cos(), seam.sin(), 0.0]),
            mm(r),
            mm(h),
            &doc(),
        )
        .unwrap()
        .body
    };
    let ball = || {
        sphere(&pl.frame([0.0, y, z], Z, X), mm(big), &doc())
            .unwrap()
            .body
    };
    let shared = ball_on_wall_inside(r, h, big, z);
    let (post_volume, ball_volume) = (PI * r * r * h, 4.0 / 3.0 * PI * big * big * big);
    let mut wrong = Vec::new();
    for &(how, ball_first) in ops {
        let (a, b) = if ball_first {
            (ball(), post())
        } else {
            (post(), ball())
        };
        let want = match how {
            BooleanOp::Union => post_volume + ball_volume - shared,
            BooleanOp::Intersect => shared,
            BooleanOp::Subtract if ball_first => ball_volume - shared,
            BooleanOp::Subtract => post_volume - shared,
        };
        let what = format!("post r {r} h {h}, ball r {big} at y {y}, {how:?} {ball_first}");
        match run(&a, &b, how) {
            Ok(res) => note(&mut wrong, &what, judge_of(&res, None, want, 1e-9)),
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    }
    wrong
}

/// #31802: a ball joined to a round post whose wall runs through the ball's lower pole,
/// square to the line between their axes, so along the ball's seam there. The last few
/// thousandths of a millimetre of the curve where they meet lie within tolerance of the
/// seam. A Full clean solid of the closed-form volume at the pin's 24 sizes (its counts of
/// faces, edges and vertices follow where the ball's own seam lies and are not asserted).
#[test]
fn a_ball_whose_pole_lies_on_a_posts_wall_joins_it_at_every_size() {
    let mut wrong = Vec::new();
    for (big, r) in [
        (3.0, 1.0),
        (3.0, 1.5),
        (3.0, 2.0),
        (3.0, 2.5),
        (4.0, 1.0),
        (4.0, 1.5),
        (4.0, 2.0),
        (4.0, 2.5),
        (4.0, 3.0),
        (5.0, 1.0),
        (5.0, 1.5),
        (5.0, 2.0),
        (5.0, 2.5),
        (5.0, 3.0),
        (6.0, 1.0),
        (6.0, 1.5),
        (6.0, 2.0),
        (6.0, 2.5),
        (6.0, 3.0),
        (8.0, 1.0),
        (8.0, 1.5),
        (8.0, 2.0),
        (8.0, 2.5),
        (8.0, 3.0),
    ] {
        wrong.extend(ball_on_wall_failures(
            r,
            5.0,
            big,
            r,
            &[(BooleanOp::Union, false)],
        ));
    }
    no_fails(&wrong);
}

/// The post and ball of #31802 on either side of the post, the wall running through one pole
/// or (the taller post) through both: joined, cut and intersected, each either way round.
#[test]
fn a_ball_with_one_or_both_poles_on_a_posts_wall_is_joined_cut_and_intersected() {
    let ops = [
        (BooleanOp::Union, false),
        (BooleanOp::Union, true),
        (BooleanOp::Subtract, false),
        (BooleanOp::Subtract, true),
        (BooleanOp::Intersect, false),
        (BooleanOp::Intersect, true),
    ];
    let mut wrong = Vec::new();
    for (r, big) in [(2.0, 5.0), (2.5, 4.0), (1.5, 8.0)] {
        for h in [big, 2.0 * big + 2.0] {
            for y in [r, -r] {
                wrong.extend(ball_on_wall_failures(r, h, big, y, &ops));
            }
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a ring joined to a domed floor with holes tangent to its bore

fn upright(pl: &Place, base: [f64; 3], seam: f64, r: f64, h: f64) -> Brep {
    cylinder(
        &pl.frame(base, Z, [seam.cos(), seam.sin(), 0.0]),
        mm(r),
        mm(h),
        &doc(),
    )
    .unwrap()
    .body
}

/// solidcore#3651: the floor between two radius 120 spheres 2 apart (a vertical translate),
/// inside a radius 40 cylinder, with three radius 8 holes at 30 from the axis (each reaching
/// to 38), joined to the ring `38 <= r <= 40` from z = -1.5 up 3.5. The bore (radius 38) meets
/// the underside of the dome in a full circle and each hole touches that circle at one point;
/// turning the lower sphere's seam to -6, -3 and -10 degrees (between the contacts) used to
/// lose the arc from the preceding contact to the seam. The floor has `2 pi (40^2 - 3 8^2) / 2`
/// of volume (columns 2 tall), the ring adds what lies below the lower sphere:
/// `integral 2 pi r (1.5 + c + h(r)) dr` over `[38, 40]`, `c` the lower centre's height and
/// `h(r) = sqrt(120^2 - r^2)`. One solid; the pin's face, edge and vertex counts follow the
/// seam and are not asserted.
#[test]
#[ignore = "PF5219: refused Unsupported Nurbs AfterFoot"]
fn a_ring_joins_a_domed_floor_with_holes_tangent_to_the_bore() {
    let pl = places()[0];
    let height = |r: f64| (120.0_f64 * 120.0 - r * r).sqrt();
    let centre = -height(40.0);
    let floor_volume = PI * (40.0 * 40.0 - 3.0 * 8.0 * 8.0) * 2.0;
    let added = PI * (40.0 * 40.0 - 38.0 * 38.0) * (1.5 + centre)
        + 2.0 * PI / 3.0 * (height(38.0).powi(3) - height(40.0).powi(3));
    let mut wrong = Vec::new();
    for seam in [-6.0_f64, -3.0, -10.0] {
        let what = format!("seam {seam}");
        let turn = seam.to_radians();
        let upper = sphere(&pl.frame([0.0, 0.0, centre + 2.0], Z, X), mm(120.0), &doc())
            .unwrap()
            .body;
        let lower = sphere(
            &pl.frame([0.0, 0.0, centre], Z, [turn.cos(), turn.sin(), 0.0]),
            mm(120.0),
            &doc(),
        )
        .unwrap()
        .body;
        let build = || -> Result<Brep, String> {
            let cap = run(
                &upright(&pl, [0.0, 0.0, -1.0], 0.0, 40.0, 30.0),
                &upper,
                BooleanOp::Intersect,
            )?;
            let mut floor = run(&cap, &lower, BooleanOp::Subtract)?;
            for i in 0..3 {
                let angle = f64::from(i) * 2.0 * PI / 3.0;
                let base = [30.0 * angle.cos(), 30.0 * angle.sin(), -5.0];
                let hole = upright(&pl, base, angle + 0.6131, 8.0, 40.0);
                floor = run(&floor, &hole, BooleanOp::Subtract)?;
            }
            let ring = run(
                &upright(&pl, [0.0, 0.0, -1.5], 0.0, 40.0, 3.5),
                &upright(&pl, [0.0, 0.0, -2.5], 0.0, 38.0, 5.5),
                BooleanOp::Subtract,
            )?;
            run(&floor, &ring, BooleanOp::Union)
        };
        match build() {
            Ok(joined) => note(
                &mut wrong,
                &what,
                judge(&joined, 1, floor_volume + added, 1e-9),
            ),
            Err(e) => wrong.push(format!("{what}: {e}")),
        }
    }
    no_fails(&wrong);
}

// ---------------------------------------------------------------------------------------
// a torus cut a hair inside its seam's tangency

/// A torus (major 20000, minor 12000.00002) less the radius 40000, 40000 tall cylinder
/// standing on its centre along (0.6, 0, 0.8). The cylinder's base plane `0.6 x + 0.8 z = 0`
/// passes 12000 from the centre of the torus's seam meridian circle, 2e-5 inside the tube, so
/// the seam crosses it twice, 1.39 apart, at 5.8e-5 rad (the curve/surface solve called the
/// two crossings one and kept one, leaving the curve through the other open). The cylinder
/// holds all of the torus on its side of the plane and the plane passes through the centre,
/// where `p -> -p` maps each side onto the other: half the torus is left,
/// `pi^2 R r^2 = 28424460769885.555`, one Full clean solid with a vertex at each crossing,
/// its Full check run under `proofs` (the mode is fixed by the caller; never switched on a
/// failure).
fn torus_cut_half(proofs: Proofs) {
    let pl = places()[0];
    let ring = torus(&pl.frame(O, Z, X), mm(20000.0), mm(12000.00002), &doc())
        .unwrap()
        .body;
    // z onto the axis (0.6, 0, 0.8), x onto (0.8, 0, -0.6): a turn about y
    let tool = cylinder(
        &pl.frame(O, [0.6, 0.0, 0.8], [0.8, 0.0, -0.6]),
        mm(40000.0),
        mm(40000.0),
        &doc(),
    )
    .unwrap()
    .body;
    let want = 28_424_460_769_885.555;
    let mut wrong = Vec::new();
    match run(&ring, &tool, BooleanOp::Subtract) {
        Ok(d) => {
            note(
                &mut wrong,
                "cut",
                judge_under(&d, proofs, Some(1), want, 1e-9),
            );
            // h = sqrt(12000.00002^2 - 12000^2) = 0.69282032331622605 either side of the plane's
            // foot (12800, 0, -9600) along (0.8, 0, -0.6)
            for p in [
                Point3::new(12_799.445_743_741_347, 0.0, -9_599.584_307_806_01),
                Point3::new(12_800.554_256_258_653, 0.0, -9_600.415_692_193_99),
            ] {
                if !d.vertices().any(|v| v.point().distance(p) <= 1e-5) {
                    wrong.push(format!(
                        "no vertex within 1e-5 of the seam's crossing {p:?}"
                    ));
                }
            }
        }
        Err(e) => wrong.push(format!("cut: {e}")),
    }
    no_fails(&wrong);
}

/// PF5337: the torus cut with its Full check under `Proofs::Sample` (the pin samples its
/// check of the plane/torus traces beside the seam's crossings; the march's sampled span
/// test): one solid, Full clean, half the torus, a vertex at each crossing.
#[test]
fn a_torus_cut_a_hair_inside_its_seams_tangency_keeps_its_half() {
    torus_cut_half(Proofs::Sample);
}

/// The torus cut with its Full check under `Proofs::Prove`. The six plane/torus check traces
/// are proved (bounds 8.0e-6..9.7e-6) but their claims (2.4e-5..2.9e-5) exceed the 1e-5
/// allowance, and beside the two crossing vertices (5.8e-5 rad graze) the traces part from
/// the shared edges by up to 1.4e-6, so the shared-edge follow cannot take them: the pair is
/// held `FacesCross` `AtAllowance` (upper 5.31e-5), after about 9 min.
#[test]
#[ignore = "L row pending (PF5337 hand-back): the Prove check holds the torus/plane pair FacesCross AtAllowance beside the seam crossings"]
fn a_torus_cut_a_hair_inside_its_seams_tangency_keeps_its_half_proved() {
    torus_cut_half(Proofs::Prove);
}

/// PF5304: the cut of `a_torus_cut_a_hair_inside_its_seams_tangency_keeps_its_half`, whose
/// traced plane/torus edges (758 to 1,511 spans) leave their vertices at the seam's
/// crossings with the faces `5.8e-5` rad apart, has the radial order of each certified over
/// the whole edge (three were `RadialOrder` `Exhausted`, the centred form's slope taken from
/// the interval evaluator's jet; see
/// `viviani_r10000_turned_far_certifies_the_order_beside_the_grazing_contact`). Import
/// clean, half the torus, `pi^2 R r^2`; the pin's check (All) is clean too.
#[test]
fn a_torus_cut_a_hair_inside_its_seams_tangency_certifies_its_radial_order() {
    let pl = places()[0];
    let ring = torus(&pl.frame(O, Z, X), mm(20000.0), mm(12000.00002), &doc())
        .unwrap()
        .body;
    let tool = cylinder(
        &pl.frame(O, [0.6, 0.0, 0.8], [0.8, 0.0, -0.6]),
        mm(40000.0),
        mm(40000.0),
        &doc(),
    )
    .unwrap()
    .body;
    let cut = run(&ring, &tool, BooleanOp::Subtract).unwrap();
    import_clean(&cut, 28_424_460_769_885.555, 1e-9);
}
