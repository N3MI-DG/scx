// Written for solidcorex. Apache-2.0.
//! Booleans from the pin's repin-c18 range (6b3886e7c2), ported as geometry checks: each
//! result passes the contract (Full check), has the pin's solid count and its closed-form
//! volume.
//!
//! - #34342 (`cone_united_with_tangent_rod_cut_keeps_both_solids`): a cone frustum and a rod
//!   lying on it along a ruling, united, then cut by a box above a height.
//! - #32373 (`a_hole_whose_wall_dips_a_hair_into_a_crossing_hole_cuts_as_touching`): a hole
//!   whose wall dips a hair into a crossing hole; and
//!   (`a_cylinder_cut_along_a_pocket_wall_leaning_a_hair_into_it_at_a_fillet_is_valid`) a
//!   cylinder cut along a pocket wall that leans a hair off it into a fillet.

#![allow(
    clippy::disallowed_methods, // the closed forms and the operands' frames; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// `a o b`, checked by the contract with `contacts` (two solids touching along an edge share
/// it as four fins in radial order: [`scx_check::Contacts::Radial`]).
fn op_with(
    a: &Brep,
    b: &Brep,
    o: BooleanOp,
    contacts: scx_check::Contacts,
) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, o, &mut cx)
        .map_err(|e| format!("{o:?}: {e:?}"))?
        .body;
    scx_check::contract(&body, &mut cx, contacts).map_err(|e| format!("{o:?} contract: {e:?}"))?;
    Ok(body)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    op_with(a, b, o, scx_check::Contacts::Refused)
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

fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// A block from `corner` of `size`, axis-aligned.
fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let f = frame(
        Point3::new(corner[0], corner[1], corner[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    made::block(&f, size.map(mm), &Document::default())
        .unwrap()
        .body
}

/// #34342 (#34101): the frustum from radius 4 at z = 0 to 1 at z = 6, and a rod of radius 1
/// and length 3 lying on it along the ruling through (0, 4, 0) (its axis one radius off the
/// ruling, along the cone's outward normal there), united into two solids touching along the
/// ruling: 42π + 3π. Cut by the box above z = 3 or z = 2, the part below keeps the frustum to
/// radius 2.5 (32.25π) or 3 (24.6667π) and the rod's part below the plane (1.354101966π or
/// 0.258940202π, the pin's reckoning of its slices); an intersection keeps the rest. Each
/// result is two solids that only touch. The rod turned -1e-5 about the ruling (crossing the
/// cone's face at that angle) has the same result.
#[test]
fn a_cone_and_a_rod_touching_along_a_ruling_cut_keep_both_solids() {
    let doc = Document::default();
    let s5 = 5.0_f64.sqrt();
    // up the ruling, the cone's outward normal there, and x: a right-handed x, n, d
    let d = Vec3::new(0.0, -1.0 / s5, 2.0 / s5);
    let n0 = Vec3::new(0.0, 2.0 / s5, 1.0 / s5);
    let p0 = Point3::new(0.0, 4.0, 0.0) + d * 1.5;
    let union = |turn: f64| -> Result<Brep, String> {
        let (s, c) = turn.sin_cos();
        let x = Vec3::new(c, s * n0.y, s * n0.z);
        let n = Vec3::new(-s, c * n0.y, c * n0.z);
        let cone = made::cone(
            &frame(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            [mm(4.0), mm(1.0)],
            mm(6.0),
            &doc,
        )
        .unwrap()
        .body;
        let rod = made::cylinder(&frame(p0 + n, d, x), mm(1.0), mm(3.0), &doc)
            .unwrap()
            .body;
        let u = op_with(&cone, &rod, BooleanOp::Union, scx_check::Contacts::Radial)?;
        let v = volume(&u);
        if (v - 45.0 * PI).abs() > 1e-7 * 45.0 * PI {
            return Err(format!("union volume {} pi", v / PI));
        }
        Ok(u)
    };
    let mut failures = Vec::new();
    for turn in [0.0, -1e-5] {
        let u = match union(turn) {
            Ok(u) => u,
            Err(e) => {
                failures.push(format!("turn {turn} union: {e}"));
                continue;
            }
        };
        for (z_cut, below) in [(3.0, 33.604_101_966 * PI), (2.0, 24.925_606_869 * PI)] {
            for (o, want) in [
                (BooleanOp::Subtract, below),
                (BooleanOp::Intersect, 45.0 * PI - below),
            ] {
                let at = format!("turn {turn} z >= {z_cut} {o:?}");
                let cutter = block([-10.0, -10.0, z_cut], [20.0, 20.0, 10.0]);
                match op_with(&u, &cutter, o, scx_check::Contacts::Radial) {
                    Ok(cut) => {
                        let v = volume(&cut);
                        let lumps = cut.lumps().count();
                        if (v - want).abs() > 1e-6 * want || lumps != 2 {
                            failures.push(format!(
                                "{at}: {lumps} solids, {} pi, want {} pi",
                                v / PI,
                                want / PI
                            ));
                        }
                    }
                    Err(e) => failures.push(format!("{at}: {e}")),
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// #32373 (SolidCraft #31988): a block 25 x 20.9 x 10 less a hole of radius 2.5 along z,
/// then less a hole of radius 1 along y whose axis is 3.5 - ε from the first's, so its wall
/// dips ε into the first hole across their common perpendicular. Up to the contact tolerance
/// the walls touch at one point: each cut is one solid, the block less both holes (what they
/// share is under 1e-9 mm³), within the pin's 1e-7.
#[test]
fn a_hole_whose_wall_dips_a_hair_into_a_crossing_hole_cuts_as_touching() {
    let doc = Document::default();
    let (r, s) = (2.5, 1.0);
    let want = 25.0 * 20.9 * 10.0 - PI * r * r * 10.0 - PI * s * s * 20.9;
    let mut failures = Vec::new();
    for eps in [-1e-7, 1e-7, 2e-6, 1e-5] {
        let plate = block([0.0, -10.45, 0.0], [25.0, 20.9, 10.0]);
        let along_z = made::cylinder(
            &frame(
                Point3::new(12.5, 0.0, -1.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            mm(r),
            mm(12.0),
            &doc,
        )
        .unwrap()
        .body;
        let along_y = made::cylinder(
            &frame(
                Point3::new(12.5 + r + s - eps, -11.45, 5.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            mm(s),
            mm(22.9),
            &doc,
        )
        .unwrap()
        .body;
        let cut = op(&plate, &along_z, BooleanOp::Subtract)
            .and_then(|first| op(&first, &along_y, BooleanOp::Subtract));
        match cut {
            Ok(cut) => {
                let v = volume(&cut);
                let lumps = cut.lumps().count();
                if (v - want).abs() > 1e-7 * want || lumps != 1 {
                    failures.push(format!(
                        "eps {eps}: {lumps} solids, volume {v}, want {want}"
                    ));
                }
            }
            Err(e) => failures.push(format!("eps {eps}: {e}")),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Twice the signed area of the polygon through `p`.
fn twice_area(p: &[(f64, f64)]) -> f64 {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&(ax, ay), &(bx, by))| ax * by - bx * ay)
        .sum()
}

/// #32373 (SolidCraft #31988): a 30 x 30 block along z with a through pocket, one of whose
/// walls a cylinder of radius 7.55 about -y runs along, cut 22.5 long from y = 16 (its seam at
/// 0.6131 rad, as SolidCraft builds it). The wall leans off the cylinder's side by `lean` over
/// its length and turns into a fillet tangent to it at one end.
///
/// - 100 long, the cylinder through z = 25: the wall from (-r, -2) to (-r + lean, 2), a
///   fillet of radius 1 into the pocket's top at y = 3, its other sides x = -11 and y = -2.
/// - 400 long, the cylinder through z = 175: the pocket on +x, the wall from (r - lean, -2.4)
///   to (r, 2.4), a fillet of radius 0.5 (135° to 180°) and two lines back to the foot.
///
/// Up to the contact tolerance the plane holds the generator: each cut is one solid, the
/// block less the pocket's prism and the 21.5 of the cylinder inside the block (the sliver
/// past the wall is under 4e-8 mm³), within 1e-6 (the pin's).
#[test]
fn a_cylinder_cut_along_a_pocket_wall_leaning_a_hair_into_it_at_a_fillet_is_valid() {
    let doc = Document::default();
    let r = 7.55;
    let p = Point2::new;
    let line = |a: Point2, b: Point2| Segment::line(a, b);
    let square = || {
        vec![
            line(p(-15.0, -15.0), p(15.0, -15.0)),
            line(p(15.0, -15.0), p(15.0, 15.0)),
            line(p(15.0, 15.0), p(-15.0, 15.0)),
            line(p(-15.0, 15.0), p(-15.0, -15.0)),
        ]
    };
    let prism = |pocket: Vec<Segment>, half: f64| {
        let region = Region::new(square(), vec![pocket], doc.resolution()).unwrap();
        made::extrude(&region, &Frame::WORLD, Span::new(mm(-half), mm(half)), &doc)
            .unwrap()
            .body
    };
    let seam = 0.6131_f64;
    let tool = |z: f64| {
        let f = frame(
            Point3::new(0.0, 16.0, z),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(seam.cos(), 0.0, seam.sin()),
        );
        made::cylinder(&f, mm(r), mm(22.5), &doc).unwrap().body
    };
    let bore = PI * r * r * 21.5;
    let one_cut = |block: &Brep, tool: &Brep, want: f64| -> Result<(), String> {
        let cut = op(block, tool, BooleanOp::Subtract)?;
        let (v, lumps) = (volume(&cut), cut.lumps().count());
        if lumps != 1 || (v - want).abs() > 1e-6 * want {
            return Err(format!("{lumps} solids, volume {v}, want {want}"));
        }
        Ok(())
    };
    let mut failures = Vec::new();
    for lean in [0.0, 2e-6] {
        let (x0, cx) = (-r + lean, -r + lean - 1.0);
        let pocket = vec![
            line(p(-r, -2.0), p(-11.0, -2.0)),
            line(p(-11.0, -2.0), p(-11.0, 3.0)),
            line(p(-11.0, 3.0), p(cx, 3.0)),
            Segment::arc(p(cx, 2.0), p(cx, 3.0), p(x0, 2.0), Sense::Reversed),
            line(p(x0, 2.0), p(-r, -2.0)),
        ];
        let area = twice_area(&[
            (-11.0, -2.0),
            (-r, -2.0),
            (x0, 2.0),
            (cx, 3.0),
            (-11.0, 3.0),
        ]) / 2.0
            + (PI / 4.0 - 0.5);
        let want = 30.0 * 30.0 * 100.0 - 100.0 * area - bore;
        if let Err(e) = one_cut(&prism(pocket, 50.0), &tool(25.0), want) {
            failures.push(format!("fillet end, lean {lean}: {e}"));
        }
    }
    for lean in [0.0, 6e-7] {
        let (c, rf) = ((r + 0.5, 2.4), 0.5);
        let h = rf * core::f64::consts::FRAC_1_SQRT_2;
        let corner = (c.0 - h, c.1 + h);
        let (foot, apex) = ((r - lean, -2.4), (8.15, 3.2071));
        let pocket = vec![
            Segment::arc(
                p(c.0, c.1),
                p(r, 2.4),
                p(corner.0, corner.1),
                Sense::Reversed,
            ),
            line(p(corner.0, corner.1), p(apex.0, apex.1)),
            line(p(apex.0, apex.1), p(foot.0, foot.1)),
            line(p(foot.0, foot.1), p(r, 2.4)),
        ];
        let segment = rf * rf * (PI / 4.0 - core::f64::consts::FRAC_1_SQRT_2) / 2.0;
        let area = twice_area(&[(r, 2.4), foot, apex, corner]) / 2.0 + segment;
        let want = 30.0 * 30.0 * 400.0 - 400.0 * area - bore;
        if let Err(e) = one_cut(&prism(pocket, 200.0), &tool(175.0), want) {
            failures.push(format!("far end, lean {lean}: {e}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
