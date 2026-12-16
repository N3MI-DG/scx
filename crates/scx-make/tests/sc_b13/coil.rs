// Written for solidcorex. Apache-2.0.
//! SolidCraft's `solid.coil` tests (`crates/engine/src/cmd/features_more_tests.rs`) as
//! [`screw`] sweeps: the coil's sketch is the region in its plane, its axis the screw's.
//! Truths: Pappus for a screw, `V = 2 pi n A r_c`, for a profile in a plane through the
//! axis; Cavalieri, `V = A h`, for one across the axis (a twisted extrusion); a disc square to
//! the helix sweeps `pi r^2` times the helix's length.

use core::f64::consts::{PI, TAU};

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_make::{Screw, ScrewAxis, ScrewFaces, screw};
use scx_planar::Region;
use scx_surface::Surface;

use super::{
    circle, clean, cylinder, frame, op, p3, rect, region, rel, v3, volume, with_cx, xy, xz, yz,
};

fn motion(pitch: f64, turns: f64) -> Screw {
    Screw {
        pitch,
        turns,
        law: Vec::new(),
    }
}

fn coil(
    r: &Region,
    plane: &scx_num::frame::Frame,
    axis: ScrewAxis,
    m: &Screw,
) -> scx_make::Made<ScrewFaces> {
    with_cx(|cx| screw(r, plane, axis, m, cx)).unwrap_or_else(|e| panic!("coil: {e:?}"))
}

fn z_axis() -> ScrewAxis {
    ScrewAxis {
        origin: p3(0.0, 0.0, 0.0),
        direction: v3(0.0, 0.0, 1.0),
    }
}

/// SolidCraft `coil_from_a_sketch_profile_sweeps_its_plane`
/// (`crates/engine/src/cmd/features_more_tests.rs`): a 1 x 1 square on YZ, 10..11 from the Z
/// axis, 3 turns at pitch 8. Pappus for a screw sweep, `V = 2 pi n A r_c`; the box runs from
/// the square's foot, z = -0.5, to its top three pitches up, 24.5.
#[test]
fn coil_from_a_sketch_profile_sweeps_its_plane() {
    let r = region(rect([10.0, -0.5], [11.0, 0.5]), vec![]);
    let m = coil(&r, &yz(), z_axis(), &motion(8.0, 3.0));
    clean(&m.body, "coil");
    let v = volume(&m.body);
    assert!(rel(v, 2.0 * PI * 3.0 * 1.0 * 10.5) < 1e-9, "{v}");
    let [lo, hi] = super::bbox(&m.body);
    assert!(
        (lo[2] + 0.5).abs() < 1e-6 && (hi[2] - 24.5).abs() < 1e-6,
        "{lo:?} {hi:?}"
    );
}

/// SolidCraft `coil_profile_plane_on_xy_about_axis_x_is_a_coil`
/// (`crates/engine/src/cmd/features_more_tests.rs`): XY holds the X axis; the square runs
/// -0.5..0.5 along it and 10..11 out from it: `V = 2 pi 3 (1) 10.5`.
#[test]
fn coil_profile_plane_on_xy_about_axis_x_is_a_coil() {
    let r = region(rect([-0.5, 10.0], [0.5, 11.0]), vec![]);
    let axis = ScrewAxis {
        origin: p3(0.0, 0.0, 0.0),
        direction: v3(1.0, 0.0, 0.0),
    };
    let m = coil(&r, &xy(), axis, &motion(8.0, 3.0));
    clean(&m.body, "coil about x");
    let v = volume(&m.body);
    assert!(rel(v, 2.0 * PI * 3.0 * 1.0 * 10.5) < 1e-9, "{v}");
}

/// SolidCraft `coil_profile_plane_on_xz_keeps_the_closed_form_volume`
/// (`crates/engine/src/cmd/features_more_tests.rs`): a circle of diameter 4 on XZ, its centre
/// 20 from the Z axis: `V = 2 pi 3 (4 pi) 20 = 480 pi^2`.
#[test]
fn coil_profile_plane_on_xz_keeps_the_closed_form_volume() {
    let r = region(circle([20.0, 0.0], 2.0), vec![]);
    let m = coil(&r, &xz(), z_axis(), &motion(8.0, 3.0));
    clean(&m.body, "round coil");
    let v = volume(&m.body);
    assert!(rel(v, 2.0 * PI * 3.0 * (PI * 4.0) * 20.0) < 1e-9, "{v}");
}

/// SolidCraft `coil_profile_plane_across_the_axis_is_a_twisted_extrusion`
/// (`crates/engine/src/cmd/features_more_tests.rs`): the same circle on XY, across the Z axis.
/// Every slice square to the axis is the disc turned: Cavalieri, `V = pi 2^2 (8 * 3) = 96 pi`;
/// a closed body.
#[test]
fn coil_profile_plane_across_the_axis_is_a_twisted_extrusion() {
    let r = region(circle([20.0, 0.0], 2.0), vec![]);
    let m = coil(&r, &xy(), z_axis(), &motion(8.0, 3.0));
    clean(&m.body, "twisted extrusion");
    let v = volume(&m.body);
    assert!(rel(v, PI * 4.0 * 24.0) < 1e-9, "{v}");
}

/// SolidCraft `coil_profile_plane_across_the_axis_cuts_a_twisted_groove`
/// (`crates/engine/src/cmd/features_more_tests.rs`): the 1 x 1 square (18..19, 1..2) on XY
/// swept across the Z axis lies in the shaft of radius 20 (its farthest corner sqrt(19^2 + 2^2)
/// ~ 19.1 from the axis), so the cut takes its whole volume, `1 * 8 * 3 = 24`.
#[test]
fn coil_profile_plane_across_the_axis_cuts_a_twisted_groove() {
    let shaft = cylinder([0.0, 0.0, 0.0], 20.0, 40.0);
    let r = region(rect([18.0, 1.0], [19.0, 2.0]), vec![]);
    let groove = coil(&r, &xy(), z_axis(), &motion(8.0, 3.0)).body;
    assert!(rel(volume(&groove), 24.0) < 1e-9, "{}", volume(&groove));
    let cut = op(&shaft, &groove, BooleanOp::Subtract);
    clean(&cut, "grooved shaft");
    let removed = volume(&shaft) - volume(&cut);
    assert!(
        (removed - 24.0).abs() < 1e-6 * 24.0,
        "removed {removed} of 24"
    );
}

/// The coil of `a_coil_cut_square_ends_its_wire_square_to_the_helix`: a wire of diameter 2
/// round a helix of diameter 20, 3.25 turns at pitch 7, its section square to the helix at the
/// start, and the helix's point and tangent at angle `a`.
fn square_ended(clockwise: bool) -> (Brep, ScrewFaces, impl Fn(f64) -> [f64; 3]) {
    let turn = if clockwise { -1.0 } else { 1.0 };
    let tangent = move |a: f64| {
        let t = v3(-10.0 * a.sin(), turn * 10.0 * a.cos(), 7.0 / TAU);
        let t = t * (1.0 / t.length());
        [t.x, t.y, t.z]
    };
    // Square to the helix at (10, 0, 0): the section's plane has the tangent as its normal.
    let plane = frame([10.0, 0.0, 0.0], tangent(0.0), [1.0, 0.0, 0.0]);
    let r = region(circle([0.0, 0.0], 1.0), vec![]);
    // Clockwise is right-handed about -Z, rising along +Z: pitch -7 about -Z.
    let axis = ScrewAxis {
        origin: p3(0.0, 0.0, 0.0),
        direction: v3(0.0, 0.0, turn),
    };
    let m = coil(&r, &plane, axis, &motion(7.0 * turn, 3.25));
    (m.body, m.faces, tangent)
}

/// SolidCraft `a_coil_cut_square_ends_its_wire_square_to_the_helix`
/// (`crates/engine/src/cmd/features_more_tests.rs`): a coil whose ends are cut square ends its
/// wire square to the helix, either hand; its volume is the round section times the helix's
/// length, `pi 1^2 * 3.25 * hypot(2 pi 10, 7)` (the section is symmetric about its centre, so
/// the flux of the screw's linear velocity field through it is the centre's speed times its
/// area). SolidCraft cuts the coil's ends; here the section stands square to the helix and the
/// screw carries it, so both caps are that section.
#[test]
fn a_coil_cut_square_ends_its_wire_square_to_the_helix() {
    for clockwise in [false, true] {
        let (b, faces, tangent) = square_ended(clockwise);
        clean(&b, "square-ended coil");
        for (caps, a) in [(&faces.start, 0.0), (&faces.end, 3.25 * TAU)] {
            assert_eq!(caps.len(), 1, "clockwise {clockwise}");
            let f = b.face(caps[0]).unwrap();
            let Surface::Plane(pl) = f.surface() else {
                panic!("clockwise {clockwise}: a cap that is not flat");
            };
            let n = *pl.frame().z();
            let t = tangent(a);
            let dot = n.x * t[0] + n.y * t[1] + n.z * t[2];
            assert!(
                dot.abs() > 1.0 - 1e-6,
                "clockwise {clockwise}: {n:?} vs {t:?}"
            );
        }
        let length = 3.25 * (TAU * 10.0).hypot(7.0);
        let v = volume(&b);
        assert!(rel(v, PI * length) < 1e-6, "clockwise {clockwise}: {v}");
    }
}

/// The cap of SolidCraft `a_design_saved_with_two_projected_coil_rims_keeps_its_picked_profiles`
/// (`crates/engine/src/cmd/sketch_project_tests.rs`): a rod r 6.5 less two coils of a circle r 10.5
/// centred 12 from the axis, 2 turns at pitch 80, started half a turn apart; each coil's rim
/// on the rod's end, at `boolean`'s `Proofs` (row PF4809). Under `Proofs::Sample` the rim is
/// emitted as the pin's marcher emits it, Hermite cubic spans (each inner break a triple
/// knot): 136 controls, the pin's 109 (the march's chords alone kept 288; the pin's trace grows
/// its step by half again after an easy span where the refit only halves the branch, so its
/// spans are fewer still). Under `Proofs::Prove`
/// it stays the march's. Either way it ends where the coil's tube meets the rod's circle,
/// closed form: the tube's section through the end plane is the coil's circle swept back
/// along the helix, meeting r 6.5 at the turn `sqrt(10.5^2 - 5.5^2) / 80` of a turn (the pin
/// ends 3.1e-3 along the circle from it: SolidCraft gives it the coil's walls as nets within
/// 8e-3, the pitch times 1e-4).
#[test]
fn a_rod_less_two_coils_rims_its_end_as_the_pin_traces() {
    use scx_brep::EdgeShape;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_curve::Curve;
    use scx_num::budget::Stop;
    use scx_num::cert::Proofs;

    let rod = cylinder([0.0; 3], 6.5, 90.0);
    let coil_at = |deg: f64| {
        let a = f64::to_radians(deg);
        let x = [a.cos(), a.sin(), 0.0];
        let plane = frame([0.0; 3], [x[1], -x[0], 0.0], x);
        coil(
            &region(circle([12.0, 0.0], 10.5), vec![]),
            &plane,
            z_axis(),
            &motion(80.0, 2.0),
        )
        .body
    };
    let (c0, c1) = (coil_at(0.0), coil_at(180.0));
    let theta = TAU * (10.5f64 * 10.5 - 5.5 * 5.5).sqrt() / 80.0;
    let end = [6.5 * theta.cos(), 6.5 * theta.sin()];
    let doc = super::doc();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut cut = |a: &Brep, b: &Brep| {
            scx_boolean::boolean(a, b, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
                .body
        };
        let once = cut(&rod, &c0);
        let b = cut(&once, &c1);
        let rims: Vec<_> = b
            .faces()
            // the rod's end: the plane z = 0
            .filter(|f| match f.surface() {
                Surface::Plane(pl) => {
                    pl.frame().z().z.abs() > 1.0 - 1e-12 && pl.frame().origin().z.abs() < 1e-9
                }
                _ => false,
            })
            .flat_map(|f| {
                f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .map(scx_brep::Use::edge)
            })
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval }
                    if matches!(curve, Curve::Nurbs(_)) =>
                {
                    Some((curve.clone(), interval))
                }
                _ => None,
            })
            .collect();
        assert_eq!(rims.len(), 2, "{proofs:?}");
        for (c, i) in &rims {
            let Curve::Nurbs(n) = c else {
                panic!("{proofs:?}: a rim that is not a spline: {c:?}");
            };
            let ends = [c.point(i.min()), c.point(i.max())];
            let far = ends.iter().find(|p| p.x.hypot(p.y) > 6.0).unwrap();
            let off = (far.x.abs() - end[0]).hypot(far.y.abs() - end[1]);
            assert!(off < 1e-5, "{proofs:?}: {far:?} is {off:e} off {end:?}");
            let k = n.knots();
            let inner = &k[4..k.len() - 4];
            let hermite = inner.chunks(3).all(|c| c.len() == 3 && c[0] == c[2]);
            if proofs == Proofs::Sample {
                assert!(n.degree() == 3 && hermite, "{proofs:?}: {k:?}");
                assert!(n.points().len() <= 150, "{proofs:?}: {}", n.points().len());
            } else {
                assert!(n.points().len() > 200, "{proofs:?}: {}", n.points().len());
            }
        }
    }
}
