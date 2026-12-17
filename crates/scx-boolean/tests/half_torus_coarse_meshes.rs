// Written for solidcorex. Apache-2.0.
//! PF5295: the upper half of a torus (R 500, tube r 0.5) less a notch on its flat face's outer
//! rim and a cross cylinder along Y just above the flat face (SolidCraft's engine
//! `a_hole_in_a_notched_cross_cut_large_half_torus_is_cut`, its first four commands). The
//! tube is far narrower than the chords its coarse plans ask (SolidCraft's validity plan,
//! a hundredth of the body's size capped at 1 mm, and a hundredth uncapped), so its crest
//! sags under the chord. The sampled plans drew the tube as one flat strip from rim to rim
//! on the annulus below it and refused the sound body as `Doubled` (a triangle of the tube's
//! was the annulus's) until a sampled spline edge started at a quarter turn a segment
//! (PF5279): the notch's wall meets the tube along a spline. The pin's sampled mesher draws
//! the tube with its crest (256 triangles reaching z = 0.5, none shared with the annulus).

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, hypot, sin, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_tess::{MeshTolerance, display_plan, face_index};
use scx_testkit::bodies::made::{block, cylinder, torus};

/// Major and minor radii.
const R: f64 = 500.0;
const T: f64 = 0.5;
/// The notch: centre (x, y), radius and height up from the flat face; its axis 0.0001 clear
/// of the tube's seam.
const NOTCH: (f64, f64, f64, f64) = (500.499_996_391_598_4, 0.060_099_999_855_567_805, 0.06, 0.25);
/// The cross cylinder: radius, its axis's height above the flat face (along Y at x = R) and
/// its length (y from -0.4 to 0.4).
const CROSS: (f64, f64, f64) = (0.1, 0.05, 0.8);
/// SolidCraft's primitives start their circles this far round from the frame's x axis.
const SEAM: f64 = 0.6131;

/// `body` less `tool`, Full-checked clean.
fn cut(body: &Brep, tool: &Brep, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = boolean(body, tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    out
}

/// The half torus (less the slab below z = 0), less the notch, less the cross cylinder.
fn notched_cross_cut(doc: Document) -> Brep {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&f, mm(R), mm(T), &doc).unwrap().body;
    let f = Frame::new(Point3::new(-501.5, -501.5, -1.5), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&f, [mm(1003.0), mm(1003.0), mm(1.5)], &doc)
        .unwrap()
        .body;
    let half = cut(&ring, &slab, doc);
    // As SolidCraft frames them: x turned from world X toward Y; from -X toward +Z.
    let (s, c) = sin_cos(SEAM);
    let (nx, ny, nr, nh) = NOTCH;
    let f = Frame::new(Point3::new(nx, ny, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let notch = cylinder(&f, mm(nr), mm(nh), &doc).unwrap().body;
    let notched = cut(&half, &notch, doc);
    let (cr, cz, cl) = CROSS;
    let f = Frame::new(
        Point3::new(R, -0.5 * cl, cz),
        Vec3::Y,
        Vec3::new(-c, 0.0, s),
    )
    .unwrap();
    let cross = cylinder(&f, mm(cr), mm(cl), &doc).unwrap().body;
    cut(&notched, &cross, doc)
}

/// The volume the two cuts leave: the half torus (Pappus: the half disc carried round the
/// centre circle), less the cross cylinder's part above the flat face over its length (its
/// disc less the segment below the face, whose chord lies r/2 below the centre: angle
/// 2 acos(1/2)), less the notch (its disc integrated against the tube's height above the
/// face, `sqrt(r^2 - (rho - R)^2)`, by the midpoint rule on a 2000 x 2000 grid; only the
/// cells the disc's rim crosses are off, about 0.38 mm / 6e-5 mm of them, each by at most
/// its area 3.6e-9 mm^2 times the height 0.24 mm: under 6e-6 mm^3 together).
fn truth() -> f64 {
    let half_torus = PI * PI * R * T * T;
    let (r, z, l) = CROSS;
    let theta = 2.0 * acos(z / r);
    let cross = (PI * r * r - 0.5 * r * r * (theta - sin(theta))) * l;
    let (cx, cy, cr, ch) = NOTCH;
    let n = 2000;
    let cell = 2.0 * cr / f64::from(n);
    let mut notch = 0.0;
    for i in 0..n {
        for j in 0..n {
            let x = cx - cr + (f64::from(i) + 0.5) * cell;
            let y = cy - cr + (f64::from(j) + 0.5) * cell;
            let off = hypot(x, y) - R;
            let h = T * T - off * off;
            if hypot(x - cx, y - cy) <= cr && h > 0.0 {
                notch += h.sqrt().min(ch) * cell * cell;
            }
        }
    }
    half_torus - cross - notch
}

#[test]
fn a_notched_cross_cut_thin_half_torus_meshes_at_coarse_chords_in_every_mode() {
    let body = notched_cross_cut(Document::default());
    let v = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = truth();
    assert!((v - want).abs() < 2e-5, "volume {v}, want {want}");
    let tube = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(|f| face_index(f.id()))
        .unwrap();
    let size = body.span();
    // SolidCraft's validity plan (a hundredth of the size, at most 1 mm), a hundredth of the
    // size, and a display's thousandth.
    for chord in [(0.01 * size).min(1.0), 0.01 * size, 0.001 * size] {
        let spec = MeshTolerance { chord, angle: None }
            .spec(size, body.resolution())
            .unwrap();
        for mode in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let (plan, _) =
                display_plan(&body, &spec, mode, &mut Budget::new(1 << 32), &Stop::new())
                    .unwrap_or_else(|e| panic!("{mode:?} chord {chord}: {e}"));
            assert!(
                plan.unmeshed.is_empty(),
                "{mode:?} chord {chord}: {:?}",
                plan.unmeshed
            );
            // The tube is drawn round, up toward its crest (z = 0.5), not flat on the annulus.
            let mesh = plan.mesh();
            let top = mesh
                .triangles
                .iter()
                .zip(&mesh.face_of)
                .filter(|(_, f)| **f == tube)
                .flat_map(|(t, _)| t.iter())
                .filter_map(|&i| mesh.positions.get(i as usize))
                .map(|p| p.z)
                .fold(f64::MIN, f64::max);
            assert!(
                top > 0.5 * T,
                "{mode:?} chord {chord}: the tube's top {top}"
            );
        }
    }
}
