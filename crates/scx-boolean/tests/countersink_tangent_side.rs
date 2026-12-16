// Written for solidcorex. Apache-2.0.
//! A countersunk hole sketched on the plane tangent to a large cylinder's side (SolidCraft's
//! `countersunk_hole_on_plane_tangent_to_cylinder_succeeds_across_tolerance_band` at eps 0,
//! sc-911 G25 [77], PF4072). The countersink's rim circle lies in that plane and touches the
//! side at the two points where it crosses the tangent line, and nowhere else: the plane
//! leaves the cylinder's solid wholly behind it. The touches are exact points, so the hole is
//! cut with nothing merged away and no warning (the coordinator's 12-16 G25 ruling). Before
//! PF4072 the rounding of the rim's feet on the r1000 side was read as a dip (`4.8e-12` over
//! `2.2e-5` of the rim, past the operands' own `3.2e-12`) and a lens was removed at each touch,
//! named `FeatureRemoved`.
#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::cos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cone, cylinder, extrude};

/// The countersink's radius at the plane, its depth (90 degrees: its radius shrinks by its
/// depth) and the length of its opening past the plane.
const R: f64 = 6.2;
const DEPTH: f64 = 3.23;
const OPEN: f64 = 3.432_325_144_182_856;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The ring sector between radii 988 and 1000 from -63 to -45 degrees, z -85 to 5, its side's
/// radius read back as SolidCraft's is, `999.9999999999999`: the radius the sketch plane's
/// origin `1000 (cos, sin)` stands at.
fn sector(doc: Document) -> Brep {
    let (ro, ri) = (999.999_999_999_999_8, 987.999_999_999_999_9);
    let (c0, s0) = (0.453_990_499_739_546_86_f64, -0.891_006_524_188_367_9_f64);
    let (c1, s1) = (FRAC_1_SQRT_2, -FRAC_1_SQRT_2);
    let p = Point2::new;
    let o = p(0.0, 0.0);
    let segs = vec![
        Segment::arc(o, p(ro * c0, ro * s0), p(ro * c1, ro * s1), Sense::Forward),
        Segment::line(p(ro * c1, ro * s1), p(ri * c1, ri * s1)),
        Segment::arc(o, p(ri * c1, ri * s1), p(ri * c0, ri * s0), Sense::Reversed),
        Segment::line(p(ri * c0, ri * s0), p(ro * c0, ro * s0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(-85.0), mm(5.0)), &doc)
        .unwrap()
        .body
}

/// The countersink's tool at the tangent point of the side at -61 degrees, z -20: the cone
/// into the sector, and its opening out of it past the plane.
fn countersink(doc: Document) -> Brep {
    let u = Vec3::new(0.485_572_685_227_275_2, -0.874_196_297_956_685_2, 0.0);
    let at = Point3::new(485.572_685_227_275_14, -874.196_297_956_685, -20.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let head = cone(
        &Frame::new(at, -u, z).unwrap(),
        [mm(R), mm(R - DEPTH)],
        mm(DEPTH),
        &doc,
    )
    .unwrap()
    .body;
    let open = cylinder(&Frame::new(at, u, z).unwrap(), mm(R), mm(OPEN), &doc)
        .unwrap()
        .body;
    boolean(&head, &open, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The countersink's frustum less the sliver of it past the side: over the disc of radius `R`
/// on the plane, at `y` across the tangent line, the side stands `1000 - sqrt(1000^2 - y^2)`
/// under the plane, and the frustum is `R - rho` deep there. By the midpoint rule in polar
/// coordinates.
fn removed_truth() -> f64 {
    let r1 = R - DEPTH;
    let frustum = PI * DEPTH / 3.0 * (R * R + R * r1 + r1 * r1);
    let n = 600;
    let (dr, dt) = (R / f64::from(n), TAU / f64::from(n));
    let mut sliver = 0.0;
    for i in 0..n {
        let rho = (f64::from(i) + 0.5) * dr;
        for j in 0..n {
            let y = rho * cos((f64::from(j) + 0.5) * dt);
            let under = 1000.0 - (1000.0_f64 * 1000.0 - y * y).sqrt();
            sliver += under.min(R - rho) * rho * dr * dt;
        }
    }
    frustum - sliver
}

#[test]
fn a_countersink_whose_rim_touches_a_large_cylinders_side_cuts_with_no_warning() {
    let doc = Document::default();
    let (a, b) = (sector(doc), countersink(doc));
    let done = boolean(&a, &b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc)).unwrap();
    let merged = done
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count();
    assert_eq!(merged, 0, "{:?}", done.report.warnings);
    assert!(done.body.removed().is_empty(), "{:?}", done.body.removed());
    let removed = volume(&a) - volume(&done.body);
    let truth = removed_truth();
    assert!(
        (removed - truth).abs() < 1e-3,
        "removed {removed}, the frustum less the sliver {truth}"
    );
}
