// Written for solidcorex. Apache-2.0.
//! solidcore boolean tests of batch D6 (row PF5057) as scx library tests:
//!
//! - `solidcore-kernel/src/boolean/merge/p1.rs::find_brep_region_prefers_clear_angle_mated_edge_over_tangent_neck`
//!   (#30925): a cylinder (radius 2.5 along y from `(5, 0, 10)`, 27.5 long) less a torus
//!   (centre `(15, 10, 7.5)` about z, radii 10 and 5) whose top circle touches the cylinder's
//!   top line at `(5, 10, 12.5)`. Around `y = 10` the cylinder lies inside the torus's tube
//!   (internally tangent at the top), so the cut leaves two solid pieces, one each side.
//!   With the seam where SolidCraft's primitive cylinders put it (0.6131 from the frame's x
//!   axis) and at the x axis itself. The pin's check is on its region lookup (which region is
//!   the outside); the geometry it protects is the two pieces, each solid, here judged by the
//!   Full check, the shell count and the volume: the cut and the common part add up to the
//!   cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Finding, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, how: BooleanOp, what: &str) -> Brep {
    op_under(Proofs::Prove, a, b, how, what)
}

fn op_under(proofs: Proofs, a: &Brep, b: &Brep, how: BooleanOp, what: &str) -> Brep {
    with_proofs(proofs, |cx| {
        boolean(a, b, how, cx)
            .unwrap_or_else(|e| panic!("{what} {how:?}: {e:?}"))
            .body
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Full clean and solid save for a pinch at `pinch`, if given: exactly one
/// `VertexNotManifold` finding, at that point (two lobes meeting at a point build with that
/// one finding, the 12-15 pinch ruling; the pin's check reports none there). The solid
/// shells, counted over every solid region.
fn solid_shells(b: &Brep, pinch: Option<Point3>, what: &str) -> usize {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.undecided.is_empty() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    match pinch {
        None => assert!(report.is_clean(), "{what}: {report:?}"),
        Some(at) => match report.list.as_slice() {
            [Finding::VertexNotManifold { vertex, .. }] => {
                let p = b.vertex(*vertex).unwrap().point();
                assert!((p - at).length() <= 1e-9, "{what}: pinch at {p:?}");
            }
            _ => panic!("{what}: one pinch at {at:?} wanted: {report:?}"),
        },
    }
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum()
}

const R: f64 = 2.5;
const LENGTH: f64 = 27.5;

/// The torus: centre `(15, 10, 7.5)` about z, radii 10 and 5.
fn ring() -> Brep {
    with_cx(|cx| {
        torus(
            &Frame::new(
                Point3::new(15.0, 10.0, 7.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(10.0),
            Length::from_mm(5.0),
            cx.doc,
        )
        .unwrap()
        .body
    })
}

/// The cylinder along y, its seam at `seam` from -x towards +z, as the pin's frame.
fn rod(seam: f64) -> Brep {
    let x = Vec3::new(-fmath::cos(seam), 0.0, fmath::sin(seam));
    with_cx(|cx| {
        cylinder(
            &Frame::new(Point3::new(5.0, 0.0, 10.0), Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
            Length::from_mm(R),
            Length::from_mm(LENGTH),
            cx.doc,
        )
        .unwrap()
        .body
    })
}

/// The contact of the torus's top circle and the cylinder's top line.
const STAR: Point3 = Point3::new(5.0, 10.0, 12.5);

/// The pin's test with the seam where SolidCraft's primitive cylinders put it: the cut is
/// two pieces pinched at the contact, the common part Full clean, the two the whole
/// cylinder. The common part's branches near the contact are placed and read by the
/// tacnode's closed form (row PF5124), so its edge there keeps to the zone.
#[test]
fn a_torus_touching_a_cylinder_s_top_line_cuts_it_in_two() {
    both_parts(0.6131);
}

/// [`a_torus_touching_a_cylinder_s_top_line_cuts_it_in_two`] with the seam at the x axis.
#[test]
fn a_torus_touching_a_cylinder_s_top_line_cuts_it_in_two_seam_on_the_x_axis() {
    both_parts(0.0);
}

fn both_parts(seam: f64) {
    let ring = ring();
    let what = format!("seam {seam}");
    let rod = rod(seam);
    let cut = op(&rod, &ring, BooleanOp::Subtract, &what);
    // The two pieces meet at the contact alone: one vertex of both, a pinch.
    assert_eq!(
        solid_shells(&cut, Some(STAR), &what),
        2,
        "{what}: two pieces"
    );
    let common = op(&rod, &ring, BooleanOp::Intersect, &what);
    solid_shells(&common, None, &what);
    let whole = PI * R * R * LENGTH;
    let (left, taken) = (vol(&cut), vol(&common));
    assert!(
        left > 0.0 && taken > 0.0 && (left + taken - whole).abs() <= 1e-6 * whole,
        "{what}: {left} + {taken} vs {whole}"
    );
}

/// The cut of the pin's test alone (row PF5124): Full clean save the one pinch at the
/// contact, two solid pieces, and with the common part (built, its check aside) the whole
/// cylinder. The check's face pairs that meet at the contact alone (a vertex on their rims)
/// are answered as that touch, and the radial order of the four edges at the contact, whose
/// faces share their tangent plane there, is the vertex's within its reach.
#[test]
fn the_cut_at_a_torus_s_top_circle_is_two_pieces_pinched_at_the_contact() {
    let ring = ring();
    for seam in [0.6131_f64, 0.0] {
        let what = format!("seam {seam}");
        let rod = rod(seam);
        let cut = op(&rod, &ring, BooleanOp::Subtract, &what);
        assert_eq!(
            solid_shells(&cut, Some(STAR), &what),
            2,
            "{what}: two pieces"
        );
        let common = op(&rod, &ring, BooleanOp::Intersect, &what);
        let whole = PI * R * R * LENGTH;
        let (left, taken) = (vol(&cut), vol(&common));
        assert!(
            left > 0.0 && taken > 0.0 && (left + taken - whole).abs() <= 1e-6 * whole,
            "{what}: {left} + {taken} vs {whole}"
        );
    }
}

/// The common part under `Proofs::Sample` (row PF5166): the tacnode's march from the pin's
/// start points, the contact a touch end the half-branches stop at, gives the Prove arm's
/// body at every seam: one vertex at the contact where the four half-branch ends meet, four
/// faces, the Prove arm's volume (the pin's mass too), Full clean. The cut is the two pieces
/// pinched at the contact, and with the common part the whole cylinder.
#[test]
fn the_sampled_common_part_at_a_torus_s_top_circle_meets_at_the_contact() {
    let ring = ring();
    let whole = PI * R * R * LENGTH;
    for (seam, cut_too) in [
        (0.6131_f64, true),
        (0.0, true),
        (PI / 2.0, false),
        (-PI / 2.0, false),
        (PI, false),
    ] {
        let what = format!("sampled, seam {seam}");
        let rod = rod(seam);
        let common = op_under(Proofs::Sample, &rod, &ring, BooleanOp::Intersect, &what);
        solid_shells(&common, None, &what);
        assert_eq!(common.faces().count(), 4, "{what}: faces");
        let star: Vec<_> = common
            .vertices()
            .filter(|v| (v.point() - STAR).length() <= 1e-9)
            .map(scx_brep::Vertex::id)
            .collect();
        assert_eq!(star.len(), 1, "{what}: one vertex at the contact");
        let ends = common
            .edges()
            .flat_map(scx_brep::Edge::ends)
            .filter(|v| *v == star[0])
            .count();
        assert_eq!(ends, 4, "{what}: half-branch ends at the contact");
        let taken = vol(&common);
        assert!(
            (taken - 366.438_122_546).abs() <= 1e-9 * whole,
            "{what}: volume {taken}"
        );
        if cut_too {
            let cut = op_under(Proofs::Sample, &rod, &ring, BooleanOp::Subtract, &what);
            assert_eq!(
                solid_shells(&cut, Some(STAR), &what),
                2,
                "{what}: two pieces"
            );
            let left = vol(&cut);
            assert!(
                (left + taken - whole).abs() <= 1e-6 * whole,
                "{what}: {left} + {taken} vs {whole}"
            );
        }
    }
}
