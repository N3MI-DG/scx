// Written for solidcorex. Apache-2.0.
//! PF5007 (SolidCraft's `coil_cuts_from_end_face_sectors_make_helical_flutes` and
//! `coil_quarter_disk_on_the_top_end_with_a_picked_rim_cuts_and_reopens`): a coil whose
//! profile lies square to its axis and touches it at a vertex, a sector of a shaft's end face.
//! Every point moves across the plane at the rise alone, so the coil is a twisted extrusion:
//! each slice square to the axis is the profile turned, and its volume is the profile's area
//! times the rise. The vertex on the axis rises along it, and the two walls beside it meet
//! there (the pin's screw sweep builds them, its walls' nets holding a row on the axis; scx
//! refused the vertex as "within the resolution of the axis" before).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided};
use scx_make::{MakeError, Refusal, Screw, ScrewAxis, ScrewFault, cylinder, screw};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The shaft's radius and height, as SolidCraft's tests have it.
const RADIUS: f64 = 5.0;
const HEIGHT: f64 = 100.0;

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The plane `z = z0`, its x along `+x` and its normal `+z`.
fn plane_at(z0: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The sector of the shaft's end face from angle `a0` to `a0 + pi / 4`: in from its arc's
/// end to the centre, out to the arc's start.
fn sector(a0: f64, doc: Document) -> Region {
    let (s0, c0) = fmath::sin_cos(a0);
    let (s1, c1) = fmath::sin_cos(a0 + FRAC_PI_4);
    let (p, q) = (at(RADIUS * c0, RADIUS * s0), at(RADIUS * c1, RADIUS * s1));
    let o = at(0.0, 0.0);
    Region::new(
        vec![
            Segment::line(o, p),
            Segment::arc(o, p, q, Sense::Forward),
            Segment::line(q, o),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap()
}

/// The quarter disk of the shaft's end face: its arc from `(5, 0)` to `(0, 5)`, down the y
/// axis to the centre and out along x.
fn quarter(doc: Document) -> Region {
    let o = at(0.0, 0.0);
    let (p, q) = (at(RADIUS, 0.0), at(0.0, RADIUS));
    Region::new(
        vec![
            Segment::arc(o, p, q, Sense::Forward),
            Segment::line(q, o),
            Segment::line(o, p),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap()
}

/// `region` on the plane `z = z0` screwed about the z axis (`down`: about `-z`, into the
/// shaft from its top) by `turns` at `pitch`.
fn coil(region: &Region, z0: f64, down: bool, pitch: f64, turns: f64, doc: Document) -> Brep {
    try_coil(region, z0, down, pitch, turns, doc).unwrap_or_else(|e| panic!("{e}"))
}

fn try_coil(
    region: &Region,
    z0: f64,
    down: bool,
    pitch: f64,
    turns: f64,
    doc: Document,
) -> Result<Brep, MakeError> {
    let axis = ScrewAxis {
        origin: Point3::new(0.0, 0.0, z0),
        direction: Vec3::new(0.0, 0.0, if down { -1.0 } else { 1.0 }),
    };
    let motion = Screw {
        pitch,
        turns,
        law: vec![],
    };
    screw(
        region,
        &plane_at(z0),
        axis,
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
}

/// The shaft: radius 5 from `z = 0` to `100` about `z`.
fn shaft(doc: Document) -> Brep {
    cylinder(
        &plane_at(0.0),
        Length::from_mm(RADIUS),
        Length::from_mm(HEIGHT),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The volume and its stated error, measured to `1e-6` of itself.
fn volume(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-6).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.error.volume)
}

/// `got` is `want` within the measure's stated error plus `1e-9` of it (the walls are nets
/// within the resolution of their definitions, which the closed form does not see).
fn assert_volume(b: &Brep, want: f64, what: &str) {
    let (got, err) = volume(b);
    assert!(
        (got - want).abs() <= 1e-9 * want + err,
        "{what}: {got} vs {want} (stated error {err:e})"
    );
}

/// The full check finds nothing, the body a solid; its undecided pairs are only those of the
/// procedural walls the checker does not intersect yet (PF2671).
fn assert_full_clean(b: &Brep, doc: Document) {
    let check = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(check.list.is_empty(), "{check:?}");
    assert_eq!(check.class, Class::Solid);
    assert!(
        check.undecided.iter().all(|u| matches!(
            u,
            Undecided::SsiRefused { cause, .. } if cause.name() == "ssi_procedural"
        )),
        "{check:?}"
    );
}

/// The sector's area: an eighth of the end face.
fn sector_area() -> f64 {
    PI * RADIUS * RADIUS / 8.0
}

/// A 45 degree sector touching the axis at its centre, 2 turns at pitch 50: a twisted
/// extrusion 100 tall, volume `pi 25 / 8 * 100` (981.748), a solid the full check passes.
#[test]
fn a_sector_touching_the_axis_coils_into_a_twisted_extrusion() {
    let doc = Document::default();
    let body = coil(&sector(0.0, doc), 0.0, false, 50.0, 2.0, doc);
    assert_volume(&body, sector_area() * HEIGHT, "sector coil");
    assert_full_clean(&body, doc);
}

/// The quarter disk on the shaft's top, turned 4 times at pitch 8 down into the shaft about
/// `-z`: volume `pi 25 / 4 * 32` (`200 pi`).
#[test]
fn a_quarter_disk_touching_the_axis_coils_down_from_the_top() {
    let doc = Document::default();
    let body = coil(&quarter(doc), HEIGHT, true, 8.0, 4.0, doc);
    assert_volume(&body, 200.0 * PI, "quarter coil");
    assert_full_clean(&body, doc);
}

/// SolidCraft's quarter disk cut: the shaft less the quarter coil, `2500 pi - 200 pi`, one
/// solid. The coil's top cap lies on the shaft's top and its arc's wall on the shaft's wall.
#[test]
fn the_shaft_less_the_quarter_disk_coil_is_one_solid_of_the_closed_form() {
    let doc = Document::default();
    let tool = coil(&quarter(doc), HEIGHT, true, 8.0, 4.0, doc);
    let body = boolean(
        &shaft(doc),
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    assert_volume(&body, 2300.0 * PI, "the cut shaft");
    assert_full_clean(&body, doc);
}

/// SolidCraft's flutes: the shaft less four alternate sector coils (2 turns at pitch 50, the
/// shaft's full height), each removing an eighth of it; half the shaft is left, in four flutes
/// that meet only along the axis, each its own solid.
#[test]
fn the_shaft_less_four_alternate_sector_coils_leaves_half_of_it() {
    let doc = Document::default();
    let mut body = shaft(doc);
    for (k, i) in [0.0, 2.0, 4.0, 6.0].into_iter().enumerate() {
        let tool = coil(&sector(FRAC_PI_4 * i, doc), 0.0, false, 50.0, 2.0, doc);
        body = boolean(
            &body,
            &tool,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_or_else(|e| panic!("cut {k}: {e}"))
        .body;
        let want = PI * RADIUS * RADIUS * HEIGHT - (k as f64 + 1.0) * sector_area() * HEIGHT;
        assert_volume(&body, want, &format!("cut {k}"));
    }
    // four solids (the flutes, meeting only along the axis) and the outside
    assert_eq!(body.shells().len(), 5);
    assert_full_clean(&body, doc);
}

/// A profile whose side passes through the axis inside it (not at a vertex) is still refused
/// at that side: only a vertex may touch the axis across the helix.
#[test]
fn a_side_through_the_axis_inside_it_is_still_refused() {
    let doc = Document::default();
    let corners = [at(-1.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(-1.0, 1.0)];
    let region = Region::new(
        (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let e = try_coil(&region, 0.0, false, 50.0, 2.0, doc).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Screw(ScrewFault::Axis { .. }))
        ),
        "{e}"
    );
}
