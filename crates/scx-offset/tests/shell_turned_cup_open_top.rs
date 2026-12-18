// Written for solidcorex. Apache-2.0.
//! Row PF5531: a cup turned about its axis, shelled 2 inward with its top open (SolidCraft's
//! `shell_regressions::an_inward_shell_of_a_turned_cup_open_at_its_top_builds`, #15640, its
//! sc-calls case `offsets/shell-79b8b6c9da63`). The profile, in (radius, height): a flat base
//! at z 6.5 out to radius 26.5, a short upright wall to z 8.25, a 45 degree flare out to a
//! bulge of radius 12.5 about (32.5, 31.928), and a cone in to a flat top of radius 26.5 at
//! z 83. The bulge's arc meets the flare and the cone 1.1e-5 and 2.7e-5 rad off tangent (the
//! sketch's rounding), so its torus parts from the flare's offset past its tube's end and its
//! offset is a net continued Ruled there (row PF5101); the cone's crease with it is carried
//! as the cone's circle moved. The crossing of that crease with the cone's seam slid along it
//! by the net's fit error over the 2.7e-5 rad (2.9e-4 mm off the circle) and the cone's loop
//! did not close (`Local/Defect/Pcurves`); the seam's end now goes to the carried circle's.
//! The pin builds it, 6 faces to 11, at 42202.004903752444.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    missing_docs
)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The pin's volume of the shelled cup (sc-calls `offsets/shell-79b8b6c9da63`).
const PIN_VOLUME: f64 = 42_202.004_903_752_444;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cup: SolidCraft's sketch points, as (radius, height) about the axis.
fn cup() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let flare_top = p(41.338_834_764_831_84, 23.089_165_235_168_16);
    let bulge_bottom = p(44.187_848_191_261_71, 36.360_178_319_745_31);
    let segs = vec![
        Segment::line(p(0.0, 6.5), p(26.5, 6.5)),
        Segment::line(p(26.5, 6.5), p(26.5, 8.25)),
        Segment::line(p(26.5, 8.25), flare_top),
        Segment::arc(p(32.5, 31.928), flare_top, bulge_bottom, Sense::Forward),
        Segment::line(bulge_bottom, p(26.5, 83.0)),
        Segment::line(p(26.5, 83.0), p(0.0, 83.0)),
        Segment::line(p(0.0, 83.0), p(0.0, 6.5)),
    ];
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

#[test]
fn a_turned_cup_shelled_inward_through_its_top_closes_its_cone_at_the_bulge() {
    let body = cup();
    assert_eq!(body.faces().count(), 6);
    let top = body
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(pl) => (pl.frame().origin().z - 83.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    // SolidCraft's bound: the wall is about 2 thick everywhere, so the shell's volume is a
    // little under 2 times the area left closed (the solid's less the top's), the surface
    // being convex but for the base's step
    let closed = surface_area(&body) - PI * 26.5 * 26.5;
    let out =
        with_cx(|cx| scx_offset::shell(&body, &[top], Length::from_mm(-2.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{e:?}"))
            .body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    assert_eq!(found.class, Class::Solid);
    assert_eq!(out.faces().count(), 11);
    let got = vol(&out);
    assert!(
        got > 0.9 * 2.0 * closed && got < 2.0 * closed,
        "{got} vs 2 x {closed}"
    );
    assert!(
        (got - PIN_VOLUME).abs() < 1e-6 * PIN_VOLUME,
        "{got} against the pin's {PIN_VOLUME}"
    );
}
