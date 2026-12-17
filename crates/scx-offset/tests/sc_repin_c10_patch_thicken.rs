// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_large_patch_trimmed_just_past_its_sides_thickens` (the pin's #32868, for
//! SolidCraft #32867), restated on scx's makers, [`trim`] and [`thicken`]: a 20000 square sheet
//! trimmed by a cylinder that reaches 0.00002 past its sides, the middle kept, thickened by 2000.
//! The circle leaves straight pieces 1.26 long on the sides; the pin's patch carried 1e-6 of its
//! size as its tolerance (0.014), took them for nothing, and the thicken's walls did not close.
//!
//! The disc with its four flats is `2000 (pi r^2 - 4 (r^2 acos(h / r) - h sqrt(r^2 - h^2)))`,
//! `h = 10000` and `r = h + 0.00002`.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::trim;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_sheet, sheet};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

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

#[test]
fn a_large_patch_trimmed_just_past_its_sides_thickens() {
    let doc = Document::default();
    let (h, r) = (10_000.0_f64, 10_000.000_02_f64);
    let square = Region::new(
        vec![
            Segment::line(pt(0.0, 0.0), pt(20_000.0, 0.0)),
            Segment::line(pt(20_000.0, 0.0), pt(20_000.0, 20_000.0)),
            Segment::line(pt(20_000.0, 20_000.0), pt(0.0, 20_000.0)),
            Segment::line(pt(0.0, 20_000.0), pt(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let patch = sheet(&[square], &Frame::WORLD, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let circle = Polycurve::new(
        vec![Segment::circle(pt(h, h), r, Sense::Forward)],
        doc.resolution(),
    )
    .unwrap();
    let below = Frame::new(Point3::new(0.0, 0.0, -20_000.0), Vec3::Z, Vec3::X).unwrap();
    let tool = extrude_sheet(
        &circle,
        &below,
        Span::new(mm(0.0), mm(40_000.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let kept = with_cx(|cx| trim(&patch, &tool, &[Point3::new(h, h, 0.0)], cx))
        .unwrap_or_else(|e| panic!("trim: {e}"))
        .body;
    let slab = with_cx(|cx| thicken(&kept, Thicken::Out(mm(2000.0)), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("thicken: {e}"))
        .body;
    let class = with_cx(|cx| scx_check::check(&slab, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let flats = 4.0 * (r * r * fmath::acos(h / r) - h * (r * r - h * h).sqrt());
    let want = 2000.0 * (PI * r * r - flats);
    let v = vol(&slab);
    assert!((v - want).abs() < 1e-9 * want, "{v} against {want}");
}
