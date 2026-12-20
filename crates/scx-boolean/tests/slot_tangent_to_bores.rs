// Written for solidcorex. Apache-2.0.
//! A slot whose sides are tangent to two bores (PF6091, SolidCraft #34113,
//! `a_slot_tangent_to_a_bore_saved_by_0_60_2_opens_as_rebuilt`).
//!
//! A block `y` in `[-10.1388, 2.0288]`, `z` in `[-15.6772, -1.0634]`, `x` in `[-w/2, w/2]`, less
//! a straight bore of radius 4 along `y` on `x = 0, z = -12.5889` (open through the bottom), less
//! a bore of radius 4 at 30° to it, 16 long from `(0, -11.8809, -7.0119)`, the two axes meeting at
//! `y = -2.22126`, less a slot: the triangle `(-12, -12.5889)`, `(-2.221, -12.5889)`,
//! `(-12, -6.9431)` in `(y, z)`, `x` in `[-4, 4]`. The slot's floor lies on the straight bore's
//! axis and its slanted top within 1.3e-4 of the slanted bore's, so its sides `x = ±4` are tangent
//! to both bores, along the straight bore's ruling exactly and 5e-5 to 1.3e-4 from the slanted
//! bore's. All the slot takes is two slivers by its sides, between the bores' rulings.
//!
//! The slot cut refused `LoopSense` on the slanted bore's face: the 1e-4 strip of it between its
//! ruling and the slot's slanted edge (a piece the slot takes) is a loop whose area sign no
//! halving showed, because the slanted edge's pcurve was enclosed from the box of each part of
//! the line: the box spans the part's slant in every coordinate, and the angle read from it a
//! whole millimetre either side of the ruling. The chart now encloses a line's coordinates
//! affine in its parameter (scx-curve `OnChart::line_local`).
//!
//! The truths are derived from the construction alone (neither kernel): the volume by slices
//! across `x` (`x = 4 sin θ`, Gauss-Legendre 16 adaptive to 1e-9), each slice's removed area the
//! exact length of the union of the cuts' `z` intervals integrated over `y` between every
//! crossing of their straight sides; the faces by rasterising each candidate surface (block
//! planes, both bores' walls and caps, the slot's four planes) at 1200 cells a side, keeping the
//! points on the result's boundary and counting the connected pieces of each (stable from
//! 1200; 5 walls of the straight bore, 3 of the slanted one, 1 + 2 of its caps, the slot's two
//! sides, 7 pieces of the block's planes). The pin builds the same volume; its 22 faces split
//! one wall of each bore in two (areas summing to scx's), and its slot sides leave the 1e-4
//! strip out (8.2e-4 mm² each).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the derived values the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

/// The block's corners in `(y, z)`.
const BLOCK: [[f64; 2]; 4] = [
    [-10.1388, -15.6772],
    [2.0288, -15.6772],
    [2.0288, -1.0634],
    [-10.1388, -1.0634],
];
/// The slot's triangle in `(y, z)`.
const SLOT: [[f64; 2]; 3] = [[-12.0, -12.5889], [-2.221, -12.5889], [-12.0, -6.9431]];

/// The sketch plane as SolidCraft places it: sketch `u` world `y`, sketch `v` world `z`,
/// extruded along world `x`.
fn yz() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap()
}

/// `pts` in the sketch plane, extruded over `x` in `[-half, half]`.
fn prism(pts: &[[f64; 2]], half: f64, doc: Document) -> Brep {
    let p: Vec<Point2> = pts.iter().map(|q| Point2::new(q[0], q[1])).collect();
    let outer = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-half), Length::from_mm(half));
    extrude(&region, &yz(), span, &doc).unwrap().body
}

/// A bore of radius 4 and length 16 from `base` along `axis`, its seam on `+x` (SolidCraft's
/// frame for an axis off `x`): along the slot's side `x = 4`.
fn bore(base: [f64; 3], axis: [f64; 3], doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(base[0], base[1], base[2]),
        Vec3::new(axis[0], axis[1], axis[2]),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(&f, Length::from_mm(4.0), Length::from_mm(16.0), &doc)
        .unwrap()
        .body
}

/// `a` less `b`, checked whole.
fn cut(a: &Brep, b: &Brep, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(&got.body, &mut cx, Contacts::Radial).unwrap();
    got.body
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let v = scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    v.unwrap().value
}

/// The block `w` wide, bored, before and after the slot.
fn bored_and_slotted(w: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let block = prism(&BLOCK, 0.5 * w, doc);
    let straight = bore([0.0, -12.0, -12.5889], [0.0, 1.0, 0.0], doc);
    let slanted = bore(
        [0.0, -11.8809, -7.0119],
        [0.0, 0.866_025_302_838_276_1, -0.500_000_174_843_841_7],
        doc,
    );
    let bored = cut(&cut(&block, &straight, doc), &slanted, doc);
    let slotted = cut(&bored, &prism(&SLOT, 4.0, doc), doc);
    (bored, slotted)
}

#[test]
fn a_slot_tangent_to_two_bores_takes_the_slivers_beside_them() {
    // Derived (module docs): the block less the bores, 2258.248885576 - 755.369355512; the
    // slot takes 3.497203197 more.
    let (bored, slotted) = bored_and_slotted(12.7);
    let (before, after) = (volume(&bored), volume(&slotted));
    assert!((before - 1_502.879_530_064).abs() < 1e-6, "{before}");
    assert!((after - 1_499.382_326_868).abs() < 1e-6, "{after}");
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts(&bored), [18, 46, 30], "before the slot");
    // 20 faces, each a connected piece of one surface (the raster's count, module docs).
    assert_eq!(slotted.faces().count(), 20);
    // The slot's sides: the triangle between the bores' rulings and the block's front, in
    // `x = ±4`, `(y - y0) (y - y0) tan 30° / 2` with the slot's own slope.
    let [[y0, _], ..] = BLOCK;
    let [[_, floor], [apex, _], [far, top]] = SLOT;
    let slope = (top - floor) / (apex - far);
    let side = 0.5 * (apex - y0) * (apex - y0) * slope;
    let sides: Vec<f64> = slotted
        .faces()
        .filter(|f| matches!(&f.record().surface, Surface::Plane(p) if (p.frame().origin().x.abs() - 4.0).abs() < 1e-12))
        .map(|f| {
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            scx_mass::face_area(f, acc, &mut Scratch::new(), &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value
        })
        .collect();
    assert_eq!(sides.len(), 2, "{sides:?}");
    for a in sides {
        assert!((a - side).abs() < 1e-6, "{a} against {side}");
    }
}

#[test]
fn a_wider_block_adds_its_own_slab() {
    // SolidCraft's `w = 14 mm`: 1.3 mm more of the plain block, 231.159334744 mm³.
    let (_, slotted) = bored_and_slotted(14.0);
    let v = volume(&slotted);
    assert!((v - 1_730.541_661_612).abs() < 1e-6, "{v}");
}
