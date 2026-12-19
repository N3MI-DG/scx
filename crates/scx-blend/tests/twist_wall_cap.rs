// Written for solidcorex. Apache-2.0.
//! Row PF5807 (split from PF5771, user `case_33` via the SolidCraft peer, 12-19): a disc r 12.5
//! notched by hexagons (circumradius 6, centres r 15, a vertex at r 9 towards the axis), swept
//! 20 up with a 60 degree twist, cut to the sphere r 14 about (0, 0, 10), then one notch wall's
//! edge with the top cap rounded r 1.
//!
//! The round's end at the notch bottom is cut by the other notch wall, a procedural twisted
//! sweep, continued past its face: the cap rail's end there lies on that wall's surface past
//! the notch bottom line. No patch enclosure reads a procedural's net, so the rib is marched,
//! the pin's route (`calc_fillet_int_side_face` on the corner's extended surface, its
//! two-point march). The far end is cut by the sphere. Volumes are the pin's (solidcore at
//! a04dce878a, every upstream fix on, `sweep_controlled` + `make_sphere` + `blend`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn rot(p: (f64, f64), deg: f64) -> Point2 {
    let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
    Point2::new(p.0 * c - p.1 * s, p.0 * s + p.1 * c)
}

/// The disc r 12.5 less the hexagon notches `ks` (notch `k` centred at 90 + 60k degrees),
/// swept from z 0 to 20 with a 60 degree twist.
fn swept(ks: &[u32], doc: Document) -> Brep {
    let s3 = 3.0_f64.sqrt();
    // where the hexagon's lower sides cross the circle: x^2 + (9 + x / sqrt 3)^2 = 12.5^2
    let (a, b, c) = (1.0 + 1.0 / 3.0, 18.0 / s3, 81.0 - 156.25);
    let x = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
    let y = 9.0 + x / s3;
    let mut segs = Vec::new();
    for (i, &k) in ks.iter().enumerate() {
        let d = 60.0 * f64::from(k);
        let next = 60.0 * f64::from(ks[(i + 1) % ks.len()]);
        let q = rot((-x, y), d);
        segs.push(Segment::line(rot((x, y), d), rot((0.0, 9.0), d)));
        segs.push(Segment::line(rot((0.0, 9.0), d), q));
        segs.push(Segment::arc(
            Point2::new(0.0, 0.0),
            q,
            rot((x, y), next),
            Sense::Forward,
        ));
    }
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 20.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: 60.0_f64.to_radians(),
        ..Shape::PLAIN
    });
    sweep(
        &region,
        &Frame::WORLD,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// [`swept`] cut to the sphere r 14 about (0, 0, 10): the top cap is a disc r 9.80.
fn capped(ks: &[u32]) -> Brep {
    let doc = Document::default();
    let body = swept(ks, doc);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, Length::from_mm(14.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    boolean(
        &body,
        &ball,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge nearest `q`, and its length.
fn edge_near(body: &Brep, q: Point3) -> (EdgeId, f64) {
    let mut best = (f64::INFINITY, None, 0.0);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let at =
                |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / 400.0);
            let len: f64 = (1..=400).map(|i| (at(i) - at(i - 1)).length()).sum();
            for i in 0..=400 {
                let d = (at(i) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()), len);
                }
            }
        }
    }
    assert!(best.0 < 0.5, "no edge at {q:?}: {}", best.0);
    (best.1.unwrap(), best.2)
}

fn round(b: &Brep, edge: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let asks = vec![BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

/// The body's volume, its Full check clean.
fn sound_volume(b: &Brep) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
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

/// A point on the wall|cap edge of notch 1 (at 150 degrees, turned to 210 at the top).
const CAP_PICK: Point3 = Point3::new(-7.964_033_716_436_996, -4.598_062_345_363_274, 20.0);

/// Rounds notch 1's wall|cap edge r 1 on the body with notches `ks`, and checks it against the
/// pin's volume before and after: one face more, Full clean, the round's volume within the
/// tolerance it is built to over its band (the edge's length by the quarter circle's
/// length), and the pin's own within the same.
fn wall_cap_round(ks: &[u32], pin_capped: f64, pin_round: f64) {
    let b = capped(ks);
    let before = sound_volume(&b);
    let (edge, len) = edge_near(&b, CAP_PICK);
    let tol = b.resolution().approx().mm();
    // the capped body: the sphere cut's sections are the boolean's, within its tolerance
    // over the cap and side areas (both under 2000 mm^2)
    assert!(
        (before - pin_capped).abs() < tol * 2000.0,
        "capped V {before}, pin {pin_capped}"
    );
    let g = round(&b, edge, 1.0).unwrap().done.body;
    assert_eq!(g.faces().count(), b.faces().count() + 1);
    let after = sound_volume(&g);
    let band = len * core::f64::consts::FRAC_PI_2;
    let (got, want) = (before - after, pin_capped - pin_round);
    assert!(
        (got - want).abs() < 2.0 * tol * band,
        "round took {got}, pin {want} (V {after}, pin {pin_round}; tol {tol}, band {band})"
    );
}

/// The minimal case: one notch, its wall|cap edge rounded.
#[test]
fn twisted_wall_cap_round_ends_on_the_other_wall() {
    wall_cap_round(&[1], 8_888.659_870, 8_888.471_930);
}

/// The SolidCraft peer's case (PF5771's neighbour without the notch-bottom round): six
/// notches, pin V 7477.382619 (the peer's README too).
#[test]
fn six_notch_twisted_wall_cap_round() {
    wall_cap_round(&[0, 1, 2, 3, 4, 5], 7_477.570_559, 7_477.382_619);
}
