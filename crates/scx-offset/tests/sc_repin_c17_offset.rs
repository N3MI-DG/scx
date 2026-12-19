// Written for solidcorex. Apache-2.0.
//! Offsets from SolidCraft's tests in the pin's repin-c17 range (a04dce878a), as geometry
//! checks.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::acos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_sheet, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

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

/// The regular tetrahedron of edge `6 √2` on alternate corners of the cube `[-3, 3]^3`:
/// volume 72.
fn tetrahedron() -> Brep {
    let corners = [
        Point3::new(3.0, 3.0, 3.0),
        Point3::new(3.0, -3.0, -3.0),
        Point3::new(-3.0, 3.0, -3.0),
        Point3::new(-3.0, -3.0, 3.0),
    ];
    let rings: [[usize; 3]; 4] = [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]];
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// SolidCraft's `a_tetrahedron_pocket_saved_by_0_67_1_at_a_small_gap_reopens_at_steiners_volume`
/// (#35121, on the pin's #34716 corner balls), its kernel half: a regular tetrahedron of edge
/// `e = 6 √2` grown by `d` with round joins is Steiner's parallel body,
/// `72 + 72 √3 d + 3 e θ d^2 + 4/3 π d^3`, `θ = π - acos(1/3)` the turn across each edge (the
/// faces' area `√3 e^2`, six edges each rounded through `θ`, four corner balls making one
/// whole ball). At the saved design's gap, 0.03, and at 1.
#[test]
fn a_regular_tetrahedron_grown_round_is_steiners_body() {
    let e = 6.0 * 2.0_f64.sqrt();
    let th = PI - acos(1.0 / 3.0);
    let t = tetrahedron();
    assert!((vol(&t) - 72.0).abs() <= 1e-10, "{}", vol(&t));
    for d in [0.03, 1.0] {
        let want =
            72.0 + 72.0 * 3.0_f64.sqrt() * d + 3.0 * e * th * d * d + 4.0 * PI * d * d * d / 3.0;
        let grown = with_cx(|cx| offset_sheet(&t, Length::from_mm(d), Join::Round, cx))
            .unwrap_or_else(|err| panic!("{d}: {err:?}"))
            .body;
        let class = with_cx(|cx| scx_check::check(&grown, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{d}");
        let got = vol(&grown);
        assert!((got - want).abs() <= 1e-9 * want, "{d}: {got} vs {want}");
    }
}

/// The pin's #34287 (`a_box_with_rounded_vertical_edges_is_shelled_by_the_route`,
/// `a_shelled_rounded_block_s_inner_walls_are_its_faces_offsets`): a 95 x 66 x 24 block
/// whose vertical edges are rounded 6, shelled 2 in, open at the top, is 19 faces: the 10
/// outer, the 9 inner walls the outer ones' offsets (planes, and cylinders of radius 4). Its
/// volume is the rounded rectangle's area `w d - (4 - π) r^2` times the height, less the
/// inner one's (`w - 2t`, `d - 2t`, `r - t`) times `h - t`.
#[test]
fn a_block_with_rounded_vertical_edges_shells_open_at_the_top() {
    let (w, d, h, r, t) = (95.0, 66.0, 24.0, 6.0, 2.0);
    let p = Point2::new;
    let doc = Document::default();
    let region = Region::new(
        vec![
            Segment::line(p(r, 0.0), p(w - r, 0.0)),
            Segment::arc(p(w - r, r), p(w - r, 0.0), p(w, r), Sense::Forward),
            Segment::line(p(w, r), p(w, d - r)),
            Segment::arc(p(w - r, d - r), p(w, d - r), p(w - r, d), Sense::Forward),
            Segment::line(p(w - r, d), p(r, d)),
            Segment::arc(p(r, d - r), p(r, d), p(0.0, d - r), Sense::Forward),
            Segment::line(p(0.0, d - r), p(0.0, r)),
            Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), Sense::Forward),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made = with_cx(|cx| {
        scx_make::extrude(
            &region,
            &frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(h)),
            cx,
        )
    })
    .unwrap();
    assert_eq!(made.body.faces().len(), 10);
    let top = made.faces.end;
    let shelled = with_cx(|cx| shell(&made.body, &[top], Length::from_mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let class = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(shelled.faces().len(), 19);
    let mut radii: Vec<f64> = shelled
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            Surface::Plane(_) => None,
            other => panic!("a face of another kind: {other:?}"),
        })
        .collect();
    radii.sort_by(f64::total_cmp);
    assert_eq!(radii, [4.0, 4.0, 4.0, 4.0, 6.0, 6.0, 6.0, 6.0]);
    let area = |w: f64, d: f64, r: f64| w * d - (4.0 - PI) * r * r;
    let want = area(w, d, r) * h - area(w - 2.0 * t, d - 2.0 * t, r - t) * (h - t);
    let got = vol(&shelled);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}
