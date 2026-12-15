// Written for solidcorex. Apache-2.0.
//! A whole cylinder wall between two planes square to its axis moved by one Boolean with the
//! ring between its radii (the pin's `offset_complete_cylinder`, #27064; row PF3900): the
//! pin's ring tests (`solidcore-ops` `offset/tests.rs`), and the two pins of #25285 parted by
//! 0.01, one pin's side moved out 0.02 into the other.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn bx(lo: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&at(lo), size.map(mm), cx).unwrap().body)
}

fn cyl(o: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&at(o), mm(r), mm(h), cx).unwrap().body)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx).unwrap().body)
}

/// The pin's test block, 30 x 20 x 10 from the origin, and its volume.
fn block() -> Brep {
    bx([0.0; 3], [30.0, 20.0, 10.0])
}

const ABC: f64 = 6000.0;

/// M6's hole, radius 2.5 at (15, 10), through [`block`].
fn drilled_block() -> Brep {
    op(
        &block(),
        &cyl([15.0, 10.0, -1.0], 2.5, 12.0),
        BooleanOp::Subtract,
    )
}

/// The one cylinder face of `b` about the axis through `(x, y)` along z.
fn wall(b: &Brep, x: f64, y: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => {
                let o = c.frame().origin();
                (o.x - x).abs() < 1e-9 && (o.y - y).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "cylinder faces about ({x}, {y})");
    found[0]
}

/// The wall about `(x, y)` of `b` moved `d`: a solid of `expected` volume (within the wall's
/// tolerance band) with the faces, edges and vertices it had; and whether the ring route was
/// chosen for it (the pin's `cylinder_rings` count, 1 or 0).
fn wall_moved(b: &Brep, (x, y): (f64, f64), d: f64, expected: f64, wall_area: f64) -> bool {
    let w = wall(b, x, y);
    let ring = scx_local::ring::choose(b, w, mm(d)).unwrap().is_some();
    let moved = with_cx(|cx| offset_faces(b, &[(w, mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("wall about ({x}, {y}) moved {d}: {e:?}"));
    let out = moved.body;
    let slack = b.resolution().xsect().mm() * wall_area;
    let measured = vol(&out);
    assert!(
        (measured - expected).abs() <= slack + 1e-9 * expected,
        "{measured} vs {expected} within {slack}"
    );
    let counts = |b: &Brep| [b.faces().len(), b.edges().len(), b.vertices().len()];
    assert_eq!(counts(&out), counts(b), "faces, edges and vertices");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    // The moved wall is the asked face in the result's lineage.
    let face = out
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if {
                let o = c.frame().origin();
                (o.x - x).abs() < 1e-9 && (o.y - y).abs() < 1e-9
            })
        })
        .unwrap()
        .id();
    assert!(
        moved
            .changes
            .faces
            .origins(face)
            .is_none_or(|os| os.contains(scx_brep::Origin::Face(w))),
        "the moved wall comes from the asked face"
    );
    ring
}

/// A through hole made smaller, as a modelled thread sizes its hole to the minor diameter
/// (M6, radius 2.5 to 2.458734): the ring between the radii added by one union.
#[test]
fn a_through_hole_made_smaller_is_filled_by_one_ring() {
    let b = drilled_block();
    let r = 2.458_734_f64;
    let ring = wall_moved(
        &b,
        (15.0, 10.0),
        2.5 - r,
        ABC - PI * r * r * 10.0,
        2.0 * PI * 2.5 * 10.0,
    );
    assert!(ring, "the ring's union");
}

/// The same hole made larger: the ring cut out by one difference, radius 3.
#[test]
fn a_through_hole_made_larger_is_cut_by_one_ring() {
    let b = drilled_block();
    let ring = wall_moved(
        &b,
        (15.0, 10.0),
        -0.5,
        ABC - PI * 9.0 * 10.0,
        2.0 * PI * 3.0 * 10.0,
    );
    assert!(ring, "the ring's difference");
}

/// The 30 x 20 x 10 block with a boss of radius 3 and height 10 at (15, 10) on its top,
/// turned from a block 20 high (the boss's top is the high block's plane).
fn turned_boss() -> Brep {
    let high = bx([0.0; 3], [30.0, 20.0, 20.0]);
    let above = bx([-1.0, -1.0, 10.0], [32.0, 22.0, 11.0]);
    let boss = cyl([15.0, 10.0, 9.0], 3.0, 13.0);
    let around = op(&above, &boss, BooleanOp::Subtract);
    op(&high, &around, BooleanOp::Subtract)
}

/// A blind hole, its floor square to its axis, and a boss either way: the direction comes
/// from the distance's sign and the side the material is on.
#[test]
fn a_blind_hole_and_a_boss_move_by_their_rings_either_way() {
    let blind = op(
        &block(),
        &cyl([15.0, 10.0, 4.0], 2.5, 7.0),
        BooleanOp::Subtract,
    );
    let r = 2.3_f64;
    let ring = wall_moved(
        &blind,
        (15.0, 10.0),
        0.2,
        ABC - PI * r * r * 6.0,
        2.0 * PI * 2.5 * 6.0,
    );
    assert!(ring, "the blind hole's ring");
    for (d, r) in [(0.5, 3.5_f64), (-0.5, 2.5_f64)] {
        let ring = wall_moved(
            &turned_boss(),
            (15.0, 10.0),
            d,
            ABC + PI * r * r * 10.0,
            2.0 * PI * 3.5 * 10.0,
        );
        assert!(ring, "the boss's ring, moved {d}");
    }
}

/// A hole cut through the block's side (its wall half a turn) is no whole wall: it moves the
/// general way. (The pin's second wall here, a boss under a primitive cylinder's cap stored
/// rounded, is not portable: scx's cylinder caps lie on their planes exactly.)
#[test]
fn a_half_hole_moves_the_general_way() {
    let b = op(
        &block(),
        &cyl([30.0, 10.0, -1.0], 2.5, 12.0),
        BooleanOp::Subtract,
    );
    let ring = wall_moved(
        &b,
        (30.0, 10.0),
        -0.5,
        ABC - 0.5 * PI * 9.0 * 10.0,
        PI * 3.0 * 10.0,
    );
    assert!(!ring, "no ring for the half hole");
}

/// A hole moved by less than its body's tolerance (from the review of #28584): no ring
/// between two radii that close, so the ring is not chosen.
#[test]
fn a_hole_moved_by_less_than_its_tolerance_takes_no_ring() {
    let b = drilled_block();
    let d = b.resolution().xsect().mm() / 4.0;
    let w = wall(&b, 15.0, 10.0);
    assert!(scx_local::ring::choose(&b, w, mm(d)).unwrap().is_none());
    // and a move of four tolerances takes it
    assert!(
        scx_local::ring::choose(&b, w, mm(4.0 * d * 4.0))
            .unwrap()
            .is_some()
    );
}

/// A hole whose top rim is split into two arcs (from the review of #28584): a box resting on
/// the block from x = 15, the hole's axis, imprinted, cuts the top face and the rim in two.
/// The ring maps one old rim onto one new rim, so such a wall moves the general way.
#[test]
fn a_hole_whose_rim_is_split_into_arcs_moves_the_general_way() {
    let lid = bx([15.0, -5.0, 10.0], [30.0, 30.0, 5.0]);
    let b = with_cx(|cx| {
        imprint(&drilled_block(), &lid, Imprint::EdgesAndFaces, cx)
            .unwrap()
            .body
    });
    let r = 2.458_734_f64;
    let ring = wall_moved(
        &b,
        (15.0, 10.0),
        2.5 - r,
        ABC - PI * r * r * 10.0,
        2.0 * PI * 2.5 * 10.0,
    );
    assert!(!ring, "a rim in two arcs");
}

/// Row PF3900 (`offset_replay`'s `issue25285-parted-pins-side-out`): the block `[-2, 2]^2 x [0, 1]`
/// with two pins of radius 0.07 hanging to z = -0.14 about (1.5, -+0.075), 0.01 apart; the
/// side of the pin about (1.5, -0.075) moved out 0.02 grows into the other pin. The ring's
/// union joins them: the block's 16 and the pins' 0.14 of two discs (radii 0.09 and 0.07,
/// centres 0.15 apart) less their lens.
#[test]
fn a_pin_grown_into_its_parted_neighbour_joins_it() {
    const R: f64 = 0.07;
    let (y, d) = (0.075, 0.02);
    let b = op(
        &op(
            &bx([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
            &cyl([1.5, -y, -0.14], R, 0.14),
            BooleanOp::Union,
        ),
        &cyl([1.5, y, -0.14], R, 0.14),
        BooleanOp::Union,
    );
    let w = wall(&b, 1.5, -y);
    assert!(scx_local::ring::choose(&b, w, mm(d)).unwrap().is_some());
    let out = with_cx(|cx| offset_faces(&b, &[(w, mm(d))], Join::Extend, cx))
        .unwrap()
        .body;
    let (r1, c) = (R + d, 2.0 * y);
    let a = (c * c + R * R - r1 * r1) / (2.0 * c);
    let lens = R * R * fmath::acos(a / R) - a * (R * R - a * a).sqrt()
        + r1 * r1 * fmath::acos((c - a) / r1)
        - (c - a) * (R * R - a * a).sqrt();
    let truth = 16.0 + 0.14 * (PI * (R * R + r1 * r1) - lens);
    let got = vol(&out);
    assert!((got - truth).abs() <= 1e-9 * truth, "{got} vs {truth}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}
