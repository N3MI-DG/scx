// Written for solidcorex. Apache-2.0.
//! PF2712: a double helical gear as the union of a twisted sweep of an involute gear's
//! outline and its mirror across their shared end cap. Each cap edge leaves its vertex on the
//! other half's wall at the wall's corner; stage 2's span there is the band about the vertex,
//! which the Boolean once read as a piece lying on the wall (a `LooseSpan` for one hand of
//! helix, an `UndecidedSpan` for the other).
#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::{Surface, uv_twin_gap};
use scx_teeth::InvoluteRack;
use scx_teeth::section::outline_loop;

/// The gear's length per half, mm; the halves meet at its end cap `z = LEN`.
const LEN: f64 = 5.0;

/// One half: the outline of a module 2 involute spur gear of `teeth`, swept `LEN` up `z` with
/// the twist of a helix angle of `helix_deg` at the pitch circle.
fn half(teeth: u32, helix_deg: f64) -> Brep {
    let doc = Document::default();
    let cut = InvoluteRack::spur(2.0, teeth)
        .cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let ring = outline_loop(
        &cut.outline().unwrap(),
        0.0,
        1e-3,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let region = Region::new(ring.segments, vec![], doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, LEN),
        }],
        doc.resolution(),
    )
    .unwrap();
    // The pitch radius is `teeth` (module 2): the twist is `LEN tan(helix) / r`.
    let shape = Shape {
        twist: LEN * helix_deg.to_radians().tan() / f64::from(teeth),
        ..Shape::PLAIN
    };
    sweep(
        &region,
        &plane,
        &path,
        &PathFrame::Shaped(shape),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// `a` mirrored across the end cap `z = LEN`.
fn mirrored(a: &Brep) -> Brep {
    let doc = Document::default();
    let m = Affine::reflection(Point3::new(0.0, 0.0, LEN), Vec3::Z).unwrap();
    let mut d = a.edit();
    d.transform(&m, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-8).unwrap());
    mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
    .abs()
}

/// The union of `a` and its mirror: one solid the full check finds nothing in, twice `a`'s
/// volume.
#[track_caller]
fn doubles(a: &Brep) {
    let doc = Document::default();
    let b = mirrored(a);
    let made = boolean(a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc)).unwrap();
    // The check leaves pairs of a twisted sweep's walls undecided at its precision, as it
    // does on one half alone: those are allowed here, findings are not.
    let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.class == Class::Solid,
        "{:?}",
        check.list
    );
    let (got, want) = (volume(&made.body), 2.0 * volume(a));
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "volume {got}, twice a half {want}"
    );
}

#[test]
fn a_double_helical_gear_unions_its_mirrored_halves() {
    doubles(&half(6, 20.0));
}

#[test]
fn a_double_helical_gear_of_the_other_hand_unions_its_mirrored_halves() {
    doubles(&half(8, -15.0));
}

/// The halves with an off-centre bore cut through each before the union, as a part built
/// from the sketch cuts it.
#[test]
fn a_double_helical_gear_with_an_off_centre_bore_unions_its_mirrored_halves() {
    let doc = Document::default();
    let gear = half(8, -15.0);
    let at = Frame::new(Point3::new(2.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let bore = cylinder(
        &at,
        Length::from_mm(2.5),
        Length::from_mm(LEN + 2.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let a = boolean(
        &gear,
        &bore,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    doubles(&a);
}

/// Row PF4180: a double helical gear and its own mirror across its middle (as an edit that
/// moves a body over itself makes) union to the gear. Each wall of one lies on a wall of the
/// other as one path sweep under two placements a rounding apart (one half's mirror composed
/// with the mirror back), each cap on a cap: the copy is the gear, and the union is the gear
/// as it stands, with no stage run (the pin runs its stages, 434G instructions on
/// SolidCraft's gear).
#[test]
fn a_double_helical_gear_unions_its_own_mirror_to_itself() {
    let doc = Document::default();
    let a = half(6, 20.0);
    let gear = boolean(
        &a,
        &mirrored(&a),
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut plain = PlainCx::with_budget(1 << 30);
    let made = boolean(
        &gear,
        &mirrored(&gear),
        BooleanOp::Union,
        &mut plain.cx(&doc),
    )
    .unwrap();
    let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.class == Class::Solid,
        "{:?}",
        check.list
    );
    let (got, want) = (volume(&made.body), volume(&gear));
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "volume {got}, the gear's {want}"
    );
    // One body: the closed form, no stage run.
    assert_eq!(plain.charged(), 0);
    let ids = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
    assert_eq!(ids(&made.body), ids(&gear));
}

/// Row PF4180, the walls alone: the gear with a boss on its top, mirrored across its middle,
/// is not the gear (the boss is below it now, and the bottom cap holds the boss's rim), so the
/// union goes through the stages. Each twisted wall of one still lies on a wall of the other
/// under a placement a rounding apart: stage 4 reads those pairs as one surface and leaves
/// every other pair of the two copies' walls to stage 2's shared edges. The union is the
/// mirrored body, which holds the gear.
#[test]
fn a_double_helical_gear_unions_a_mirrored_copy_with_a_boss() {
    let doc = Document::default();
    let a = half(6, 20.0);
    let gear = boolean(
        &a,
        &mirrored(&a),
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let at = Frame::new(Point3::new(0.0, 0.0, 2.0 * LEN - 1.0), Vec3::Z, Vec3::X).unwrap();
    let boss = cylinder(
        &at,
        Length::from_mm(2.0),
        Length::from_mm(3.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let bossed = boolean(&gear, &boss, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = mirrored(&bossed);
    let mut plain = PlainCx::with_budget(1 << 30);
    let made = boolean(&gear, &b, BooleanOp::Union, &mut plain.cx(&doc)).unwrap();
    let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.class == Class::Solid,
        "{:?}",
        check.list
    );
    let (got, want) = (volume(&made.body), volume(&bossed));
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "volume {got}, the bossed gear's {want}"
    );
    eprintln!(
        "GC charged {} faces {}",
        plain.charged(),
        made.body.faces().len()
    );
}

/// Row PF4180: a twisted wall and the same wall mirrored and mirrored back are one surface on
/// one uv a rounding apart ([`uv_twin_gap`]); moved 1 mm along the axis as well, the bound is
/// at least the 1 mm.
#[test]
fn a_twisted_wall_mirrored_back_is_one_surface_on_one_uv() {
    let doc = Document::default();
    let a = half(6, 20.0);
    let back = mirrored(&mirrored(&a));
    let mut d = back.edit();
    d.transform(&Affine::translation(Vec3::new(0.0, 0.0, 1.0)), &doc)
        .unwrap();
    let up = d.finish(&doc).unwrap().0;
    let mut walls = 0;
    for (f, (g, h)) in a.faces().zip(back.faces().zip(up.faces())) {
        if !matches!(f.surface(), Surface::Procedural(_)) {
            continue;
        }
        let over = || f.bounding_box();
        let near = uv_twin_gap(f.surface(), g.surface(), over).unwrap();
        assert!(near <= 1e-9, "{near}");
        let far = uv_twin_gap(f.surface(), h.surface(), over).unwrap();
        assert!(far >= 1.0, "{far}");
        walls += 1;
    }
    assert!(walls > 0);
}

/// Each use on a twisted wall of `b`: the count certified and the count in all.
fn wall_certificates(b: &Brep) -> (usize, usize) {
    let mut kept = 0;
    let mut all = 0;
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Procedural(_)) {
            continue;
        }
        for u in f.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
            all += 1;
            kept += usize::from(
                u.bound()
                    .is_some_and(|r| matches!(r.basis, Basis::Certified(_))),
            );
        }
    }
    (kept, all)
}

/// Row PF4157: a mirror, and a mirror placed again by a shift, keep every certificate a
/// twisted wall's uses hold: the moved walls' placement is composed with the map, and each
/// kept bound carries that composition's rounding at the use. The full check confirms each
/// kept bound by its own search; the union then reads them instead of searching each use of
/// the mirrored walls again.
#[test]
fn a_mirror_keeps_the_twisted_walls_certificates() {
    let doc = Document::default();
    let a = half(8, -15.0);
    let (held, all) = wall_certificates(&a);
    assert!(held > 0, "{held} of {all} certified on a");
    let b = mirrored(&a);
    let shift = Affine::translation(Vec3::new(30.0, -40.0, 50.0));
    let mut d = b.edit();
    d.transform(&shift, &doc).unwrap();
    let c = d.finish(&doc).unwrap().0;
    for (name, m) in [("mirrored", &b), ("mirrored and shifted", &c)] {
        assert_eq!(wall_certificates(m), (held, all), "{name}");
        let check = scx_check::check(m, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(
            check.list.is_empty() && check.class == Class::Solid,
            "{name}: {:?}",
            check.list
        );
    }
}
