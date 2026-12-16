// Written for solidcorex. Apache-2.0.
//! The pin's #33487 (tangency-labs/solidcore#3466, T-7053; `solidcore-ops/tests/blend.rs`
//! `pinched_floor`, row PF4852): a round or chamfer of a boss's foot where the boss's side
//! touches the rim of the plate it stands on, tangent, so the plate's top beside the foot
//! narrows to a point there. Within the blend's reach of that point the top is narrower than
//! the blend: the blend keeps its size, and the plate's side, carried on up past its rim,
//! trims what it adds, so it dies out at the point (a tangent cliff, [`scx_blend`]'s
//! `cliff::tangent_cliff`, whose cliff here is the plate's cylinder). Before, this was
//! refused as a face that narrows to a point.
//!
//! The added volume is the pin test's oracle: about the boss's axis the blend's section is
//! `height` tall above the top at the distance `rho`, its points within the disc's cylinder
//! over the angles where `rho^2 + 2 off rho cos(phi) + off^2 <= PLATE^2`, exactly; the
//! integral in the section's parameter is the midpoint rule on 400000 points.
//!
//! Also the pin's `kernel_cases.rs` `tangent_cliff_and_a_separate_concave_blend_build_together`
//! (#33487 changed it from refused to built) and SolidCraft's
//! `a_round_beside_a_face_that_narrows_to_a_point_builds_trimmed_by_the_rim`
//! ([`crate::sc_smlib_blend`]). The pin's `the_ticket_7053_round_of_the_mirrored_boss_foot_builds_trimmed`
//! is the difftest kernel case `7053-fillet-boss-foot-touching-its-plate-rim`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The plate's radius (a disc 5 thick about the z axis) and the boss's (3 high on its top).
const PLATE: f64 = 10.0;
const BOSS: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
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

/// A cylinder of `r` and height `h` standing on `base` along `axis`, its seam along `x`.
fn cyl(base: [f64; 3], axis: Vec3, x: Vec3, r: f64, h: f64) -> Brep {
    let frame = Frame::new(Point3::new(base[0], base[1], base[2]), axis, x).unwrap();
    made::cylinder(&frame, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A disc of radius [`PLATE`] from z = 0 to 5, with a boss of radius [`BOSS`] from z = 5 to 8
/// on its top, the boss's axis `off` along x from the disc's. At `off` = 5 the boss's side
/// touches the disc's from inside at (10, 0, 5).
fn boss_on_disc(off: f64) -> Brep {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    union(
        &cyl([0.0; 3], z, x, PLATE, 5.0),
        &cyl([off, 0.0, 5.0], z, x, BOSS, 3.0),
    )
}

/// The edges lying on the circle of `r` about the vertical through `c`, at `c`'s height.
fn on_circle(body: &Brep, c: Point3, r: f64) -> Vec<EdgeId> {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.9].iter().all(|&s| {
                let q = curve.point(interval.min() + s * (interval.max() - interval.min()));
                (q.z - c.z).abs() < 1e-6 && (fmath::hypot(q.x - c.x, q.y - c.y) - r).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!found.is_empty(), "no edge on the circle about {c:?}");
    found
}

/// The pin test's `added`: the volume a blend of the boss's foot adds, less what lies
/// outside the disc's side carried on past its rim (the module docs). `section(t)` gives,
/// for `t` in [0, 1], `(rho, d rho / d t, height)`.
fn added(off: f64, section: impl Fn(f64) -> (f64, f64, f64)) -> f64 {
    let angle = |rho: f64| {
        let c = (PLATE * PLATE - rho * rho - off * off) / (2.0 * off * rho);
        if c >= 1.0 {
            TAU
        } else if c <= -1.0 {
            0.0
        } else {
            TAU - 2.0 * fmath::acos(c)
        }
    };
    let n = 400_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        let (rho, drho, height) = section((f64::from(i) + 0.5) / f64::from(n));
        sum += rho * angle(rho) * height * drho.abs();
    }
    sum / f64::from(n)
}

/// A round's section: the square of side `r` in the corner less the ball's quarter disc,
/// through the ball's angle `theta = t pi / 2`: at `rho = BOSS + r (1 - sin theta)` it is
/// `r (1 - cos theta)` tall.
fn round_section(r: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    move |t: f64| {
        let theta = t * FRAC_PI_2;
        (
            BOSS + r * (1.0 - fmath::sin(theta)),
            r * fmath::cos(theta) * FRAC_PI_2,
            r * (1.0 - fmath::cos(theta)),
        )
    }
}

/// An equal chamfer's section: the right triangle of legs `d` in the corner.
fn chamfer_section(d: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    move |t: f64| (BOSS + d * t, d, d * (1.0 - t))
}

/// The blend of the boss's foot on [`boss_on_disc`] at `off`: built, Full clean and one solid,
/// its added volume within 1e-7 relative of [`added`] (the pin test's bound).
fn foot_blend_adds(off: f64, round: bool, size: f64, expect: f64) {
    let at = format!(
        "off {off} {} {size}",
        if round { "round" } else { "chamfer" }
    );
    let b = boss_on_disc(off);
    let before = vol(&b);
    let ask = BlendAsk {
        edges: on_circle(&b, Point3::new(off, 0.0, 5.0), BOSS),
        size: if round {
            Size::Radius(mm(size))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(size)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    let got = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{at}: {e:?}"))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "{at}");
    let add = vol(&got) - before;
    assert!(
        (add - expect).abs() <= 1e-7 * expect,
        "{at}: added {add}, the trimmed blend's {expect}"
    );
}

#[test]
fn a_round_of_a_boss_foot_touching_the_plate_rim_dies_out_at_the_touch() {
    for r in [1.0, 0.2] {
        foot_blend_adds(BOSS, true, r, added(BOSS, round_section(r)));
    }
}

/// The same trim as a boss just short of the rim, where the top is narrower than the round but
/// never closes: the round at the touch is that one's limit.
#[test]
fn a_round_of_a_boss_foot_just_short_of_the_rim_is_trimmed_the_same_way() {
    for off in [4.9, 5.0 - 1e-6] {
        foot_blend_adds(off, true, 1.0, added(off, round_section(1.0)));
    }
}

#[test]
fn a_chamfer_of_a_boss_foot_touching_the_plate_rim_dies_out_at_the_touch() {
    let d = 1.0;
    foot_blend_adds(BOSS, false, d, added(BOSS, chamfer_section(d)));
}

/// The oracle itself: away from the rim nothing is trimmed, and the whole round's ring is
/// Pappus's, the section `(1 - pi/4) r^2` about its centroid `r (5/6 - pi/4) / (1 - pi/4)` out
/// from the boss's side.
#[test]
fn the_trimmed_volume_oracle_is_pappus_where_nothing_is_trimmed() {
    let r = 1.0;
    let area = (1.0 - FRAC_PI_4) * r * r;
    let centroid = BOSS + r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let ring = TAU * centroid * area;
    let rel = |a: f64, b: f64| (a - b).abs() / b.abs();
    assert!(rel(added(3.0, round_section(r)), ring) < 1e-9);
    assert!(added(BOSS, round_section(r)) < ring - 0.8);
}

/// The pin's `tangent_cliff_and_a_separate_concave_blend_build_together` (#33487): a 12 x 12
/// x 9 plate with an R3 cylinder whose side touches the plate's side `x = 3` and an R1 inset
/// cylinder 6 away. Chamfers 0.75 of both feet build together, and each adds what it adds
/// alone (their bands stay 0.5 apart), to 1e-9 of the operand. Before, the pin refused the
/// two together (`NoRoom`).
#[test]
fn tangent_cliff_and_a_separate_concave_blend_build_together() {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(-9.0, -6.0, -9.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plate = made::block(&at, [mm(12.0), mm(12.0), mm(9.0)], &doc)
        .unwrap()
        .body;
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let body = union(
        &union(&plate, &cyl([0.0, 0.0, -1.0], z, x, 3.0, 18.0)),
        &cyl([-6.0, 0.0, -1.0], z, x, 1.0, 18.0),
    );
    let feet = [
        on_circle(&body, Point3::new(0.0, 0.0, 0.0), 3.0),
        on_circle(&body, Point3::new(-6.0, 0.0, 0.0), 1.0),
    ];
    let apply = |edges: Vec<EdgeId>| {
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(0.75))),
            section: Section::Chord,
        };
        let got = with_cx(|cx| blend_with(&body, &[ask], &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body;
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid);
        got
    };
    let before = vol(&body);
    let alone: f64 = feet.iter().map(|f| vol(&apply(f.clone())) - before).sum();
    let both = vol(&apply(feet.concat())) - before;
    assert!(
        (both - alone).abs() <= 1e-9 * before,
        "together {both}, alone {alone}"
    );
}
