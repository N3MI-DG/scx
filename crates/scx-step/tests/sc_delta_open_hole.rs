// Written for solidcorex. Apache-2.0.
//! SolidCraft `crates/kernel-solidcore/src/blend.rs::a_round_goes_all_the_way_round_the_rim_of_an_open_hole_after_step`
//! (#32169; row `PF5057`, batch D1), restated over scx's STEP writer and reader and its blend:
//! a blind hole that breaks out through a plate's side, written as STEP and read back, its rim
//! rounded all the way round. The truth is a closed form integrated here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::blend::Section;

/// SolidCraft's primitive cylinders' seam angle from their frame's x axis.
const SEAM_ANGLE: f64 = 0.6131;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn sound(what: &str, b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The plate [-30, 30] x [-30, 30] x [0, 12] less the hole of radius `r` and depth `deep`
/// about the upright axis at `(x, y)`, its seam as SolidCraft's primitives put it.
fn holed(x: f64, y: f64, r: f64, deep: f64) -> Brep {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let plate = Frame::new(Point3::new(-30.0, -30.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let plate = run(|cx| scx_make::block(&plate, [mm(60.0), mm(60.0), mm(12.0)], cx))
        .unwrap()
        .body;
    let seam = Vec3::new(fmath::cos(SEAM_ANGLE), fmath::sin(SEAM_ANGLE), 0.0);
    let f = Frame::new(Point3::new(x, y, 12.0 - deep), up, seam).unwrap();
    let hole = run(|cx| scx_make::cylinder(&f, mm(r), mm(deep + 1.0), cx))
        .unwrap()
        .body;
    run(|cx| boolean(&plate, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `b` written as STEP and read back.
fn through_step(b: &Brep) -> Brep {
    let text = run(|cx| {
        write_bodies(
            "test",
            &[Body::new("plate", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let mut imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built.remove(0).body
}

/// The edge of the part (not a seam) nearest `p`, which passes through it, and its tangent
/// chain (SolidCraft's `tangent_chain`).
fn rim_at(b: &Brep, p: Point3) -> Vec<EdgeId> {
    let part: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let mut fs = e.fins().map(|f| f.face);
            fs.next().is_none_or(|f0| fs.any(|f| f != f0))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let near =
        scx_bodyq::closest_to_point(b, &[], &part, p, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
    assert!(near.distance.mm() < 1e-6, "no edge at {p:?}");
    let scx_brep::Entity::Edge(e) = near.member else {
        panic!("not an edge: {near:?}")
    };
    let angles = ChainAngles {
        join: 2f64.to_radians(),
        smooth: 0.5f64.to_radians(),
        stop_where_creases_close: true,
    };
    tangent_edge_chain(b, &[e], &[], angles, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .edges
}

/// The area of the disc of radius `rho` on the side `x <= s` of a line `s` from its centre.
fn disc_short_of(rho: f64, s: f64) -> f64 {
    if s >= rho {
        return PI * rho * rho;
    }
    PI * rho * rho - (rho * rho * fmath::acos(s / rho) - s * (rho * rho - s * s).sqrt())
}

/// The volume a round of radius `f` of the rim of a hole of radius `r` takes, the hole's
/// axis `s` from the plate's side: at the depth `z = f (1 - cos t)` under the top the round
/// reaches out to `rho = r + f - f sin t`, so the volume is the integral over `t` in
/// `[0, pi / 2]` of the discs of radius `rho` less those of `r`, each cut off at the side,
/// times `dz = f sin t dt` (Simpson's rule; smooth in `t`).
fn removed(r: f64, f: f64, s: f64) -> f64 {
    let n = 512_u32;
    let dt = FRAC_PI_2 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let t = f64::from(i) * dt;
        let rho = r + f - f * fmath::sin(t);
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += w * (disc_short_of(rho, s) - disc_short_of(r, s)) * f * fmath::sin(t);
    }
    sum * dt / 3.0
}

/// SolidCraft `blend.rs::a_round_goes_all_the_way_round_the_rim_of_an_open_hole_after_step`:
/// the hole's radius, depth, axis to the side and round; SolidCraft's volumes removed (the
/// same closed form to 4 decimals) are checked against [`removed`] too. Rounded as built and
/// as read back from STEP, toward -x and toward -y.
#[test]
fn a_round_goes_all_the_way_round_the_rim_of_an_open_hole_after_step() {
    for (r, deep, to_side, f, listed) in [
        (8.0, 3.0, 7.0, 3.0, 84.2417),
        (8.0, 3.0, 7.0, 1.0, 9.1420),
        (6.0, 4.0, 5.0, 4.0, 113.0711),
        (6.0, 4.0, 5.5, 4.0, 118.6886),
        (4.0, 2.0, 3.5, 2.0, 18.9599),
        (5.0, 5.0, 4.5, 5.0, 158.2852),
        (10.0, 4.0, 9.0, 4.0, 190.7491),
    ] {
        let want = removed(r, f, to_side);
        assert!(
            (want - listed).abs() < 1e-4,
            "{want} vs SolidCraft's {listed}"
        );
        for side in [[-1.0, 0.0], [0.0, -1.0]] {
            let at = [side[0] * (30.0 - to_side), side[1] * (30.0 - to_side)];
            let built = holed(at[0], at[1], r, deep);
            let far = Point3::new(at[0] - side[0] * r, at[1] - side[1] * r, 12.0);
            for (how, body) in [
                ("built", built.clone()),
                ("read back", through_step(&built)),
            ] {
                let case = format!(
                    "{how}: radius {r}, depth {deep}, {to_side} from the side {side:?}, round {f}"
                );
                let rim = rim_at(&body, far);
                let ask = BlendAsk {
                    edges: rim,
                    size: Size::Radius(mm(f)),
                    section: Section::Circle,
                };
                let out = run(|cx| blend(&body, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                    .done
                    .body;
                sound(&case, &out);
                let off = vol(&body) - vol(&out);
                assert!((off - want).abs() < 1e-6, "{case}: {off} for {want}");
            }
        }
    }
}
