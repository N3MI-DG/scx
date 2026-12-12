// Written for solidcorex. Apache-2.0.
//! A plate with a round hole, less a tilted conical hole beside it whose generator runs along
//! the round hole a wall `w` away (PF3347, thin-review-3). The cone (radius 3 at its base,
//! 2 at 12 up, so half-angle `atan(1 / 12)`) is tilted by its half-angle so the generator
//! nearest the hole is vertical, square to the plate, at `w` from the hole's wall along the
//! line where the two walls are tangent.
//!
//! Under the zone (1e-5) the wall between the two holes is thinner than the resolution: gone
//! (Brett 12-12), pinched to an edge of four fins where the walls meet (ruling (b)), and the
//! result names and records it. Past the zone the wall stands.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

const R0: f64 = 3.0;
const R1: f64 = 2.0;
const H: f64 = 12.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plate `[0, 20]^2 x [0, 10]` less the round hole of radius 2.5 about `x = 10, y = 10`.
fn holed() -> Brep {
    let doc = Document::default();
    let plate = block(&up([0.0; 3]), [mm(20.0), mm(20.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let hole = cylinder(&up([10.0, 10.0, -1.0]), mm(2.5), mm(12.0), &doc)
        .unwrap()
        .body;
    run(&plate, &hole).unwrap().body
}

/// The conical tool whose generator nearest the hole is the vertical line `x = 10`,
/// `y = 12.5 + w`, its material on the far side of it from the hole.
fn cone_tool(w: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = ((R0 - R1) / H).atan().sin_cos();
    // Axis (0, -s, c); the side square to it, toward +y, (0, c, s). The rim point on its
    // far side, o - R0 (0, c, s), runs to the top rim's along h a - (R1 - R0)(0, c, s),
    // which is vertical for tan = (R0 - R1) / H.
    let g = Point3::new(10.0, 12.5 + w, -1.0);
    let o = g + Vec3::new(0.0, c, s) * R0;
    let f = Frame::new(o, Vec3::new(0.0, -s, c), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    cone(&f, [mm(R0), mm(R1)], mm(H), &doc).unwrap().body
}

fn run(a: &Brep, b: &Brep) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, BooleanOp::Subtract, &mut cx)?;
    scx_check::contract(&done.body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    Ok(done)
}

fn four_fins(b: &Brep) -> usize {
    b.edges().filter(|e| e.fins().len() == 4).count()
}

#[test]
fn a_wall_under_the_zone_beside_a_tilted_cone_hole_is_gone_named_and_recorded() {
    let holed = holed();
    for w in [1e-9, 5e-6] {
        let what = format!("w {w}");
        let done = run(&holed, &cone_tool(w)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(
            done.body.regions().filter(|r| r.is_solid()).count(),
            1,
            "{what}: solids"
        );
        assert_eq!(four_fins(&done.body), 1, "{what}: the pinch");
        crate::x::removal_recorded(&done, 0.0, &what);
    }
}

#[test]
fn a_wall_past_the_zone_beside_a_tilted_cone_hole_stands() {
    let done = run(&holed(), &cone_tool(2e-5)).unwrap();
    assert_eq!(four_fins(&done.body), 0);
    assert_eq!(crate::x::removed_named(&done), 0);
}
