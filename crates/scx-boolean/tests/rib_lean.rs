// Written for solidcorex. Apache-2.0.
//! A pin standing on a block's underside beside a rib that leans off it by about the
//! resolution (PF4843, from PF3021's PF111 rib): the union in either order is one valid solid
//! of the pin's volume, the crevice between the pin's side and the rib's face closed where it
//! is thinner than the resolution (an opened mouth, PF2957).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).expect("accuracy"),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("volume")
    .value
}

fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).expect("frame")
}

/// The block, the pin r 0.07 whose side is `k` res short of `x = 1` (its seam on the touch
/// line), and the rib whose `x = 1` side leans `lean` res over its first 0.14.
fn operands(lean: f64, k: f64) -> [Brep; 3] {
    let doc = Document::default();
    let (r, res) = (0.07, doc.resolution().zone().mm());
    let block = made::block(
        &frame(Point3::new(-2.0, -2.0, 0.0), Vec3::Z, Vec3::X),
        [mm(4.0), mm(4.0), mm(1.0)],
        &doc,
    )
    .expect("block")
    .body;
    let pin = made::cylinder(
        &frame(Point3::new(1.0 - r - k * res, 0.0, -0.14), Vec3::Z, Vec3::X),
        mm(r),
        mm(0.15),
        &doc,
    )
    .expect("pin")
    .body;
    let t = lean * res / 0.14;
    let (s, c) = (t / (1.0 + t * t).sqrt(), 1.0 / (1.0 + t * t).sqrt());
    let rib = made::block(
        &frame(
            Point3::new(1.0, -1.0, -0.14),
            Vec3::new(s, 0.0, c),
            Vec3::new(c, 0.0, -s),
        ),
        [mm(0.4), mm(2.0), mm(0.2)],
        &doc,
    )
    .expect("rib")
    .body;
    [block, pin, rib]
}

fn union(a: &Brep, b: &Brep) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

fn check(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, Contacts::Refused).expect("valid");
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 1);
}

/// Each lean (in res) and pin stand-off `k` with the pin's volume for the union (solidcore
/// 45f4a1dfd5, both orders alike): the PF111 rib's lean 1 and lean -1 at k 1 were refused
/// Defect(Loops) in either order (the slot's arc crossing the pin's seam), lean 0.5 and 0.75
/// Defect(LooseSection) rib first (the mouth's line ending the zone off the rib's top edge).
const CASES: [(f64, f64, f64); 6] = [
    (1.0, 0.0, 16.114_166_561_417_51),
    (0.5, 0.0, 16.114_160_846_917_507),
    (-1.0, 1.0, 16.114_143_704_274_65),
    (0.25, 0.0, 16.114_157_989_721_075),
    (0.75, 0.0, 16.114_163_704_149_647),
    (2.0, 0.0, 16.114_177_990_846_077),
];

#[test]
fn rib_leaning_by_the_resolution_unions_beside_a_pin() {
    let res = Document::default().resolution().zone().mm();
    for (lean, k, pin_volume) in CASES {
        let [block, pin, rib] = operands(lean, k);
        // The rib's underside rises `s` per unit back from `x = 1` (`s` the lean's slope): over
        // the rib's 0.4 it falls `0.4 s`, which where inside the zone makes it one face with
        // the pin's underside at `z = -0.14`. Pin first, the face keeps the pin's plane and the
        // rib loses its wedge below it, `2 * 0.4 * 0.4 s / 2`; rib first, the rib's, and the
        // pin loses the slab its disc tilts by, `s * r * pi r^2` (r 0.07, the disc's centre
        // 0.07 back): lean 0.25 2.9e-6 and 1.9e-8, both inside the zone.
        let s = lean * res / 0.14;
        let merged = 0.4 * s.abs() < res;
        let (wedge, slab) = (0.16 * s, s * 0.07 * core::f64::consts::PI * 0.07 * 0.07);
        for pin_first in [true, false] {
            let (a, b) = if pin_first {
                (&pin, &rib)
            } else {
                (&rib, &pin)
            };
            let u = union(&block, a)
                .and_then(|u| union(&u, b))
                .unwrap_or_else(|e| panic!("lean {lean} k {k} pin first {pin_first}: {e}"));
            check(&u);
            let v = vol(&u);
            // The closed crevice adds about 1e-9: its section is under the zone across
            // +-1.2e-3 of the touch line (`y^2 / 2r`), 0.14 high.
            let near = |want: f64| (v - want).abs() <= 5e-9;
            let lost = if pin_first { wedge } else { slab };
            assert!(
                near(pin_volume) || (merged && near(pin_volume - lost)),
                "lean {lean} k {k} pin first {pin_first}: volume {v} against the pin's {pin_volume}"
            );
        }
    }
}
