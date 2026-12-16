// Written for solidcorex. Apache-2.0.
//! Shared by the `probe3_b2_*` tests: the pin boolean tests' own checks (a result passes the
//! Full check with nothing undecided, has the closed form's volume) and a frame helper.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// A length in mm.
pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` with axis `z` and x direction `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The volume of `b`, to a relative accuracy of 1e-10.
pub fn volume(b: &Brep) -> f64 {
    if b.faces().count() == 0 {
        return 0.0;
    }
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` passes the Full check with nothing undecided.
pub fn full_clean(b: &Brep, tag: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{tag}: {r:?}");
}

/// The boolean `op` of `a` and `b`, which must not refuse.
pub fn run(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body
}

/// `b` written to a record and read back (the pin tests' `to_record` / `from_record`).
pub fn roundtrip(b: &Brep) -> Brep {
    let bytes = scx_record::encode(b).unwrap();
    scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// Simpson's rule for `f` over `[a, b]` with `n` (even) panels.
pub fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}
