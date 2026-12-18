// Written for solidcorex. Apache-2.0.
//! repin-c15, the pin's #34708 (`a_torus_face_moved_past_its_hole_is_trimmed_at_its_axis`):
//! Offset Face on a whole torus's one face, by more than its hole (minor radius plus distance
//! past the major radius), is the solid's offset: the tube's section kept outside the axis
//! and turned a whole turn (the spindle apple), not the tube crossing itself through the
//! axis. Short of the hole it is the torus of the grown tube (Pappus).
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_offset::{Join, offset_faces};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol_area(b: &Brep) -> (f64, f64) {
    let acc = || RelAccuracy::new(1e-12).unwrap();
    let v = volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let a = area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (v.unwrap().value, a.unwrap().value)
}

#[track_caller]
fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
}

/// The torus of major radius 4 and minor 2, its one face moved `by`.
fn moved(by: f64) -> Brep {
    let made = scx_make::torus(
        &Frame::WORLD,
        Length::from_mm(4.0),
        Length::from_mm(2.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let done = with_cx(|cx| {
        offset_faces(
            &made.body,
            &[(made.faces.face, Length::from_mm(by))],
            Join::Extend,
            cx,
        )
    })
    .unwrap();
    let r = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "moved {by}: {r:?}");
    done.body
}

/// Moved 3: the disc of radius 5 about (4, 0) less the segment past the axis, turned (Pappus
/// over the disc less the segment, its centroid `seg_x`); its area the arc outside the axis
/// turned. Moved 1: the torus of tube 3, `V = 2 pi^2 R t^2`, `A = 4 pi^2 R t`.
#[test]
fn a_torus_face_moved_past_its_hole_is_trimmed_at_its_axis() {
    let (big, t) = (4.0_f64, 5.0_f64);
    let h = (t * t - big * big).sqrt();
    let seg = t * t * fmath::acos(big / t) - big * h;
    let seg_x = big - 2.0 * h * h * h / (3.0 * seg);
    let v = 2.0 * PI * (PI * t * t * big - seg * seg_x);
    let half = fmath::acos(-big / t);
    let a = 2.0 * PI * (2.0 * t * half) * (big + t * fmath::sin(half) / half);
    let (gv, ga) = vol_area(&moved(3.0));
    close("V past the hole", gv, v);
    close("A past the hole", ga, a);

    let t = 3.0_f64;
    let (gv, ga) = vol_area(&moved(1.0));
    close("V short of the hole", gv, 2.0 * PI * PI * big * t * t);
    close("A short of the hole", ga, 4.0 * PI * PI * big * t);
}
