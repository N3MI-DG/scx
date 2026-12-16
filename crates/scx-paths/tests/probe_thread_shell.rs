// Written for solidcorex. Apache-2.0.
//! Rows PF4955 (the cases) and PF4976 (the port): the pin's own cases of #31523 (issue
//! #29710): a modelled thread on a post narrower than twice the wall, shelled closed. The post
//! holds no cavity, so the shell takes out the block's inset alone, whatever the post's shape.
//! The threaded post's flank offset folds; the shell takes the post off as a thin feature
//! (its screw faces read by their nets, the flank running out on the block's top read by its
//! edges: `scx_offset::thin`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};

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
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's `groove`: the ISO external thread's groove for `major` diameter and `pitch`,
/// from its root out past the shaft, wound `turns` turns up z from `base`.
fn groove(major: f64, pitch: f64, base: f64, turns: f64) -> Brep {
    let h = pitch * 3f64.sqrt() / 2.0;
    let slope = 1.0 / 3f64.sqrt();
    let (root, out) = (major / 2.0 - 5.0 * h / 8.0, major / 2.0 + 0.05 * pitch);
    let (low, high) = (
        pitch / 8.0,
        (pitch / 4.0 + 2.0 * (out - root) * slope) / 2.0,
    );
    let c = [
        Point2::new(root, -low),
        Point2::new(out, -high),
        Point2::new(out, high),
        Point2::new(root, low),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let origin = Point3::new(0.0, 0.0, base);
    // the pin's plane: x along world y, y along world z (normal along world x)
    let plane = Frame::new(origin, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let helix = Helix {
        pitch,
        turns,
        law: &[],
    };
    sweep_helix(
        &region,
        &plane,
        origin,
        Vec3::new(0.0, 0.0, 1.0),
        &helix,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(mm), cx).unwrap().body)
}

fn post(foot: f64) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, foot),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(12.0), cx).unwrap().body)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

/// The shell of the block and its post with the block's top face at z = `foot`, plain and
/// threaded: the pin's `shells_round_the_post`.
fn shells_round_the_post(foot: f64) {
    let t = 9.6;
    let cavity = (60.0 - 2.0 * t) * (60.0 - 2.0 * t) * (40.0 - 2.0 * t);
    let base = block([-30.0, -30.0, foot - 40.0], [60.0, 60.0, 40.0]);
    let plain = post(foot);
    let threaded = run(
        &plain,
        &groove(10.0, 1.5, foot - 1.5, 10.0),
        BooleanOp::Subtract,
    );
    for (name, p) in [("plain", plain), ("threaded", threaded)] {
        let part = run(&base, &p, BooleanOp::Union);
        let before = vol(&part);
        let shelled = with_cx(|cx| shell(&part, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{name} at {foot}: {e:?}"))
            .body;
        let report = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{name} at {foot}: {report:?}"
        );
        let skins: usize = shelled
            .regions()
            .filter(|r| r.is_solid())
            .map(|r| r.shells().count())
            .sum();
        assert_eq!(
            skins, 2,
            "{name} at {foot}: the block's skin and its cavity"
        );
        let (got, want) = (vol(&shelled), before - cavity);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{name} at {foot}: {got} vs {want}"
        );
        assert_eq!(
            shelled.faces().count(),
            part.faces().count() + 6,
            "{name} at {foot}"
        );
    }
}

/// Pin `a_threaded_post_narrower_than_two_walls_stays_solid` (#31523): a 12 mm post of 10 mm
/// diameter on a 60 x 60 x 40 block, plain or with an M10x1.5 thread over its whole height,
/// shelled closed with a 9.6 mm wall: (60 - 2t)^2 (40 - 2t) = 40.8^2 * 20.8 taken out, 6 faces
/// more than the part, 2 shells, valid; the block's top at z = 0, 40, 350 and 1000.
#[test]
fn a_threaded_post_narrower_than_two_walls_stays_solid() {
    for foot in [0.0, 40.0, 350.0, 1000.0] {
        shells_round_the_post(foot);
    }
}

/// Pin `a_thread_that_goes_on_below_the_foot_is_still_refused` (#31523): the groove cut after
/// the post is joined, three turns further down, goes on below the block's top face, into
/// the block: the post does not stand on that face and the pin keeps refusing the shell.
/// scx may build it (the part is a valid solid), which is no parity gap: it must then build
/// a valid solid; a refusal is the pin's answer.
#[test]
fn a_thread_that_goes_on_below_the_foot_is_still_refused_or_built_sound() {
    let base = block([-30.0, -30.0, 0.0], [60.0, 60.0, 40.0]);
    let part = run(&base, &post(40.0), BooleanOp::Union);
    let threaded = run(&part, &groove(10.0, 1.5, 35.5, 12.0), BooleanOp::Subtract);
    let report = with_cx(|cx| scx_check::check(&threaded, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    if let Ok(done) = with_cx(|cx| shell(&threaded, &[], mm(-9.6), Join::Extend, cx)) {
        let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{report:?}"
        );
    }
}
