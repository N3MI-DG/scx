// Written for solidcorex. Apache-2.0.
//! A modelled M3 thread in a plate's cross hole that runs into a vertical bore (SolidCraft's
//! `a_modelled_thread_in_a_hole_that_runs_into_a_bore_builds`, sc-911 G25, PF4072). The hole
//! is narrowed to the thread's minor diameter up to the bore and stays at the major diameter
//! past it, so beyond the bore the groove's crest band lies on the hole's own cylinder, and
//! its crest helix crosses the hole's rim on the bore twice within the rim's fitted accuracy
//! of each other, at a shallow angle. Those crossings are one exact place: the groove is cut
//! with nothing merged away and no warning.
#![allow(clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate (80 x 50 x 8, a r12 boss on top, a r6 bore through both) with its cross hole
/// along y at (40, y, 4): radius `minor` up to the bore, 1.5 past it; seams as SolidCraft
/// places them.
fn plate(doc: Document, minor: f64) -> Brep {
    let op = |a: &Brep, b: &Brep, o: BooleanOp| {
        boolean(a, b, o, &mut PlainCx::new().cx(&doc)).unwrap().body
    };
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let seam = Vec3::new(0.817_868_193_157_977_3, 0.575_405_612_260_173_8, 0.0);
    let hole_seam = Vec3::new(-0.817_868_193_157_977_3, 0.0, 0.575_405_612_260_173_8);
    let at = |x0: f64, y0: f64, z0: f64, axis: Vec3, hint: Vec3| {
        Frame::new(Point3::new(x0, y0, z0), axis, hint).unwrap()
    };
    let cyl = |f: Frame, r: f64, h: f64| {
        scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let block = |f: Frame, s: [f64; 3]| {
        scx_make::block(&f, s.map(mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let base = block(at(0.0, 0.0, 0.0, z, x), [80.0, 50.0, 8.0]);
    let boss = cyl(at(40.0, 25.0, 8.0, z, seam), 12.0, 14.0);
    let bore = cyl(at(40.0, 25.0, 0.0, z, seam), 6.0, 22.0);
    let near = cyl(at(40.0, 0.0, 4.0, y, hole_seam), minor, 50.0);
    let far = cyl(at(40.0, 0.0, 4.0, y, hole_seam), 1.5, 50.0);
    // the far hole only: the major-diameter cylinder from inside the bore on
    let past = block(at(30.0, 25.0, -1.0, z, x), [20.0, 30.0, 30.0]);
    let far = op(&far, &past, BooleanOp::Intersect);
    let a = op(&base, &boss, BooleanOp::Union);
    let a = op(&a, &bore, BooleanOp::Subtract);
    let a = op(&a, &near, BooleanOp::Subtract);
    op(&a, &far, BooleanOp::Subtract)
}

/// The M3 groove (pitch 0.5): the tool's truncated trapezoid from the minor-side root at
/// radius `1.5 - 0.3207` to its flat at the major radius 1.5, screwed `turns` turns along y
/// from `y0`, its section in the half plane x = 40 towards -z.
fn groove(doc: Document, y0: f64, turns: f64) -> Brep {
    let root = 1.5 - 0.320_632_938_682_637_2;
    let p = Point2::new;
    let c = [
        p(root, -0.216_367_513_459_481_2),
        p(1.5, -0.031_25),
        p(1.5, 0.031_25),
        p(root, 0.216_367_513_459_481_2),
    ];
    let segs = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let o = Point3::new(40.0, y0, 4.0);
    let plane = Frame::new(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0)).unwrap();
    let h = Helix {
        pitch: 0.5,
        turns,
        law: &[],
    };
    sweep_helix(
        &region,
        &plane,
        o,
        Vec3::new(0.0, 1.0, 0.0),
        &h,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The groove's last 16 turns, from inside the bore (y 23.5, a whole number of pitches past
/// SolidCraft's start at -0.5, so the crest helix stands where SolidCraft's does) to past the
/// far rim. Every piece of it lies in the plate's voids, the bore's or the far hole's (the
/// groove reaches radius 1.5, the far hole's own), so the cut is the plate itself, exactly:
/// its volume, its faces, nothing merged and no warning. Before PF4072 the crest helix's two
/// crossings of the far rim (`5.5e-7` apart, the rim fitted to `4.7e-7`, at sine `0.118`)
/// were read as a piece shortened away: five faces merged (`FeatureRemoved`) and two
/// removal records, for nothing removed. The tubes' crossing runs `4.7e-7 / 0.118 = 4e-6`
/// along the rim.
#[test]
fn a_thread_whose_crest_crosses_the_far_rim_twice_cuts_nothing_away() {
    let doc = Document::default();
    let a = plate(doc, 1.5 - 1.082_532 * 0.5 / 2.0);
    let b = groove(doc, 23.5, 16.0);
    let done = boolean(&a, &b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc)).unwrap();
    let merged = done
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count();
    assert_eq!(merged, 0, "{:?}", done.report.warnings);
    assert!(done.body.removed().is_empty(), "{:?}", done.body.removed());
    assert_eq!(done.body.faces().len(), a.faces().len());
    let (before, after) = (volume(&a), volume(&done.body));
    assert!(
        (after - before).abs() <= 1e-8 * before,
        "{after} after, {before} before"
    );
}
