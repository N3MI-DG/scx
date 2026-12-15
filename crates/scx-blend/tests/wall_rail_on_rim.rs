// Written for solidcorex. Apache-2.0.
//! Row PF4088 (SolidCraft's T-4812 history, Fillet2): a 20 mm extrusion of an outline of two
//! open cubic splines joined by two lines, its top spline edges rounded 10, then its bottom
//! spline edges rounded 10. The second round's rail on the spline wall runs at `z = 10`, along
//! the first round's rail there (the wall's top edge, a fitted curve on the wall within its
//! accuracy), so the wall goes and the body has 8 faces. At each end the rail crosses the end
//! plane at the corner of the wall, the end plane and the first round.
//!
//! The pin builds it (8 faces, volume 127044.1503798816). Under `Proofs::Sample` scx refused
//! it (`PassesOverEndFace`, fits 9.99): the sampled trace's longer last span had its exit across
//! the end plane bracketed from a foot that read outside the wall by rounding along the top
//! edge, 0.07 mm short of the corner, so the rail did not leave through the end face. Under a
//! sampled trace, a half held on the face by the grazing rule (row `PF2434`) now looks for a
//! station read on the face between it and the outside end, and that becomes the inside end.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The pin's volume after the second round (its probe on the same history).
const PIN_VOLUME: f64 = 127_044.150_379_881_6;

fn pts(p: &[(f64, f64)]) -> Vec<Point2> {
    p.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve passes nearest `at`.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The two spline edges at height `z` rounded `r` under `proofs`.
fn rounded(b: &Brep, z: f64, r: f64, doc: Document, proofs: Proofs) -> Result<Brep, String> {
    let edges = [
        (16.497_544_814_743_964, 29.865_831_979_699_05),
        (-2.633_937_649_007_378, 76.017_900_353_653_27),
    ]
    .map(|(x, y)| edge_near(b, Point3::new(x, y, z)))
    .to_vec();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx)
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The extrusion with its top spline edges rounded (under `Proofs::Sample`, as SolidCraft's
/// design builds it with certification off).
fn top_rounded(doc: Document) -> Brep {
    let s1 = fit_beziers(
        &pts(&[(-64.0, 1.0), (-25.0, 52.5), (56.0, 8.0), (108.0, 50.0)]),
        Closure::Open,
    )
    .unwrap();
    let s2 = fit_beziers(
        &pts(&[
            (-91.0, 33.0),
            (-30.591_002_054_287_795, 87.388_029_176_206_7),
            (62.388_639_614_112_95, 45.836_522_909_294_814),
            (93.0, 73.0),
        ]),
        Closure::Open,
    )
    .unwrap();
    let mut segs = vec![Segment::line(
        Point2::new(-91.0, 33.0),
        Point2::new(-64.0, 1.0),
    )];
    let mut joins = vec![false];
    for (i, c) in s1.iter().enumerate() {
        segs.push(Segment::cubic(c[0], c[1], c[2], c[3]));
        joins.push(i > 0);
    }
    segs.push(Segment::line(
        Point2::new(108.0, 50.0),
        Point2::new(93.0, 73.0),
    ));
    joins.push(false);
    for (i, c) in s2.iter().rev().enumerate() {
        segs.push(Segment::cubic(c[3], c[2], c[1], c[0]));
        joins.push(i > 0);
    }
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = extrude_joined(
        &r,
        &[joins],
        &f,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    rounded(&body, 20.0, 10.0, doc, Proofs::Sample).expect("the top round")
}

/// Row PF4088: the bottom round builds in every mode, the wall gone (8 faces), at the pin's
/// volume; Sample no longer refuses what Prove builds.
#[test]
fn a_round_whose_wall_rail_runs_along_the_rim_of_the_round_above_builds_in_every_mode() {
    let doc = Document::default();
    let top = top_rounded(doc);
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let out =
            rounded(&top, 0.0, 10.0, doc, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        assert_eq!(out.faces().count(), 8, "{proofs:?}");
        let v = vol(&out);
        assert!(
            (v - PIN_VOLUME).abs() <= 1e-6 * PIN_VOLUME,
            "{proofs:?}: {v} vs the pin's {PIN_VOLUME}"
        );
    }
}

/// Row PF4088, the neighbours: the bottom round a little smaller and larger, its wall rail
/// just under the first round's rim and just over it onto the first round. Wherever Prove
/// builds, Sample builds too, with as many faces and the same volume to the sampled accuracy.
#[test]
fn rounds_beside_the_rim_build_under_sample_wherever_they_build_under_prove() {
    let doc = Document::default();
    let top = top_rounded(doc);
    for r in [9.9, 9.999, 10.001, 10.1] {
        let Ok(proved) = rounded(&top, 0.0, r, doc, Proofs::Prove) else {
            continue;
        };
        let sampled =
            rounded(&top, 0.0, r, doc, Proofs::Sample).unwrap_or_else(|e| panic!("r {r}: {e}"));
        assert_eq!(sampled.faces().count(), proved.faces().count(), "r {r}");
        let (vp, vs) = (vol(&proved), vol(&sampled));
        assert!((vp - vs).abs() <= 1e-6 * vp, "r {r}: {vs} vs {vp}");
    }
}
