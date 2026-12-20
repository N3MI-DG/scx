// Written for solidcorex. Apache-2.0.
//! A post's seam inside the band of a round that does not meet it (row PF6107, case lab
//! `post_cross_cut_seam`): a post r 10 cut across by a cylinder r 10 along y whose axis
//! passes through (10, *, 15), the cut's two edges (its curve on the post's wall and its line
//! across the top) rounded r 2. The curve turns back at (0, +-10, 15), so the round's rail on
//! the wall reaches about 11.5 degrees past the y axis there. A seam at 100 or 260 degrees
//! meets no edge of the cut but crosses that band; the round once crossed the seam's edge
//! with no vertex (`LoopsCross` x2, a wrong body returned as a success).
//!
//! The truth is the seam's own: a seam is no feature, so the body is the one with the seam
//! at 180 degrees, on the far side, where nothing crosses it (the pin builds that one to
//! 4304.522871). Every body checks Full clean, and its volume and area agree with it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::cylinder;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The post r 10, z 0 to 20, its seam at `seam` degrees about z from +x, less the cut r 10
/// along y through (10, *, 15).
fn cut_post(seam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let post_frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let post = cylinder(
        &post_frame,
        mm(10.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut_frame = Frame::new(
        Point3::new(10.0, -15.0, 15.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = cylinder(&cut_frame, mm(10.0), mm(30.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&post, &cut, BooleanOp::Subtract, cx).unwrap().body)
}

/// The edges of `b` on the cut's cylinder: a point inside each, sampled, lies on it.
fn cut_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.min() + 0.37 * (interval.max() - interval.min()));
            (fmath::hypot(p.x - 10.0, p.z - 15.0) - 10.0).abs() < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The cut post with the seam at `seam`, its cut's edges rounded r 2: the body checked Full
/// clean, its volume and area.
fn rounded(seam: f64) -> (f64, f64) {
    let b = cut_post(seam);
    let edges = cut_edges(&b);
    assert_eq!(edges.len(), 2, "seam {seam}: the cut's edges");
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        }];
        let out = blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("seam {seam}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert!(report.list.is_empty(), "seam {seam}: {:?}", report.list);
        let acc = RelAccuracy::new(1e-10).unwrap();
        let v = volume(
            &out,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let a = area(
            &out,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        (v, a)
    })
}

/// The seam inside the band on either side (100 and 260 degrees, Brett's two reports; 104
/// and 258 near the band's edge, where the rail on the wall reaches 104.48 degrees, farther
/// from the cut's edge than the radius; 95 between the edge's turn and the rail) builds the
/// body of the seam on the far side.
#[test]
fn a_seam_in_the_band_is_no_feature() {
    let (v0, a0) = rounded(180.0);
    // the pin's volume with the seam at 180 (and at 0), to its record's digits
    assert!((v0 - 4_304.522_871).abs() < 1e-5, "far seam: {v0}");
    for seam in [100.0, 260.0, 95.0, 104.0, 258.0] {
        let (v, a) = rounded(seam);
        assert!(
            (v - v0).abs() < 1e-6,
            "seam {seam}: volume {v} against {v0}"
        );
        assert!((a - a0).abs() < 1e-5, "seam {seam}: area {a} against {a0}");
    }
}
