// Written for solidcorex. Apache-2.0.
//! PF4260: an M5 thread groove cut in a 4.2 mm hole (moved to the thread's minor radius,
//! `2.067`) through a 2.5 mm sheet, as SolidCraft models it: the groove's profile (the
//! thread's trapezoid, pitch 0.8) swept 5.125 turns about the hole's axis from below the
//! sheet. The hole's rim is split at angle 0, where the groove's upper flank meets the top
//! face on the rim: that flank crosses the rim at a grazing angle (the helix's 3.5 degrees), so
//! the rim lies within the zone of the flank for about `1.6e-4` mm, and the rim's edge going on
//! from the split reads its crossing `4.6e-5` along it, where a vertex of the result is made.
//!
//! PF4150 records on a vertex a crossing its merged point dropped with an edge. The edge
//! ending at the split also read that crossing, past its end, at the split: the split vertex
//! recorded the crossing's distance, `4.58e-5`, as its accuracy, which then held the vertex
//! made at the crossing within its coincidence, and the check refused the result
//! (`VerticesWithinCoincidence`). A crossing another point of the result holds is not recorded
//! on the anchor.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

/// The hole's centre and radius (the thread's minor radius) and the sheet's thickness.
const CENTRE: [f64; 2] = [30.0, 30.0];
const RADIUS: f64 = 2.066_987_298_107_781;
const THICK: f64 = 2.5;

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The rim's point at angle `a`, in the sheet's plane.
fn on(a: f64) -> Point2 {
    at(
        CENTRE[0] + RADIUS * fmath::cos(a),
        CENTRE[1] + RADIUS * fmath::sin(a),
    )
}

/// The sheet `100 x 60 x 2.5` with the hole, its rim split at angle 0 and at `split`
/// (clockwise from 0, as a hole runs).
fn sheet(split: f64, doc: Document) -> Brep {
    let corners = [at(0.0, 0.0), at(100.0, 0.0), at(100.0, 60.0), at(0.0, 60.0)];
    let outer = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let c = at(CENTRE[0], CENTRE[1]);
    let hole = vec![
        Segment::arc(c, on(0.0), on(-split), Sense::Reversed),
        Segment::arc(c, on(-split), on(0.0), Sense::Reversed),
    ];
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    extrude(
        &region,
        &f,
        Span::new(Length::from_mm(0.0), Length::from_mm(THICK)),
        &doc,
    )
    .unwrap()
    .body
}

/// The groove: the thread's trapezoid in the plane `x = 30` (from radius `1.987` to `2.5`,
/// `0.1` wide at the root), swept 5.125 turns at pitch 0.8 about the hole's axis from
/// `z = -0.8`.
fn groove(doc: Document) -> Brep {
    let o = Point3::new(CENTRE[0], CENTRE[1], -0.8);
    // The profile's plane holds the axis: its x along +y, its y along the axis (+z).
    let plane = Frame::new(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let (r0, r1) = (1.986_987_298_107_78, 2.5);
    let (h0, h1) = (0.346_188_021_535_169_9, 0.05);
    let corners = [at(r0, -h0), at(r1, -h1), at(r1, h1), at(r0, h0)];
    let profile = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let axis = ScrewAxis {
        origin: o,
        direction: Vec3::new(0.0, 0.0, 1.0),
    };
    let motion = Screw {
        pitch: 0.8,
        turns: 5.125,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1 << 30).with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Subtract, &mut cx)
        .map_err(|e| e.to_string())?
        .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    if found.is_clean() {
        Ok(body)
    } else {
        Err(format!("{:?} {:?}", found.list, found.undecided))
    }
}

/// The result's vertices within `1e-3` of the rim's split on the top face.
fn at_seam(body: &Brep) -> Vec<(f64, f64)> {
    let seam = Point3::new(CENTRE[0] + RADIUS, CENTRE[1], THICK);
    body.vertices()
        .filter(|v| v.point().distance(seam) < 1e-3)
        .map(|v| {
            let held = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
            (v.point().distance(seam), held)
        })
        .collect()
}

#[test]
fn the_groove_crossing_the_split_rim_keeps_two_vertices() {
    let doc = Document::default();
    let tool = groove(doc);
    // The rim as SolidCraft's hole splits it, and split at its half.
    for split in [3.187_185_355_556_280_4, core::f64::consts::PI] {
        let s = sheet(split, doc);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = cut(&s, &tool, proofs).unwrap_or_else(|e| panic!("{split} {proofs:?}: {e}"));
            let mut near = at_seam(&body);
            near.sort_by(|a, b| a.0.total_cmp(&b.0));
            // The split vertex and the crossing `4.58e-5` along the rim, each held well within
            // the distance between them.
            assert_eq!(near.len(), 2, "{split} {proofs:?}: {near:?}");
            assert!(
                near[0].0 < 1e-9 && (4.5e-5..4.7e-5).contains(&near[1].0),
                "{near:?}"
            );
            assert!(
                near.iter().all(|&(_, held)| held < 1e-5),
                "{split} {proofs:?}: {near:?}"
            );
        }
    }
}
