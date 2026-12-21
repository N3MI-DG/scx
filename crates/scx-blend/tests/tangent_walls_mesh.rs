// Written for solidcorex. Apache-2.0.
//! Row `PF6325`: cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united
//! with cylinder `b` (radius 1, along `z`, from `a`'s axis up to 2 past its wall): equal radii,
//! square to each other, so their walls are tangent where they meet at `(0, +-1, 0)` (the case
//! lab's `two_cylinders` at lean 90, `rb` 1, `nurbs` off). The joint rounded 0.1 in Sample, the
//! loop of `a`'s wall passes the tangent vertex on its seam twice and reads it off two pcurves
//! a few units of roundoff apart: read as two points the loop crossed itself, and the wall was
//! left out of the display.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The union of `a` and `b`.
fn joined() -> Brep {
    let doc = Document::default();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let fa = Frame::new(Point3::new(-3.0, 0.0, 0.0), x, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let a = made::cylinder(&fa, mm(1.0), mm(6.0), &doc).unwrap().body;
    let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let b = made::cylinder(&fb, mm(1.0), mm(3.0), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edges whose middle lies on both walls.
fn joint(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (fmath::hypot(q.y, q.z) - 1.0).abs() <= 1e-7
                    && (fmath::hypot(q.x, q.y) - 1.0).abs() <= 1e-7
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Every face is drawn, and the triangles cover the body: a chord `c` under a curve of radius
/// `r >= 0.1` takes at most the share `c / (3 r)` of a strip's width off the area, so 1e-3 mm
/// loses under 0.4 percent.
#[test]
fn every_face_of_the_rounded_tangent_walls_is_drawn() {
    let union = joined();
    let edges = joint(&union);
    // two half ellipses, one split at `b`'s seam
    assert_eq!(edges.len(), 3, "{edges:?}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.1)),
        section: Section::Circle,
    };
    let got = within(Proofs::Sample, |cx| blend(&union, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let spec = scx_tess::TessSpec::new(mm(1e-3), got.resolution()).unwrap();
    let (mesh, stats) =
        scx_tess::display_mesh(&got, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let drawn: f64 = mesh
        .triangles()
        .iter()
        .map(|t| {
            let [p, q, r] = t.map(|i| mesh.positions()[i as usize]);
            0.5 * (q - p).cross(r - p).length()
        })
        .sum();
    // the pin's area of the same body
    let truth = 57.871_634_535_977_876;
    assert!((drawn - truth).abs() <= 0.004 * truth, "area {drawn}");
}
