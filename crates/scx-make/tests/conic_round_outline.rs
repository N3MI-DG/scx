// Written for solidcorex. Apache-2.0.
//! The outline of an extruded square with conic corner rounds, seen along the extrusion
//! (PF4728; SolidCraft's `the_silhouette_of_small_conic_rounds_far_out_closes`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_hlr::{View, outline};
use scx_make::{Span, extrude};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// A square of side 12 about `(cx, cz)` with a conic round of size `r` and shape `rho` at
/// each corner, drawn in the world's yz plane and extruded 100 along x.
fn letter(rho: f64, r: f64, cx: f64, cz: f64) -> Brep {
    let h = 6.0;
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let corners = [
        ([cx - h, cz + h - r], [cx - h, cz + h], [cx - h + r, cz + h]),
        ([cx + h - r, cz + h], [cx + h, cz + h], [cx + h, cz + h - r]),
        ([cx + h, cz - h + r], [cx + h, cz - h], [cx + h - r, cz - h]),
        ([cx - h + r, cz - h], [cx - h, cz - h], [cx - h, cz - h + r]),
    ];
    let w = rho / (1.0 - rho);
    let mut segs = Vec::new();
    for (i, (a, apex, b)) in corners.iter().enumerate() {
        segs.push(Segment::conic(p(*a), p(*apex), p(*b), w).unwrap());
        segs.push(Segment::line(p(*b), p(corners[(i + 1) % 4].0)));
    }
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(100.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

#[test]
fn probe_conic_rounds_outline_closes() {
    for (rho, r, (cx, cz)) in [(0.5, 0.7, (-60., 250.)), (0.45, 0.9, (90., -270.)), (0.45, 0.9, (0., 0.))] {
        let body = letter(rho, r, cx, cz);
        let view = View::new(Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let o = outline(&body, &view, &mut PlainCx::new().cx(&Document::default())).unwrap();
        let im = o.images(&body, &view, Point3::ORIGIN).unwrap();
        eprintln!("== rho {rho} r {r} at ({cx},{cz}): {} stretches, undecided {:?}, pending {:?}", o.stretches.len(), o.undecided, im.pending);
        let mut pieces = Vec::new();
        for s in &im.images {
            for c in &s.curves {
                eprintln!("  e{:?} {c:?}", s.edge);
                pieces.push(c.clone());
            }
        }
        let tidied = scx_planar::tidy::tidy_stretch(pieces, 1e-9).unwrap();
        let ends: Vec<Point2> = tidied.iter().flat_map(|s| [s.start(), s.end()]).collect();
        for e in &ends {
            let worst = ends.iter().filter(|q| *q != e).map(|q| q.distance(*e)).fold(f64::INFINITY, f64::min);
            eprintln!("  end {e:?} nearest other {worst:e}");
        }
    }
}
