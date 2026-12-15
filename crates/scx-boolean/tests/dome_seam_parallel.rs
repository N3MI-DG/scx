// Written for solidcorex. Apache-2.0.
//! A dome cut by a plane parallel to its seam's plane a hair off it (row `PF3941`): the unit
//! NURBS ball mapped by the axes (3, 0, 0), (0, 2, 0), (0, 0, 1.5) about (1, 2, 3), whose seam
//! is the half plane `y = 2`, `x > 1`, against a block whose face is the plane `y = 2 + 2d`
//! (`d` 1e-7 or -1e-7 of the unit ball). The section runs within 2e-7 mm of the seam, and of
//! the ball's knot line opposite it, all along them. Each crossing of a grid line that lay
//! within the window of a square's corner on the seam was taken at the corner, so the arcs
//! ended up to 2.6e-7 mm off the curve, missed half the bar, and the field trace split one
//! square more along the seam per assembly: union, cut and common ran without end. They now
//! build, the cut and the common splitting the dome's volume exactly (the pin builds all six,
//! valid, in under 0.4 s each).
//!
//! The section also passes both of the ball's poles 2e-7 mm off (row `PF3940`). Its traced
//! pcurve on the net swung half a turn in `u` within that hair of each pole, which Full read
//! as a sharp trim at the section's ends. A traced pcurve ending beside a net's pole is now
//! refitted, the fit holding the pole's `u` over the stretch where that keeps its feet on the
//! curve, and all three results are Full-clean.
//!
//! A plane `1e-9` past the seam (2e-9 mm) passes the poles closer still: the trace's chords
//! there shrink to `1e-9` mm, inside the check's inner pole zone, and Full refused the edge
//! (`CurveShape` `InnerPoles`). As the pin's `collapse_pole_spans` (#30534), such chords now
//! merge into their neighbours. The same holds for a sheared dome (the unit ball mapped by
//! the axes (2, 0, 0.2), (0.5, 1.5, 0), (0, 0.3, 1)) cut by the image of the plane `y = d`,
//! `d` 1e-9 or -1e-9: its trace ran pole to pole in 8041 points, from 4.5e-10 mm apart at a
//! pole, and the planar cap's edge was refused `InnerPoles` (row `PF3940`, item 2).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The ellipsoid with half-axes 3, 2 and 1.5 about (1, 2, 3), its seam on `y = 2`, `x > 1`.
fn dome() -> Brep {
    let doc = Document::default();
    let unit = made::sphere(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let map = Affine::from_axes(
        Vec3::new(3.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.5),
        Point3::new(1.0, 2.0, 3.0),
    );
    let mut d = unit.edit();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// A block 400 on a side over the plane `y = y0`, solid on the `+y` side.
fn above(y0: f64) -> Brep {
    let s = 400.0;
    made::block(
        &Frame::new(
            Point3::new(1.0 + s / 2.0, y0, 3.0 - s / 2.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap(),
        [Length::from_mm(s); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// Full's findings on `b`, none expected.
fn full(b: &Brep, what: &str) {
    let doc = Document::default();
    let (mut scratch, stop, s) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-8).unwrap()).with_about(Point3::ORIGIN);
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

/// The cut and the common split the dome at `y = 2 + 2d`: the cap past it, of the unit
/// ball's `pi (1 - d)^2 (2 + d) / 3` times the map's determinant 9, is the common. All three
/// are Full-clean.
fn splits(d: f64) {
    let dome = dome();
    let block = above(2.0 + 2.0 * d);
    let doc = Document::default();
    let s = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let [_, cut, common] =
        [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect].map(|op| {
            let body = boolean(&dome, &block, op, &mut cx)
                .unwrap_or_else(|e| panic!("{op:?} at {d}: {e}"))
                .body;
            full(&body, &format!("{op:?} at {d}"));
            volume(&body)
        });
    let whole = 9.0 * 4.0 * std::f64::consts::PI / 3.0;
    let cap = 9.0 * std::f64::consts::PI * (1.0 - d) * (1.0 - d) * (2.0 + d) / 3.0;
    assert!(
        (common - cap).abs() <= 1e-7 * whole,
        "common {common} against {cap} at {d}"
    );
    assert!(
        (cut + common - whole).abs() <= 1e-7 * whole,
        "cut {cut} and common {common} against {whole} at {d}"
    );
}

#[test]
fn a_plane_a_hair_past_a_domes_seam_cuts_it() {
    splits(1e-7);
}

#[test]
fn a_plane_a_hair_short_of_a_domes_seam_cuts_it() {
    splits(-1e-7);
}

#[test]
fn a_plane_a_billionth_past_a_domes_seam_passes_its_poles_cleanly() {
    splits(1e-9);
}

/// The unit ball mapped by the shear `SHEAR` (its columns the axes' images) about the origin.
const SHEAR: [[f64; 3]; 3] = [[2.0, 0.0, 0.2], [0.5, 1.5, 0.0], [0.0, 0.3, 1.0]];

/// The sheared dome cut by the image of the unit plane `y = d`, the block on its `+y` side:
/// all three results Full-clean, the common the cap's `pi (1 - d)^2 (2 + d) / 3` times the
/// shear's determinant and the cut the rest.
fn sheared_splits(d: f64) {
    let doc = Document::default();
    let unit = made::sphere(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let [a, b, c] = SHEAR.map(|[x, y, z]| Vec3::new(x, y, z));
    let mut e = unit.edit();
    e.transform(&Affine::from_axes(a, b, c, Point3::ORIGIN), &doc)
        .unwrap();
    let dome = e.finish(&doc).unwrap().0;
    // The unit plane's normal (0, 1, 0) maps to b' = c x a (the inverse's row), through b d.
    let n = c.cross(a);
    let n = n * (1.0 / n.length());
    let x = n.cross(Vec3::new(1.0, 0.0, 0.0));
    let x = x * (1.0 / x.length());
    let y = n.cross(x);
    let s = 400.0;
    let at = Point3::ORIGIN + b * d - x * (s / 2.0) - y * (s / 2.0);
    let block = made::block(
        &Frame::new(at, n, x).unwrap(),
        [Length::from_mm(s); 3],
        &doc,
    )
    .unwrap()
    .body;
    let det = a.dot(b.cross(c)).abs();
    let s = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let [_, cut, common] =
        [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect].map(|op| {
            let body = boolean(&dome, &block, op, &mut cx)
                .unwrap_or_else(|e| panic!("{op:?} at {d}: {e}"))
                .body;
            full(&body, &format!("sheared {op:?} at {d}"));
            volume(&body)
        });
    let whole = det * 4.0 * std::f64::consts::PI / 3.0;
    let cap = det * std::f64::consts::PI * (1.0 - d) * (1.0 - d) * (2.0 + d) / 3.0;
    assert!(
        (common - cap).abs() <= 1e-7 * whole,
        "common {common} against {cap} at {d}"
    );
    assert!(
        (cut + common - whole).abs() <= 1e-7 * whole,
        "cut {cut} and common {common} against {whole} at {d}"
    );
}

#[test]
fn a_plane_a_billionth_off_a_sheared_domes_seam_passes_its_poles_cleanly() {
    sheared_splits(1e-9);
    sheared_splits(-1e-9);
}
