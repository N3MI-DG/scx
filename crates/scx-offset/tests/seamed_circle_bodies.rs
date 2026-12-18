// Written for solidcorex. Apache-2.0.
//! Shell, face offset and thicken of bodies made from a whole circle seamed off angle 0
//! (PF5640's sweep of the makers and operations that take a seamed circle; PF1043's
//! `Segment::circle_from`): each gives the body it gives for the circle seamed at angle 0.
//!
//! **Truth.** The seam is a point of the circle; the bodies are the same point sets
//! whatever it is, so each volume is its closed form for every seam:
//!
//! - the cylinder `R` by `h` shelled `w` inward with its top open:
//!   `pi R^2 h - pi (R - w)^2 (h - w)`;
//! - its wall offset `d` outward: `pi (R + d)^2 h`;
//! - the disc sheet `R` thickened `w` along its normal: `pi R^2 w`.
//!
//! Every result passes the Full check with nothing found.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_make::{Span, extrude, sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, offset_faces, shell, thicken};
use scx_planar::{Region, Segment};

/// The seams tried, in degrees from +x.
const SEAMS: [f64; 5] = [0.0, 45.0, 90.0, 180.0, 270.0];
const R: f64 = 10.0;
const H: f64 = 20.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn plain() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The disc of radius [`R`] about the origin seamed at `deg` degrees.
fn disc(deg: f64) -> Region {
    let seam = UnitVec2::from_angle(deg.to_radians()).unwrap();
    let c = Segment::circle_from(Point2::ORIGIN, R, seam, Sense::Forward);
    Region::new(vec![c], vec![], Document::default().resolution()).unwrap()
}

/// The full check finds nothing and the volume is `want`.
fn sound(case: &str, deg: f64, b: &Brep, want: f64) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{case}, seam {deg}: {report:?}");
    let got = vol(b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{case}, seam {deg}: volume {got}, want {want}"
    );
}

#[test]
fn a_seamed_cylinder_shells_and_offsets_as_the_plain_one() {
    let (w, d) = (1.0, 1.5);
    for deg in SEAMS {
        let made = with_cx(|cx| extrude(&disc(deg), &plain(), Span::new(mm(0.0), mm(H)), cx))
            .unwrap_or_else(|e| panic!("extrude, seam {deg}: {e:?}"));
        let (top, wall) = (made.faces.end, made.faces.walls[0][0]);
        let shelled = with_cx(|cx| shell(&made.body, &[top], mm(-w), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("shell, seam {deg}: {e:?}"));
        let cup = PI * R * R * H - PI * (R - w) * (R - w) * (H - w);
        sound("shell", deg, &shelled.body, cup);
        let grown = with_cx(|cx| offset_faces(&made.body, &[(wall, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("offset, seam {deg}: {e:?}"));
        sound("offset", deg, &grown.body, PI * (R + d) * (R + d) * H);
    }
}

#[test]
fn a_seamed_disc_sheet_thickens_as_the_plain_one() {
    let w = 2.0;
    for deg in SEAMS {
        let made = with_cx(|cx| sheet(&[disc(deg)], &plain(), cx))
            .unwrap_or_else(|e| panic!("sheet, seam {deg}: {e:?}"));
        let thick = with_cx(|cx| thicken(&made.body, Thicken::Out(mm(w)), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("thicken, seam {deg}: {e:?}"));
        sound("thicken", deg, &thick.body, PI * R * R * w);
    }
}
