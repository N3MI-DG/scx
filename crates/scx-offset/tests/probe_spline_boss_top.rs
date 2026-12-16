// Written for solidcorex. Apache-2.0.
//! Row PF4955 (unclear-probe-1, slice 1): the pin's own case of #29717 (solidcraft#29696):
//! the top of a 25 mm periodic spline extrusion raised by 1.8 mm beside a joined boss whose
//! foot crosses the rim. Only the exposed top rises; the boss top and the underside of its
//! overhang stay where they were.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};

use crate::sc_b11::{cylinder, face_at, mm, rel, solid_shells, sound, union, vol, with_cx};

fn area(b: &Brep, f: FaceId) -> f64 {
    face_area(
        b.face(f).unwrap(),
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Pin `raising_a_spline_extrusions_top_keeps_its_boss_and_overhang` (#29717): the outline
/// is the eight-point periodic fit spline (30, 0), (22.7, 15.1), (0, 18), (-22.7, 15.1),
/// (-30, 0), (-19.7, -13.1), (0, -22), (19.7, -13.1) extruded 25; a boss of radius 1.9 and
/// height 3.8 at y = -20 (inside the rim) or -20.2 (overhanging it by 0.0865375 mm^2 of
/// disc) is joined; the exposed top is raised by 1.8. Pin: 5 faces (no overhang) or 6 (with
/// it), one solid with no cavity, valid; the caps at z = 0, 26.8 and (overhang) 25 keep the
/// areas of the profile, of profile and disc, and of the overhang; the boss top (z = 28.8) a
/// disc of area pi 1.9^2; volume 26.8 A + 2 disc + 1.8 overhang with A = 1874.442151437679.
#[test]
fn raising_a_spline_extrusions_top_keeps_its_boss_and_overhang() {
    let pts = [
        (30.0, 0.0),
        (22.7, 15.1),
        (0.0, 18.0),
        (-22.7, 15.1),
        (-30.0, 0.0),
        (-19.7, -13.1),
        (0.0, -22.0),
        (19.7, -13.1),
        (30.0, 0.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let segs: Vec<Segment> = fit_beziers(&pts, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|b| Segment::cubic(b[0], b[1], b[2], b[3]))
        .collect();
    let joins = vec![(0..segs.len()).map(|i| i > 0).collect::<Vec<bool>>()];
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let base = with_cx(|cx| {
        scx_make::extrude_joined(
            &region,
            &joins,
            &f,
            scx_make::Span::new(mm(0.0), mm(25.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let radius = 1.9;
    let disk = PI * radius * radius;
    let base_area = 1_874.442_151_437_679;
    for (y, overhang) in [(-20.0, 0.0), (-20.2, 0.086_537_511_98)] {
        let boss = cylinder([0.0, y, 25.0], [0.0, 0.0, 1.0], radius, 3.8);
        let part = union(&base, &boss);
        let top = face_at(&part, [0.0, 0.0, 25.0]);
        let made = with_cx(|cx| offset_faces(&part, &[(top, mm(1.8))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("y={y}: {e:?}"))
            .body;
        assert_eq!(
            made.faces().count(),
            if overhang > 0.0 { 6 } else { 5 },
            "y={y}"
        );
        assert_eq!(solid_shells(&made), 1, "y={y}: one solid with no cavity");
        sound(&format!("y={y}"), &made);
        let area_tol = 2.0 * PI * radius * 1e-5;
        let cap = |z: f64| area(&made, face_at(&made, [0.0, 0.0, z]));
        let base_cap = cap(0.0);
        assert!(
            (base_cap - base_area).abs() <= area_tol,
            "y={y}: floor {base_cap}"
        );
        // the raised top at z = 26.8 holds the profile less the disc, plus the overhang's
        let raised = area(&made, face_at(&made, [0.0, 0.0, 26.8]));
        let want = base_area - disk + overhang;
        assert!(
            (raised - want).abs() <= area_tol,
            "y={y}: top {raised} vs {want}"
        );
        let boss_top = area(&made, face_at(&made, [0.0, y, 28.8]));
        assert!(
            (boss_top - disk).abs() <= area_tol,
            "y={y}: boss top {boss_top}"
        );
        if overhang > 0.0 {
            let under = area(&made, face_at(&made, [0.0, -22.05, 25.0]));
            assert!(
                (under - overhang).abs() <= area_tol,
                "y={y}: underside {under}"
            );
        }
        let want = 26.8 * base_area + (3.8 - 1.8) * disk + 1.8 * overhang;
        let got = vol(&made);
        assert!(
            (got - want).abs() <= 1.8 * area_tol + 1e-8 * want,
            "y={y}: {got} vs {want} ({})",
            rel(got, want)
        );
    }
}
