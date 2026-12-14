// Written for solidcorex. Apache-2.0.
//! A short arc between two flats, both flats moved (row PF4078).
//!
//! The cylinder of radius 10 cut by the flats `x <= 8` and `y <= 8`, a short arc between
//! them, both flats offset (`offset_faces`) or moved (`move_faces`) in by one distance, so
//! that the arc left is `k` zones long. Moved till they meet on the circle or past it, the arc
//! closes on the way: the two planes meet at a corner inside the circle, built exact as five
//! faces with no warning, in any frame (before: `TopologyChanges` or `GapDoesNotClose`, and
//! `EndsPassed` from a zone past). Left longer than the zone it is built (six faces). Left
//! the zone long or shorter it is refused, a typed refusal, never an unclean body.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_4;
use scx_brep::{Brep, Document};
use scx_local::{Motion, move_faces};
use scx_num::fmath::{acos, asin, sin};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{block, common, cylinder, face_at, mm, sound, vol, with_cx};

const R: f64 = 10.0;
const F: f64 = 8.0;
const H: f64 = 10.0;

/// The area of the disk of radius `r` with `x <= a` and `y <= a`.
fn area(r: f64, a: f64) -> f64 {
    let seg = |c: f64| r * r * acos(c / r) - c * (r * r - c * c).sqrt();
    let mut area = core::f64::consts::PI * r * r - 2.0 * seg(a);
    if 2.0 * a * a < r * r {
        let f = |x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * asin(x / r)) - a * x;
        area += f((r * r - a * a).sqrt()) - f(a);
    }
    area
}

fn mapped(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

#[test]
fn an_arc_between_two_moved_flats_closes_on_the_way_in_any_frame() {
    let body = common(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], R, H),
        &block([-20.0, -20.0, -1.0], [20.0 + F, 20.0 + F, 12.0]),
    );
    let zone = body.resolution().zone().mm();
    let turn = Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for (name, a) in [
        ("world", Affine::IDENTITY),
        (
            "turned",
            Affine::translation(Vec3::new(3.0, -2.0, 5.0)) * turn,
        ),
        ("far", Affine::translation(Vec3::new(8e3, -5e3, 3e3)) * turn),
    ] {
        let b = mapped(&body, &a);
        let at = |p: [f64; 3]| a.apply(Point3::new(p[0], p[1], p[2])).to_array();
        let flats = [
            face_at(&b, at([F, 0.0, 5.0])),
            face_at(&b, at([0.0, F, 5.0])),
        ];
        for k in [
            3.0, 1.5, 1.02, 1.0, 0.5, 0.02, -0.02, -0.5, -1.0, -1.5, -3.0, -10.0, -1000.0,
        ] {
            // the flats at `x = y = c`, the arc between them `k` zones long
            let c = R * sin(FRAC_PI_4 + 0.5 * k * zone / R);
            let d = c - F;
            let truth = area(R, c) * H;
            let asks = [(flats[0], mm(d)), (flats[1], mm(d))];
            let of = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
            let mv = with_cx(|cx| move_faces(&b, &flats, Motion::Offset(mm(d)), cx));
            let case = format!("{name} k {k}");
            if k > 0.0 && k <= 1.0 {
                assert!(
                    of.is_err(),
                    "{case}: offset {:?}",
                    of.map(|x| x.body.faces().len())
                );
                assert!(
                    mv.is_err(),
                    "{case}: move {:?}",
                    mv.map(|x| x.body.faces().len())
                );
                continue;
            }
            let of = of.unwrap_or_else(|e| panic!("{case}: offset {e:?}"));
            let mv = mv.unwrap_or_else(|e| panic!("{case}: move {e:?}"));
            for (op, body, warnings) in [
                ("offset", &of.body, &of.report.warnings),
                ("move", &mv.body, &mv.report.warnings),
            ] {
                let case = format!("{case} {op}");
                assert_eq!(body.faces().len(), if k > 0.0 { 6 } else { 5 }, "{case}");
                assert!(warnings.is_empty(), "{case}: {warnings:?}");
                assert!(body.removed().is_empty(), "{case}");
                sound(&case, body);
                let v = vol(body);
                assert!(
                    ((v - truth) / truth).abs() < 1e-11,
                    "{case}: {v} against {truth}"
                );
            }
        }
    }
}
