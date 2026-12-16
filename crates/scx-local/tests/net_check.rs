// Written for solidcorex. Apache-2.0.
//! The findings on a face's control net ([`face_net_check`], PF2084, the pin's ops
//! `surface_cvs::face_net_check`, #26531): the pin's own tests (a smooth bicubic checks
//! clean, an inserted knot is removable, a needed knot is not) and SolidCraft's two
//! `inspect.control_net_check` cases (a clean extruded cubic; two control points 0.02 apart,
//! a pair at both ends of the extrusion).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_local::{
    KnotCheck, KnotSkip, LocalError, LocalRefusal, NetRefusal, RemovedKnot, face_net_check,
};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

/// A clamped knot vector of degree `d` on `[0, 1]` with no inner knot (a Bézier).
fn bezier(d: usize) -> KnotVector {
    let mut k = vec![0.0; d + 1];
    k.extend(vec![1.0; d + 1]);
    KnotVector::new(d, k).unwrap()
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// A bicubic Bézier patch over `[0, 9] x [0, 9]`, its sides the pin's test's four bent
/// cubics, its inner points raised and lowered.
fn bicubic() -> NurbsSurface<3> {
    let z = [
        [0.0, 2.0, -1.0, 0.0],
        [2.0, 1.5, -0.5, 1.0],
        [-1.0, 0.5, 1.0, -2.0],
        [0.0, 1.0, 2.0, 0.0],
    ];
    let mut pts = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            pts.push([3.0 * i as f64, 3.0 * j as f64, h]);
        }
    }
    NurbsSurface::new(bezier(3), bezier(3), Net::new(4, 4, pts).unwrap(), None).unwrap()
}

/// The pin's `a_smooth_bicubic_checks_clean`: no near points, no creases, no knot to remove
/// (the bicubic has none inside).
#[test]
fn a_smooth_bicubic_checks_clean() {
    let b = sheet(bicubic());
    let face = b.faces().next().unwrap().id();
    let check = face_net_check(&b, face, 1000, 0.2).unwrap();
    assert!(
        check.findings.near.is_empty() && check.findings.creases.is_empty(),
        "{check:?}"
    );
    assert_eq!(check.knots, KnotCheck::NoneRemovable);
    assert!(check.findings.spacing > 0.0);
}

/// The pin's `an_inserted_knot_is_removable_within_the_tolerance`: the bicubic with a knot
/// inserted at u = 0.5 is over-specified, and the knot comes out again, back to 4 by 4
/// points, within rounding of the surface (its certified bound), at either preset
/// tolerance. A tolerance that is no positive number checks no knots and says so; the net's
/// read refuses as [`scx_local::surface_net`] does.
#[test]
fn an_inserted_knot_is_removable_within_the_tolerance() {
    let refined = bicubic().insert_knot(ParamAxis::U, 0.5, 1).unwrap();
    let b = sheet(refined);
    let face = b.faces().next().unwrap().id();
    for tol in [0.2, 0.05] {
        let check = face_net_check(&b, face, 1000, tol).unwrap();
        assert_eq!(
            (
                check.net.surface.points().nrows(),
                check.net.surface.points().ncols()
            ),
            (5, 4)
        );
        let KnotCheck::Removable {
            removed,
            count,
            bound,
        } = check.knots
        else {
            panic!("removable at {tol}: {check:?}")
        };
        assert_eq!(count, [4, 4]);
        assert_eq!(
            removed,
            [
                vec![RemovedKnot {
                    value: 0.5,
                    times: 1
                }],
                vec![]
            ]
        );
        assert!((0.0..1e-9).contains(&bound), "{bound}");
    }
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            face_net_check(&b, face, 1000, tol).unwrap().knots,
            KnotCheck::Skipped(KnotSkip::Tolerance)
        );
    }
    assert!(matches!(
        face_net_check(&b, face, 19, 0.2),
        Err(LocalError::Refused(LocalRefusal::Net(
            NetRefusal::TooLarge { count: 20, max: 19 }
        )))
    ));
}

/// The pin's `a_needed_knot_is_not_removable`: the refined bicubic with one inner point
/// moved by 1 is no longer a cubic Bézier within 0.05, so its knot stays.
#[test]
fn a_needed_knot_is_not_removable() {
    let refined = bicubic().insert_knot(ParamAxis::U, 0.5, 1).unwrap();
    let mut pts = refined.points().points().to_vec();
    pts[2 * 4 + 1][2] += 1.0;
    let moved = refined.with_points(Net::new(5, 4, pts).unwrap()).unwrap();
    let b = sheet(moved);
    let face = b.faces().next().unwrap().id();
    let check = face_net_check(&b, face, 1000, 0.05).unwrap();
    assert_eq!(check.knots, KnotCheck::NoneRemovable, "{check:?}");
}

/// A cubic through the four XY points `xy` extruded 20 up: a 4 by 2 net, cubic along u,
/// straight along v, its points at z = 0 and z = 20.
fn extruded_cubic(xy: [[f64; 2]; 4]) -> Brep {
    let mut pts = Vec::new();
    for [x, y] in xy {
        pts.push([x, y, 0.0]);
        pts.push([x, y, 20.0]);
    }
    sheet(NurbsSurface::new(bezier(3), bezier(1), Net::new(4, 2, pts).unwrap(), None).unwrap())
}

/// SolidCraft's `a_clean_net_checks_with_no_findings` (gate 911, G24): the extruded cubic's
/// net is clean; its typical spacing is the median of its neighbours' distances (20, the
/// extrusion), and a Bézier has no inner knot to remove at the print preset (0.2).
#[test]
fn a_clean_extruded_cubic_checks_with_no_findings() {
    let b = extruded_cubic([[0.0, 0.0], [10.0, 10.0], [20.0, -10.0], [30.0, 0.0]]);
    let face = b.faces().next().unwrap().id();
    let check = face_net_check(&b, face, 1 << 16, 0.2).unwrap();
    let f = &check.findings;
    assert!(
        f.near.is_empty() && f.creases.is_empty() && !f.near_truncated,
        "{f:?}"
    );
    assert_eq!(f.spacing, 20.0);
    assert_eq!(
        (f.near_limit, f.crease_limit),
        (0.05 * f.spacing, 0.25 * f.spacing)
    );
    assert_eq!(check.knots, KnotCheck::NoneRemovable);
}

/// SolidCraft's `two_points_0_02_apart_are_found_with_stable_ids` (gate 911, G24): two
/// control points of the cubic 0.02 apart are a pair at both ends of the extrusion, each
/// with its distance, its midpoint and the join's bound (half the distance); no crease run
/// (two points across are no run); the same on a second call.
#[test]
fn two_points_0_02_apart_are_a_pair_at_both_ends() {
    let b = extruded_cubic([[0.0, 0.0], [10.0, 10.0], [10.02, 10.0], [30.0, 0.0]]);
    let face = b.faces().next().unwrap().id();
    let check = face_net_check(&b, face, 1 << 16, 0.05).unwrap();
    let f = &check.findings;
    assert_eq!(f.near.len(), 2, "{f:?}");
    for (pair, z) in f.near.iter().zip([0.0, 20.0]) {
        assert_eq!((pair.a.0, pair.b.0, pair.a.1), (1, 2, pair.b.1), "{pair:?}");
        assert!((pair.distance - 0.02).abs() < 1e-9, "{pair:?}");
        assert!((pair.join_bound.unwrap() - 0.01).abs() < 1e-9, "{pair:?}");
        let [x, y, h] = pair.midpoint;
        assert!(
            (x - 10.01).abs() < 1e-9 && (y - 10.0).abs() < 1e-9 && (h - z).abs() < 1e-9,
            "{pair:?}"
        );
    }
    assert!(f.creases.is_empty(), "{f:?}");
    assert_eq!(face_net_check(&b, face, 1 << 16, 0.05).unwrap(), check);
}
