// Written for solidcorex. Apache-2.0.
//! Edit Face (row PF6090; SolidCraft `cmd::edit_face` tests, #33993 and #35146): a face's
//! control points moved and kept as an offset field ([`field_of_moves`]), added to the face
//! again on every evaluation ([`field_face`]). Each SolidCraft test's geometry restated on a
//! plain body: the edited net is the old one plus the moves exactly, the field follows its face
//! through an upstream change, a cylinder widened at its top is a frustum with its cap
//! following, a box's top raised takes its walls along, a lifted rim and held or stray points
//! are refused by name. The pin's ops tests (`face_cvs.rs`, Edit Face) are the cylinder's.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use crate::common::{doc, mm, plain, with_cx};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, NetRefusal, NetUnsupported, face_net, field_face,
    field_of_moves,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::offset_field::{FieldError, Lock, Locks, OffsetField};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the full check, of class `class`.
fn full(b: &Brep, class: Class) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, class);
}

/// SolidCraft's panel: the control-point cubic through (0, 0), (10, 10), (20, -10), (30, 0)
/// (u, one cubic span) at `z = 0`, `10` and `top` (v, one quadratic span): a net with a point
/// inside it each way, as one sheet.
fn panel_surface(top: f64) -> NurbsSurface<3> {
    let cubic = [[0.0, 0.0], [10.0, 10.0], [20.0, -10.0], [30.0, 0.0]];
    let pts: Vec<[f64; 3]> = cubic
        .iter()
        .flat_map(|&[x, y]| [0.0, 10.0, top].map(|z| [x, y, z]))
        .collect();
    NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 3, pts).unwrap(),
        None,
    )
    .unwrap()
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn only_face(b: &Brep) -> FaceId {
    let mut faces = b.faces();
    let f = faces.next().unwrap().id();
    assert!(faces.next().is_none(), "one face");
    f
}

fn nurbs_of(b: &Brep, f: FaceId) -> NurbsSurface<3> {
    match b.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not on a NURBS surface: {other:?}"),
    }
}

fn sum(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn near(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    a.iter().zip(b).all(|(x, y)| (x - y).abs() <= tol)
}

/// `body`'s face `f` displaced by the field of `moves` made on it, `locks` held.
fn edited(body: &Brep, f: FaceId, moves: &[((usize, usize), [f64; 3])], locks: Locks) -> Brep {
    let field = with_cx(|cx| field_of_moves(body, f, moves, locks, cx).unwrap());
    with_cx(|cx| field_face(body, f, &field, cx).unwrap()).body
}

/// SolidCraft `an_inner_point_moves_by_exactly_its_move_and_the_sides_stay`: point (1, 1)
/// moved by (0, 4, 3), |(0, 4, 3)| = 5. The edited net is the old one with that point
/// displaced and every other point (each side's row with it) where it was: one face, the
/// same edges at the same places.
#[test]
fn an_inner_point_moves_by_exactly_its_move_and_the_sides_stay() {
    let b = sheet(panel_surface(20.0));
    let f = only_face(&b);
    let before = nurbs_of(&b, f);
    let by = [0.0, 4.0, 3.0];
    let field = with_cx(|cx| field_of_moves(&b, f, &[((1, 1), by)], Locks::default(), cx).unwrap());
    let largest = field
        .vectors()
        .points()
        .iter()
        .map(|v| v.iter().map(|c| c * c).sum::<f64>().sqrt())
        .fold(0.0, f64::max);
    assert!((largest - 5.0).abs() <= 1e-12, "{largest}");
    assert_eq!(field.degrees(), [3, 2], "the face's own degrees");
    let r = with_cx(|cx| field_face(&b, f, &field, cx).unwrap()).body;
    full(&r, Class::Sheet);
    assert_eq!(r.faces().count(), 1);
    assert_eq!(r.edges().count(), b.edges().count());
    let after = nurbs_of(&r, f);
    assert_eq!(after.knots(ParamAxis::U), before.knots(ParamAxis::U));
    assert_eq!(after.knots(ParamAxis::V), before.knots(ParamAxis::V));
    for i in 0..4 {
        for j in 0..3 {
            let p = *before.points().get(i, j).unwrap();
            let want = if (i, j) == (1, 1) { sum(p, by) } else { p };
            assert_eq!(*after.points().get(i, j).unwrap(), want, "point ({i}, {j})");
        }
    }
    // no edge moved: every vertex where it was
    for (v, w) in b.vertices().zip(r.vertices()) {
        assert_eq!(v.point(), w.point());
    }
}

/// SolidCraft `the_edit_follows_its_face_through_an_upstream_change`: the field made on the
/// panel, added to the panel built again with its top section at 35, is that panel's net with
/// the same point displaced the same way, as the panel built that way from the start and
/// edited there.
#[test]
fn the_edit_follows_its_face_through_an_upstream_change() {
    let by = [0.0, -6.0, 0.0];
    let first = sheet(panel_surface(20.0));
    let f = only_face(&first);
    let field =
        with_cx(|cx| field_of_moves(&first, f, &[((1, 1), by)], Locks::default(), cx).unwrap());
    let later = sheet(panel_surface(35.0));
    let g = only_face(&later);
    let r = with_cx(|cx| field_face(&later, g, &field, cx).unwrap()).body;
    full(&r, Class::Sheet);
    let base = nurbs_of(&later, g);
    let now = nurbs_of(&r, g);
    for i in 0..4 {
        for j in 0..3 {
            let p = *base.points().get(i, j).unwrap();
            let want = if (i, j) == (1, 1) { sum(p, by) } else { p };
            assert!(
                near(*now.points().get(i, j).unwrap(), want, 1e-12),
                "point ({i}, {j})"
            );
        }
    }
    // the same as the panel built at 35 and edited there
    assert_eq!(
        now.points(),
        nurbs_of(&edited(&later, g, &[((1, 1), by)], Locks::default()), g).points()
    );
}

/// The pin's kernel `a_field_follows_the_surface_after_its_net_changes_upstream`, on a body:
/// the panel's face built again on another net (knots inserted along u, v raised to cubic,
/// the same shape) takes the field of an inner move on its own box, `S + D` at every point;
/// no side moved, so its edges stay.
#[test]
fn a_field_on_a_face_whose_net_changed_upstream_is_added_on_its_box() {
    let s = panel_surface(20.0);
    let b = sheet(s.clone());
    let f = only_face(&b);
    let by = [1.0, 2.0, -3.0];
    let field = with_cx(|cx| field_of_moves(&b, f, &[((1, 1), by)], Locks::default(), cx).unwrap());
    let refined = s
        .insert_knot(ParamAxis::U, 0.4, 1)
        .unwrap()
        .elevate(ParamAxis::V, 1)
        .unwrap();
    let other = sheet(refined.clone());
    let g = only_face(&other);
    let r = with_cx(|cx| field_face(&other, g, &field, cx).unwrap()).body;
    full(&r, Class::Sheet);
    let now = nurbs_of(&r, g);
    let moved = s
        .with_points({
            let mut n = s.points().clone();
            n.row_mut(1).unwrap()[1] = sum(n.row(1).unwrap()[1], by);
            n
        })
        .unwrap();
    let at = |x: &NurbsSurface<3>, u: f64, v: f64| x.point([u, v], [Approach::Above; 2]).unwrap();
    for a in 0..=10_u32 {
        for c in 0..=10_u32 {
            let (u, v) = (f64::from(a) / 10.0, f64::from(c) / 10.0);
            assert!(near(at(&now, u, v), at(&moved, u, v), 1e-9), "({u}, {v})");
        }
    }
    for (v, w) in other.vertices().zip(r.vertices()) {
        assert_eq!(v.point(), w.point());
    }
    // a field made on the finer net that moves a side cannot be carried back onto the coarser
    // face: the sum is on another net than the face's, whose sides' points the neighbours follow
    let side =
        with_cx(|cx| field_of_moves(&other, g, &[((0, 1), by)], Locks::default(), cx).unwrap());
    let refused = with_cx(|cx| field_face(&b, f, &side, cx).unwrap_err());
    assert!(
        matches!(refused, LocalError::Unsupported(LocalCause::Net(NetUnsupported::NetChanged(h))) if h == f),
        "{refused:?}"
    );
}

/// A cylinder of radius 10 and height 20 on the plain frame.
fn can() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap()
}

/// The net points of face `f` of `b` an Edit Face moves, with their indices.
fn edit_points(b: &Brep, f: FaceId) -> Vec<((usize, usize), [f64; 3])> {
    let net = with_cx(|cx| face_net(b, f, cx).unwrap());
    let pts = net.surface.points();
    let mut out = Vec::new();
    for i in 0..pts.nrows() {
        for j in 0..pts.ncols() {
            out.push(((i, j), *pts.get(i, j).unwrap()));
        }
    }
    out
}

/// SolidCraft `a_cylinder_widened_at_its_top_is_a_frustum_with_its_cap_following` (and the
/// pin's ops `an_edit_face_widens_a_cylinder_s_top_and_the_cap_follows`): the side on its
/// exact rational form, every point of its top row moved out from the axis by half the
/// radius. Each point moves with its weight kept, so the top rim is a circle of radius 15 and
/// the side a cone's frustum; the top cap follows the rim in its plane, the bottom stays. The
/// volume is the frustum's, `pi h (r^2 + r R + R^2) / 3`, the same three faces.
#[test]
fn a_cylinder_widened_at_its_top_is_a_frustum_with_its_cap_following() {
    let m = can();
    let (b, wall) = (m.body, m.faces.wall);
    assert!((vol(&b) - PI * 100.0 * 20.0).abs() < 1e-9 * vol(&b));
    let moves: Vec<_> = edit_points(&b, wall)
        .into_iter()
        .filter(|(_, p)| (p[2] - 20.0).abs() < 1e-9)
        .map(|(at, p)| (at, [0.5 * p[0], 0.5 * p[1], 0.0]))
        .collect();
    assert!(moves.len() >= 3, "{moves:?}");
    let r = edited(&b, wall, &moves, Locks::default());
    full(&r, Class::Solid);
    assert_eq!(r.faces().count(), 3, "the same three faces");
    for v in r.vertices() {
        let p = v.point();
        let r2 = p.x * p.x + p.y * p.y;
        if (p.z - 20.0).abs() < 1e-9 {
            assert!((r2 - 225.0).abs() < 1e-8, "{p:?}");
        } else {
            assert!(p.z.abs() < 1e-9 && (r2 - 100.0).abs() < 1e-8, "{p:?}");
        }
    }
    let frustum = PI * 20.0 * (100.0 + 150.0 + 225.0) / 3.0;
    let v = vol(&r);
    assert!((v - frustum).abs() <= 1e-9 * frustum, "{v} vs {frustum}");
}

/// SolidCraft `a_box_top_raised_takes_its_walls_along_and_a_lifted_rim_is_refused`: a 10 mm
/// cube's flat top on its exact form (the Coons spline of its edges), all its points raised by
/// 2: the walls follow the top's edges up in their own planes, and the box is 2 taller, 1200.
/// The cylinder's top row lifted off its flat cap where y > 5 is refused naming the plane
/// that cannot follow (the pin's ops `an_edit_face_that_lifts_a_rim_off_its_flat_cap_is_
/// refused_in_words`).
#[test]
fn a_box_top_raised_takes_its_walls_along_and_a_lifted_rim_is_refused() {
    let m = scx_make::block(&plain(), [mm(10.0); 3], &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, top) = (m.body, m.faces.top);
    let moves: Vec<_> = edit_points(&b, top)
        .into_iter()
        .map(|(at, _)| (at, [0.0, 0.0, 2.0]))
        .collect();
    let r = edited(&b, top, &moves, Locks::default());
    full(&r, Class::Solid);
    assert_eq!(r.faces().count(), 6);
    let v = vol(&r);
    assert!((v - 1200.0).abs() <= 1e-9 * 1200.0, "{v}");

    let m = can();
    let (c, wall) = (m.body, m.faces.wall);
    let moves: Vec<_> = edit_points(&c, wall)
        .into_iter()
        .filter(|(_, p)| (p[2] - 20.0).abs() < 1e-9 && p[1] > 5.0)
        .map(|(at, _)| (at, [0.0, 0.0, 3.0]))
        .collect();
    assert!(!moves.is_empty());
    let field = with_cx(|cx| field_of_moves(&c, wall, &moves, Locks::default(), cx).unwrap());
    let lifted = with_cx(|cx| field_face(&c, wall, &field, cx).unwrap_err());
    assert!(
        matches!(lifted, LocalError::Unsupported(LocalCause::Net(NetUnsupported::LeavesPlane { face, .. })) if face == m.faces.top),
        "{lifted:?}"
    );
    assert!(lifted.to_string().contains("plane"), "{lifted}");
}

/// SolidCraft `locked_points_and_hostile_moves_are_refused`: a point a lock holds, a point
/// past the net and a move not finite are refused by name; moves that move nothing make a
/// field that is zero (the client refuses it as moving nothing).
#[test]
fn locked_points_and_stray_moves_are_refused() {
    let b = sheet(panel_surface(20.0));
    let f = only_face(&b);
    let field = |moves: &[((usize, usize), [f64; 3])], locks| {
        with_cx(|cx| field_of_moves(&b, f, moves, locks, cx))
    };
    let refusal = |e: Result<OffsetField, LocalError>| match e {
        Err(LocalError::Refused(LocalRefusal::Net(NetRefusal::Field(why)))) => why,
        other => panic!("{other:?}"),
    };
    let held = Locks {
        u_min: Lock::G1,
        v_min: Lock::G1,
        ..Locks::default()
    };
    let e = refusal(field(&[((1, 1), [0.0, 1.0, 0.0])], held));
    assert_eq!(e, FieldError::Held { row: 1, column: 1 });
    assert!(e.to_string().contains("lock"), "{e}");
    let e = refusal(field(&[((40, 1), [0.0, 1.0, 0.0])], Locks::default()));
    assert_eq!(e, FieldError::OutsideNet { row: 40, column: 1 });
    assert!(e.to_string().contains("outside the net"), "{e}");
    let e = refusal(field(
        &[((1, 1), [0.0, f64::INFINITY, 0.0])],
        Locks::default(),
    ));
    assert_eq!(e, FieldError::NotFinite);
    assert!(
        field(&[((1, 1), [0.0; 3])], Locks::default())
            .unwrap()
            .is_zero()
    );
}
