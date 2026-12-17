// Written for solidcorex. Apache-2.0.
//! SolidCraft `kernel-solidcore/src/display_plan_tests.rs::matched_face_replacement_qualifies_half_spaces_and_keeps_history`
//! (batch B11 of row PF3018), its kernel half as an scx library test. SolidCraft's
//! `replace_matched_face` is a fast path that puts a skin in place of a face it covers, and
//! declines where the general boolean must decide; which inputs it takes, and the history it
//! keeps, are the app's. What the kernel answers:
//!
//! - the 2 x 2 x 2 box's top replaced by a bicubic patch over it whose four inner control
//!   points stand at `+1` or `-1`: each inner Bernstein product integrates to a sixteenth of
//!   the square, so the box gains or loses exactly 1 (9 or 7);
//! - the box less a box of half its height on its top (the skin with coincident walls): 4,
//!   six faces.
//!
//! Row KS-40: SolidCraft's `surface_replace/coincident.rs` (a cut whose skin lies on some of
//! the base's planar walls) trims each wall in its own plane and sews; that route exists to
//! keep the pin's surface intersector off walls that coincide over whole regions. The skin
//! with the opening's face closes into the cutter (the app sews it), and scx's boolean
//! subtracts it with the coincident regions decided as such, so the kernel answer is the
//! boolean: the tests below are the pin's coincident cases (`display_plan_tests.rs`, the
//! frustum standing on the floor; `forms_prototype.rs`, a Form skin whose walls are NURBS
//! patches lying in the base's wall planes) on it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_local::replace_faces;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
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

fn sound(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
}

/// The bicubic Bezier patch over `[-1, 1]^2` at `z = 0` whose four inner control points
/// stand at `z = lift`: on the square's sides it is the square's edges.
fn bump(lift: f64) -> Surface {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..4_u8 {
        for j in 0..4_u8 {
            let inner = (1..3).contains(&i) && (1..3).contains(&j);
            pts.push([
                -1.0 + 2.0 * f64::from(i) / 3.0,
                -1.0 + 2.0 * f64::from(j) / 3.0,
                if inner { lift } else { 0.0 },
            ]);
        }
    }
    let net = Net::new(4, 4, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

fn box_down(depth: f64) -> scx_make::Made<scx_make::BlockFaces> {
    let f = Frame::new(
        Point3::new(-1.0, -1.0, -depth),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| block(&f, [2.0, 2.0, depth].map(Length::from_mm), cx).unwrap())
}

#[test]
fn matched_face_replacement_qualifies_half_spaces_and_keeps_history() {
    let base = box_down(2.0);
    for (lift, want) in [(1.0, 9.0), (-1.0, 7.0)] {
        let done = with_cx(|cx| replace_faces(&base.body, &[(base.faces.top, bump(lift))], cx))
            .unwrap_or_else(|e| panic!("lift {lift}: {e:?}"));
        sound(&done.body, &format!("lift {lift}"));
        let v = vol(&done.body);
        assert!((v - want).abs() < 1e-9 * want, "lift {lift}: {v} vs {want}");
    }
    let tool = box_down(1.0);
    let cut = with_cx(|cx| boolean(&base.body, &tool.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    sound(&cut, "coincident walls");
    assert_eq!(cut.faces().count(), 6);
    assert!((vol(&cut) - 4.0).abs() < 1e-12, "{}", vol(&cut));
    assert!(
        (vol(&base.body) - 8.0).abs() < 1e-12,
        "the base is as it was"
    );
}

/// The bilinear NURBS patch through the four corners `[p00, p10, p01, p11]`: a plane given
/// as a spline, as a converted Form gives its flat walls.
fn flat_patch(c: [[f64; 3]; 4]) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, vec![c[0], c[2], c[1], c[3]]).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// The bicubic patch of [`bump`] moved down to `z = z0`.
fn bump_at(z0: f64, lift: f64) -> Surface {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..4_u8 {
        for j in 0..4_u8 {
            let inner = (1..3).contains(&i) && (1..3).contains(&j);
            pts.push([
                -1.0 + 2.0 * f64::from(i) / 3.0,
                -1.0 + 2.0 * f64::from(j) / 3.0,
                z0 + if inner { lift } else { 0.0 },
            ]);
        }
    }
    let net = Net::new(4, 4, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// `display_plan_tests.rs::matched_face_replacement_qualifies_half_spaces_and_keeps_history`,
/// its frustum (row KS-40): the 2 x 2 x 2 box less the square frustum from the side-1 square
/// on its floor to its whole top (the skin's small end coincides with the floor). The floor
/// keeps a square hole (two loops), and the volume is `8 - h/3 (A1 + A2 + sqrt(A1 A2))` with
/// `h = 2`, `A1 = 1`, `A2 = 4`: `8 - 14/3 = 10/3`.
#[test]
fn a_frustum_standing_on_the_floor_cuts_a_hole_in_it() {
    let base = box_down(2.0);
    let corners = [
        [-0.5, -0.5, -2.0],
        [0.5, -0.5, -2.0],
        [0.5, 0.5, -2.0],
        [-0.5, 0.5, -2.0],
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let rings: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    let frustum = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap());
    let cut = with_cx(|cx| boolean(&base.body, &frustum.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    sound(&cut, "frustum on the floor");
    let want = 10.0 / 3.0;
    assert!((vol(&cut) - want).abs() < 1e-12, "{} vs {want}", vol(&cut));
    let floor = cut
        .faces()
        .filter(|f| {
            let o = Point2::new(0.0, 0.0);
            matches!(f.surface(), Surface::Plane(p)
                if (p.point(o).z + 2.0).abs() < 1e-12 && p.normal(o).z.abs() > 0.99)
        })
        .map(|f| f.loops().len())
        .collect::<Vec<_>>();
    assert_eq!(floor, [2], "one floor, holed by the frustum's small end");
}

/// `forms_prototype.rs::a_matched_cut_trims_coincident_form_walls_and_conserves_volume`, its
/// kernel half (row KS-40): a Form skin matched into the 2 x 2 x 2 box's top, its four walls
/// flat spline patches lying in the box's wall planes from `z = -1` up, its floor the bump
/// [`bump_at`] at `z = -1` sagging `1/2` (so the cutter holds `4 + 1/2`), closed by the
/// opening's face. The cut conserves volume: `8 - 9/2 = 7/2`, and keeps no sliver of wall.
#[test]
fn a_form_cutter_with_spline_walls_in_the_wall_planes_conserves_volume() {
    let base = box_down(2.0);
    let tool = box_down(1.0);
    let (w, s) = (1.0, 1.5);
    // Each side's plane as a spline patch overhanging the wall, its parameters running so
    // the patch normal points out of the tool as the side's does.
    let walls = [
        [[-s, -w, -s], [s, -w, -s], [-s, -w, 0.5], [s, -w, 0.5]],
        [[w, -s, -s], [w, s, -s], [w, -s, 0.5], [w, s, 0.5]],
        [[s, w, -s], [-s, w, -s], [s, w, 0.5], [-s, w, 0.5]],
        [[-w, s, -s], [-w, -s, -s], [-w, s, 0.5], [-w, -s, 0.5]],
    ];
    let mut with: Vec<_> = tool
        .faces
        .sides
        .iter()
        .zip(walls)
        .map(|(&f, c)| (f, flat_patch(c)))
        .collect();
    with.push((tool.faces.bottom, bump_at(-1.0, -0.5)));
    let cutter = with_cx(|cx| replace_faces(&tool.body, &with, cx))
        .unwrap_or_else(|e| panic!("the Form cutter: {e:?}"))
        .body;
    sound(&cutter, "the Form cutter");
    let splines = cutter
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count();
    assert_eq!(splines, 5, "the walls and the floor are spline patches");
    let held = 4.0 + 0.5;
    assert!(
        (vol(&cutter) - held).abs() < 1e-9 * held,
        "{}",
        vol(&cutter)
    );
    let cut = with_cx(|cx| boolean(&base.body, &cutter, BooleanOp::Subtract, cx))
        .unwrap_or_else(|e| panic!("the cut: {e:?}"))
        .body;
    sound(&cut, "Form cut");
    let want = 8.0 - held;
    assert!(
        (vol(&cut) - want).abs() < 1e-9 * want,
        "{} vs {want}",
        vol(&cut)
    );
    assert!(
        (vol(&cut) + vol(&cutter) - 8.0).abs() < 1e-9 * 8.0,
        "exact wall trimming conserves volume"
    );
    assert_eq!(
        cut.faces().count(),
        6,
        "four walls, the floor and the sagging bump"
    );
}
