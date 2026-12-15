// Written for solidcorex. Apache-2.0.
//! The pin's #12127 tests (row `PF3899`): an equal chamfer along a chain of straight edges and
//! the arcs of tighter corner rounds between them, past the rounds' radius `r`. Its rail on the
//! base is the walls' offset by `d`, which comes to a sharp corner `P`; its rail on each corner
//! round stays the arc at depth `d`; each corner is the cone from that arc straight to `P`, the
//! chord surface of the round's tight corner (`scx_blend`'s `tight` module, row `PF102`).
//!
//! Closed form (the pin's `chamfer_past_corners_taken`): for a corner turning `theta`, `P`
//! stands `s = (d - r) tan(theta / 2)` past each run's end section, so each run end loses the
//! wedge `s d^2 / 6` and the corner's cone, apex `P`, takes `(2 d / 3)` times its plan area
//! `r s + r^2 theta / 2`; the straight runs between the arcs' tangent lines take `d^2 / 2` each
//! unit of length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use crate::sc::b4::base::{
    blend, block, chamfer_ask, cut, edge_at, edges_at, extrude_on, faces, full_clean, p3, plane_xy,
    polygon, round_ask, vol,
};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::fmath;
use scx_num::vector3d::Point3;

/// The edges whose curve's middle satisfies `keep`.
fn edges_where(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                keep(curve.point(interval.mid())).then_some(e.id())
            }
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The volume an equal chamfer of distance `d` takes off (convex) or adds (concave) along a
/// closed chain of straight runs (`straight` long between the arcs' tangent lines) and corner
/// arcs of radius `r` turning `thetas`, past the arcs' radius (`d > r`).
fn taken_past(d: f64, r: f64, straight: f64, thetas: &[f64]) -> f64 {
    let corners: f64 = thetas
        .iter()
        .map(|&th| {
            let s = (d - r) * fmath::tan(0.5 * th);
            -2.0 * s * d * d / 6.0 + (2.0 * d / 3.0) * (r * s + 0.5 * r * r * th)
        })
        .sum();
    straight * d * d / 2.0 + corners
}

/// `b` is a solid with no finding under the Full check, and nothing undecided but faces
/// crossing a hair over the allowance (`Why::Precision`): the check's reading of a long tight
/// corner patch against its tangent flank at the patch's pole, the ball's as the chord's (the
/// slab's rim rounded 4 or 10 is held the same way; row `PF4291`).
fn clean_but_tangent_seams(b: &Brep, what: &str) {
    let found =
        crate::sc::b4::base::with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert!(
        found.undecided.iter().all(|u| matches!(
            u,
            scx_check::Undecided::FacesCross {
                why: scx_check::Why::Precision,
                ..
            }
        )),
        "{what}: {found:?}"
    );
    assert_eq!(found.class, scx_check::Class::Solid, "{what}");
}

/// The slab of #12127: a 200 x 40 x 13.2 box, its four upright edges rounded R2.5.
fn slab() -> Brep {
    let b = block([0.0, -7.5, 0.0], [200.0, 32.5, 13.2]);
    let corners = [
        p3(0.0, -7.5, 6.0),
        p3(200.0, -7.5, 6.0),
        p3(0.0, 32.5, 6.0),
        p3(200.0, 32.5, 6.0),
    ]
    .map(|q| edge_at(&b, q));
    blend(&b, &[round_ask(corners.to_vec(), 2.5)]).unwrap()
}

/// The slab's top rim: its four lines and four arcs.
fn rim(b: &Brep) -> Vec<EdgeId> {
    let top = edges_where(b, |m| (m.z - 13.2).abs() < 1e-9);
    assert_eq!(top.len(), 8);
    top
}

/// The pin's `a_chamfer_chain_past_its_corner_rounds_comes_to_a_sharp_inner_corner` (#12127):
/// the slab's top rim chamfered `d`. Up to `r` it builds as before (the chamfer's triangle
/// turned about each round's axis, Pappus); past it, with sharp inner corners and the corner
/// cones, at [`taken_past`]; both give `L r^2 / 2 + (2 / 3) pi r^3` at `d = r`. Every result is
/// one Full-clean solid of 18 faces. The rim rounded just below `r` builds too, at its own
/// closed form. A chamfer as deep as the slab is refused.
#[test]
fn a_chamfer_chain_past_its_corner_rounds_comes_to_a_sharp_inner_corner() {
    let (w, depth, h, r) = (200.0, 40.0, 13.2, 2.5);
    let rounded = w * depth * h - 4.0 * h * r * r * (1.0 - PI / 4.0);
    let runs = 2.0 * (w - 2.0 * r) + 2.0 * (depth - 2.0 * r);
    let taken = |d: f64| {
        if d <= r {
            runs * d * d / 2.0 + 4.0 * (PI / 2.0) * (d * d / 2.0) * (r - d / 3.0)
        } else {
            taken_past(d, r, runs, &[PI / 2.0; 4])
        }
    };
    let b = slab();
    assert!((vol(&b) - rounded).abs() < 1e-9 * rounded);
    for d in [2.49, 2.499, 2.5, 2.75, 3.0, 4.0, 10.0] {
        let got = blend(&b, &[chamfer_ask(rim(&b), d)]).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        if d < 9.0 {
            full_clean(&got, &format!("d {d}"));
        } else {
            clean_but_tangent_seams(&got, &format!("d {d}"));
        }
        assert_eq!(faces(&got), 18, "d {d}");
        let (v, want) = (vol(&got), rounded - taken(d));
        assert!((v - want).abs() < 1e-9 * want, "d {d}: {v} vs {want}");
    }
    for rho in [2.49, 2.499] {
        let got =
            blend(&b, &[round_ask(rim(&b), rho)]).unwrap_or_else(|e| panic!("rho {rho}: {e:?}"));
        full_clean(&got, &format!("rho {rho}"));
        assert_eq!(faces(&got), 18, "rho {rho}");
        let section = rho * rho * (1.0 - PI / 4.0);
        let centroid = rho * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let want = rounded - (runs * section + 4.0 * (PI / 2.0) * section * (r - centroid));
        let v = vol(&got);
        assert!((v - want).abs() < 1e-9 * want, "rho {rho}: {v} vs {want}");
    }
    // the chain off: one straight edge, its run's prism and no more than the whole edge's
    let one = edge_at(&b, p3(100.0, -7.5, 13.2));
    let got = blend(&b, &[chamfer_ask(vec![one], 3.0)]).unwrap();
    full_clean(&got, "one edge");
    assert_eq!(faces(&got), 11);
    let off = rounded - vol(&got);
    assert!(
        off >= (w - 2.0 * r) * 4.5 - 1e-6 && off <= w * 4.5 + 1e-6,
        "{off}"
    );
    // as deep as the slab: refused (the pin names a size below it that builds; scx refuses the
    // runs rolling off the sides naming none, as before `PF3899`: row `PF4290`)
    let e = blend(&b, &[chamfer_ask(rim(&b), h)]).unwrap_err();
    if let Some(fits) = crate::sc::b4::named_fit(&e) {
        assert!(fits > 0.0 && fits < h, "{fits}");
        blend(&b, &[chamfer_ask(rim(&b), fits)]).unwrap_or_else(|e| panic!("{fits}: {e:?}"));
    }
}

/// The pin's `convex_trapezoid_chamfered_past_its_corner_rounds` (#12127): a trapezoidal prism
/// (turns of 90, 90, 120 and 60 degrees) with its uprights rounded 2, its top loop chamfered
/// 4.5: one Full-clean solid of 18 faces taking off [`taken_past`], which at the 120 and 60
/// degree corners is not the right angle's.
#[test]
fn convex_trapezoid_chamfered_past_its_corner_rounds() {
    let dx = 20.0 / f64::sqrt(3.0);
    let outline = [
        [-20.0, -20.0],
        [20.0 + dx, -20.0],
        [20.0 - dx, 20.0],
        [-20.0, 20.0],
    ];
    let prism = extrude_on(&plane_xy(), polygon(&outline), Vec::new(), 0.0, 20.0);
    let uprights = outline.map(|[x, y]| edge_at(&prism, p3(x, y, 10.0)));
    let r = 2.0;
    let prism = blend(&prism, &[round_ask(uprights.to_vec(), r)]).unwrap();
    assert_eq!(faces(&prism), 10);
    let before = vol(&prism);
    let d = 4.5;
    let top = edges_where(&prism, |m| (m.z - 20.0).abs() < 1e-9);
    assert_eq!(top.len(), 8);
    let got = blend(&prism, &[chamfer_ask(top, d)]).unwrap_or_else(|e| panic!("{e:?}"));
    clean_but_tangent_seams(&got, "trapezoid");
    assert_eq!(faces(&got), 18);
    let thetas = [0.5 * PI, 2.0 * PI / 3.0, PI / 3.0, 0.5 * PI];
    let perimeter = 40.0 + (40.0 - dx) + (40.0 + dx) + 40.0 / fmath::cos(PI / 6.0);
    let tangents: f64 = thetas
        .iter()
        .map(|&th| 2.0 * r * fmath::tan(0.5 * th))
        .sum();
    let want = taken_past(d, r, perimeter - tangents, &thetas);
    let removed = before - vol(&got);
    assert!((removed - want).abs() <= 1e-9 * want, "{removed} vs {want}");
}

/// The pin's `closed_pocket_floor_chamfered_past_its_corner_rounds` (#12127, concave): the
/// #15487 pocket (corners rounded 5), its floor loop chamfered 8. The chamfer adds material in
/// the pocket, [`taken_past`] (the same plan regions and depths, filled), and 8 faces (4 flank
/// planes, 4 corner cones). (The pin's blend-definition count is its record's, not scx's.)
#[test]
fn closed_pocket_floor_chamfered_past_its_corner_rounds() {
    let plate = block([0.0, 0.0, 0.0], [100.0, 60.0, 20.0]);
    let b = cut(&plate, &block([20.0, 10.0, 10.0], [80.0, 50.0, 25.0]));
    let r = 5.0;
    let uprights = [
        p3(20.0, 10.0, 15.0),
        p3(80.0, 10.0, 15.0),
        p3(80.0, 50.0, 15.0),
        p3(20.0, 50.0, 15.0),
    ]
    .map(|q| edge_at(&b, q));
    let b = blend(&b, &[round_ask(uprights.to_vec(), r)]).unwrap();
    let (before, faces_before) = (vol(&b), faces(&b));
    let d = 8.0;
    // the floor loop: four lines and the four rounds' arcs, each picked at its middle
    let c = r - r * core::f64::consts::FRAC_1_SQRT_2;
    let floor = edges_at(
        &b,
        &[
            p3(50.0, 10.0, 10.0),
            p3(80.0, 30.0, 10.0),
            p3(50.0, 50.0, 10.0),
            p3(20.0, 30.0, 10.0),
            p3(20.0 + c, 10.0 + c, 10.0),
            p3(80.0 - c, 10.0 + c, 10.0),
            p3(80.0 - c, 50.0 - c, 10.0),
            p3(20.0 + c, 50.0 - c, 10.0),
        ],
    );
    let got = blend(&b, &[chamfer_ask(floor, d)]).unwrap_or_else(|e| panic!("{e:?}"));
    full_clean(&got, "pocket");
    assert_eq!(faces(&got), faces_before + 8);
    let straight = 2.0 * (60.0 - 2.0 * r) + 2.0 * (40.0 - 2.0 * r);
    let want = taken_past(d, r, straight, &[0.5 * PI; 4]);
    let added = vol(&got) - before;
    assert!((added - want).abs() <= 1e-9 * want, "{added} vs {want}");
}
