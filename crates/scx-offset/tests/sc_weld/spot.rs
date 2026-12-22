// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_spot_tests.rs` on flat sheets: the marks, balls and pins of its six looks,
//! turned about the spot's line, and the sheets a spot's line crosses.

use core::f64::consts::PI;

use scx_bodyq::{RayPicked, pick};
use scx_brep::{Brep, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Vec3;

use super::{along, arc, cap, column, dish_zone, line, turn};
use crate::sc_b12::{common, frame, mm, near, p3, reach_box, sound, sphere, vol, with_cx};

/// The spot diameter most tests use, and its marks' radii and height.
const D: f64 = 5.0;
const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// Upper sheet, lower sheet, spot diameter: the usual spot, equal sheets, a large spot, one
/// under 0.6 of its sheet, a tiny one, and two on thick plate.
const SIZES: [[f64; 3]; 7] = [
    [1.0, 1.5, D],
    [2.0, 2.0, 7.0],
    [1.0, 1.5, 40.0],
    [3.0, 3.0, 1.0],
    [1.0, 1.0, 0.05],
    [8.0, 8.0, 14.142_135_623_730_951],
    [1.0, 8.0, 14.142_135_623_730_951],
];

/// On the z axis, and at a spot whose normal lies along no axis.
const PLACES: [([f64; 3], [f64; 3]); 2] = [
    ([0.0; 3], UP),
    ([10.0, -3.0, 7.0], [1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0]),
];

/// The radii of the marks' three zones for a spot of `d`: the core's, the band's, the edge's.
fn radii(d: f64) -> [f64; 4] {
    [0.0, 0.275 * d, 0.5 * d, 0.525 * d]
}

/// `the_marks_lie_on_both_outer_faces_as_core_band_and_edge`,
/// `every_style_has_its_closed_form_volume`, `every_body_of_every_style_passes_the_check` and
/// `the_dish_is_thick_at_the_rim_and_thin_in_the_middle`, the marks: each zone is a ring on
/// the face, 0.006 d high, or under a sphere that stands 0.04 d off it at the rim and 0.004 d
/// in the middle.
#[test]
fn flat_and_dished_marks_are_their_rings_and_caps() {
    for (at, u) in PLACES {
        for [t_u, t_l, d] in SIZES {
            let r = radii(d);
            for (face, s) in [(t_u, 1.0), (-t_l, -1.0)] {
                for k in 0..3 {
                    let (a, b) = (r[k], r[k + 1]);
                    let case = format!("{d} at {at:?}, face {face}, zone {k}");
                    let z = face + s * 0.006 * d;
                    let ring = turn(
                        at,
                        u,
                        vec![
                            line([a, face], [b, face]),
                            line([b, face], [b, z]),
                            line([b, z], [a, z]),
                            line([a, z], [a, face]),
                        ],
                    );
                    sound(&case, &ring);
                    near(&case, vol(&ring), PI * (b * b - a * a) * 0.006 * d, 1e-9);

                    let dish = [r[3], 0.04 * d, 0.004 * d];
                    let c = dish[1] - dish[2];
                    let radius = (r[3] * r[3] + c * c) / (2.0 * c);
                    let centre = face + s * (dish[2] + radius);
                    let top = |rho: f64| centre - s * (radius * radius - rho * rho).sqrt();
                    let ring = turn(
                        at,
                        u,
                        vec![
                            line([a, face], [b, face]),
                            line([b, face], [b, top(b)]),
                            arc(centre, [b, top(b)], [a, top(a)], s > 0.0),
                            line([a, top(a)], [a, face]),
                        ],
                    );
                    sound(&case, &ring);
                    near(&case, vol(&ring), dish_zone(a, b, dish), 1e-9);
                }
            }
        }
    }
}

/// `each_pin_end_is_dished_from_its_own_sheet_at_most_a_half_sphere` and the pins of
/// `every_style_has_its_closed_form_volume`: a pin from face to face, each end dished 0.3 of its
/// sheet, or a half sphere where that is deeper than the pin's radius.
#[test]
fn a_pin_with_dished_ends_is_its_cylinder_less_two_caps() {
    for (at, u) in PLACES {
        for [t_u, t_l, d] in SIZES.into_iter().chain([[1.0, 3.0, D]]) {
            let r = d / 2.0;
            let [c_u, c_l] = [t_u, t_l].map(|t: f64| (0.3 * t).min(r));
            let sphere_of = |c: f64| (r * r + c * c) / (2.0 * c);
            let case = format!("{d} on {t_u}/{t_l} at {at:?}");
            let pin = turn(
                at,
                u,
                vec![
                    line([r, -t_l], [r, t_u]),
                    arc(t_u - c_u + sphere_of(c_u), [r, t_u], [0.0, t_u - c_u], true),
                    line([0.0, t_u - c_u], [0.0, c_l - t_l]),
                    arc(
                        c_l - t_l - sphere_of(c_l),
                        [0.0, c_l - t_l],
                        [r, -t_l],
                        true,
                    ),
                ],
            );
            sound(&case, &pin);
            let want = PI * r * r * (t_u + t_l) - cap(r, c_u) - cap(r, c_l);
            near(&case, vol(&pin), want, 1e-9);
            if at == [0.0; 3] {
                let (lo, hi) = reach_box(&pin);
                assert!(
                    (lo[2] + t_l).abs() < 1e-9 && (hi[2] - t_u).abs() < 1e-9,
                    "{case}: {lo:?} {hi:?}"
                );
            }
        }
    }
}

/// `a_ball_that_does_not_reach_a_face_gets_marks_there_and_one_that_does_is_cut_flush` and the
/// ball across a gap in `sheets_apart_build_as_found_...`: a ball on the faying face kept
/// between the sheets' outer faces is the ball less a cap past each face it reaches, and runs
/// from `-min(r, t_l)` to `min(r, t_u)`. The last case is a small ball in the middle of a gap of
/// 0.5, which only the upper face cuts.
#[test]
fn a_ball_held_between_two_faces_is_cut_flush_where_it_reaches_them() {
    let sizes = SIZES.map(|[t_u, t_l, d]| [t_u, t_l, d / 2.0]);
    for (at, u) in PLACES {
        for [t_u, t_l, r] in sizes.into_iter().chain([[1.25, 1.75, 1.5]]) {
            let case = format!("r {r} in {t_u}/{t_l} at {at:?}");
            let whole = sphere(at, r);
            let ball = if r > t_u || r > t_l {
                common(&whole, &column(at, u, 2.0 * r, [-t_l, t_u]))
            } else {
                whole
            };
            sound(&case, &ball);
            let past = |t: f64| {
                let h = (r - t).max(0.0);
                PI * h * h * (3.0 * r - h) / 3.0
            };
            let want = 4.0 / 3.0 * PI * r * r * r - past(t_u) - past(t_l);
            near(&case, vol(&ball), want, 1e-9);
            if at == [0.0; 3] {
                let (lo, hi) = reach_box(&ball);
                assert!(
                    (hi[2] - r.min(t_u)).abs() < 1e-9 && (lo[2] + r.min(t_l)).abs() < 1e-9,
                    "{case}: {lo:?} {hi:?}"
                );
            }
        }
    }
}

/// What the ray from `from` along `dir` meets of `body` within `aperture`, nearest first.
pub fn met(
    body: &Brep,
    from: [f64; 3],
    dir: [f64; 3],
    want: EntityKind,
    aperture: f64,
) -> Vec<RayPicked> {
    pick(
        body,
        p3(from),
        Vec3::new(dir[0], dir[1], dir[2]),
        want,
        mm(aperture),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// `a_sheet_crossed_twice_is_refused`: a sheet of two lumps, one 1.5 over the other, is met by the
/// spot's line at each lump's two faces.
#[test]
fn a_sheet_of_two_lumps_is_met_at_all_four_faces() {
    let slab = |z: f64| crate::sc_b12::block([-20.0, -20.0, z], [40.0, 40.0, 1.0]);
    let both = crate::sc_b12::union(&slab(1.5), &slab(4.0));
    sound("two lumps", &both);
    near("two lumps", vol(&both), 3200.0, 1e-12);
    let hits = met(&both, [0.0, 0.0, -1.0], UP, EntityKind::Face, 0.0);
    let depths: Vec<f64> = hits.iter().map(|h| h.depth).collect();
    assert_eq!(depths.len(), 4, "{depths:?}");
    for (got, want) in depths.iter().zip([2.5, 3.5, 5.0, 6.0]) {
        assert!((got - want).abs() < 1e-9, "{depths:?}");
    }
}

/// `a_tilted_face_s_room_is_measured_from_the_line`: a sheet turned 60 degrees about the y axis
/// at the spot, its lower face's edge 3 from the spot along the face, so 3 cos 60 = 1.5 from
/// the vertical line through it; the line crosses the sheet's 0.2 along 0.2 / cos 60 = 0.4.
#[test]
fn a_tilted_sheet_s_edge_is_measured_from_the_line() {
    let (c, s) = (fmath::cos(PI / 3.0), fmath::sin(PI / 3.0));
    let corner = along([0.0, -10.0, 1.5], [c, 0.0, -s], -10.0);
    let seat = frame(corner, [s, 0.0, c], [c, 0.0, -s]);
    let size = [13.0, 20.0, 0.2].map(mm);
    let steep = with_cx(|cx| scx_make::block(&seat, size, cx).unwrap().body);
    let from = [0.0, 0.0, -20.0];
    let faces = met(&steep, from, UP, EntityKind::Face, 0.0);
    let depths: Vec<f64> = faces.iter().map(|h| h.depth).collect();
    assert_eq!(depths.len(), 2, "{faces:?}");
    assert!((depths[0] - 21.5).abs() < 1e-9 && (depths[1] - 21.9).abs() < 1e-9);
    // the upper face's edge lies 0.2 sin 60 farther out, so the nearest edge is the lower's
    let room = met(&steep, from, UP, EntityKind::Edge, 20.0)
        .iter()
        .map(|h| h.distance)
        .fold(f64::INFINITY, f64::min);
    assert!((room - 1.5).abs() < 1e-9, "{room}");
    // a hair past the sheet's own corner nothing of it is met
    let beside = along(from, [1.0, 0.0, 0.0], 3.0 * c + 0.2);
    assert!(met(&steep, beside, UP, EntityKind::Face, 0.0).is_empty());
}
