// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_seam_tests.rs`: a seam's marks along a path of lines and arcs, its nugget
//! between the sheets, and its marks on a tilted and on a rolled sheet.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::{Brep, EntityKind};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_offset::Thicken;
use scx_planar::{Region, Segment, Sense};

use super::spot::met;
use super::{along, apart, over_disc};
use crate::sc_b12::{
    block, common, copy_faces, cut, frame, mm, near, p2, p3, reach_box, sound, thick, vol, with_cx,
};

/// The seam's width, its zones' radii about the path and its marks' height.
const W: f64 = 5.0;
const R: [f64; 3] = [0.275 * W, 0.5 * W, 0.525 * W];
const H: f64 = 0.006 * W;

/// One piece of a path in a frame's x, y plane.
#[derive(Clone, Copy)]
enum Piece {
    Line([f64; 2], [f64; 2]),
    /// About `c` from `a` counter-clockwise to `b`.
    Arc {
        c: [f64; 2],
        a: [f64; 2],
        b: [f64; 2],
    },
}
use Piece::{Arc, Line};

/// Lines of 10 along x, then a quarter of radius 10 to the left or to the right (given from its
/// far end, so it runs counter-clockwise).
const LEFT: [Piece; 2] = [
    Line([0.0, 0.0], [10.0, 0.0]),
    Arc {
        c: [10.0, 10.0],
        a: [10.0, 0.0],
        b: [20.0, 10.0],
    },
];
const RIGHT: [Piece; 2] = [
    Line([0.0, 0.0], [10.0, 0.0]),
    Arc {
        c: [10.0, -10.0],
        a: [20.0, -10.0],
        b: [10.0, 0.0],
    },
];
const CORNER: [Piece; 2] = [
    Line([0.0, 0.0], [10.0, 0.0]),
    Line([10.0, 0.0], [10.0, 10.0]),
];

/// The unit from `a` to `b`.
fn unit(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let d = [b[0] - a[0], b[1] - a[1]];
    d.map(|v| v / fmath::hypot(d[0], d[1]))
}

/// The point `s` along `u` from `a`.
fn off(a: [f64; 2], u: [f64; 2], s: f64) -> [f64; 2] {
    [a[0] + s * u[0], a[1] + s * u[1]]
}

fn round(c: [f64; 2], a: [f64; 2], b: [f64; 2], sense: Sense) -> Segment {
    Segment::arc(p2(c[0], c[1]), p2(a[0], a[1]), p2(b[0], b[1]), sense)
}

fn straight(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

/// The outline of the region within `r` of `piece`, round at both ends.
fn outline(piece: Piece, r: f64) -> Vec<Segment> {
    // the way to the piece's right at each end
    let (a, b, ra, rb) = match piece {
        Line(a, b) => {
            let t = unit(a, b);
            (a, b, [t[1], -t[0]], [t[1], -t[0]])
        }
        Arc { c, a, b } => (a, b, unit(c, a), unit(c, b)),
    };
    let side = |s: f64, from: [f64; 2], to: [f64; 2]| match piece {
        Line(..) => straight(from, to),
        Arc { c, .. } if s > 0.0 => round(c, from, to, Sense::Forward),
        Arc { c, .. } => round(c, from, to, Sense::Reversed),
    };
    let [a_out, b_out] = [off(a, ra, r), off(b, rb, r)];
    let [a_in, b_in] = [off(a, ra, -r), off(b, rb, -r)];
    vec![
        side(1.0, a_out, b_out),
        round(b, b_out, b_in, Sense::Forward),
        side(-1.0, b_in, a_in),
        round(a, a_in, a_out, Sense::Forward),
    ]
}

fn united(bodies: &[Brep]) -> Brep {
    let (first, rest) = bodies.split_first().unwrap();
    if rest.is_empty() {
        return first.clone();
    }
    let rest: Vec<&Brep> = rest.iter().collect();
    with_cx(|cx| boolean_all(first, &rest, BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("union: {e:?}"))
        .body
}

/// The region within `r` of `path`, in `f`'s plane, from `z0` to `z1` along its z axis.
fn band(f: &Frame, path: &[Piece], r: f64, [z0, z1]: [f64; 2]) -> Brep {
    let bodies: Vec<Brep> = path
        .iter()
        .map(|&piece| {
            with_cx(|cx| {
                let region =
                    Region::new(outline(piece, r), Vec::new(), cx.doc.resolution()).unwrap();
                extrude(&region, f, Span::new(mm(z0), mm(z1)), cx)
                    .unwrap()
                    .body
            })
        })
        .collect();
    united(&bodies)
}

/// The region within `r` of a smooth path of length `l`: a strip with a half disc at each end.
fn smooth(r: f64, l: f64) -> f64 {
    2.0 * r * l + PI * r * r
}

/// `a_band_along_a_line_has_round_ends_on_both_faces`,
/// `a_line_and_an_arc_either_way_make_one_smooth_band`,
/// `a_sharp_corner_builds_rounded_with_a_notice`,
/// `a_tilted_seam_builds_and_passes_the_check` and `overlapping_spots_are_their_union`: the
/// marks along each path, on the face 1 up and on the one 1.5 down, are the region within each
/// radius of the path, less the zone inside it, as high as the marks.
#[test]
fn seam_marks_are_the_region_about_their_path() {
    let world = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let s = 20f64.sqrt();
    let tilted = frame(
        [10.0, -3.0, 7.0],
        [1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0],
        [4.0 / s, -2.0 / s, 0.0],
    );
    let bend = 10.0 + 10.0 * FRAC_PI_2;
    let line = [Line([0.0, 0.0], [20.0, 0.0])];
    let short = [Line([0.0, 0.0], [s, 0.0])];
    let corner = |r: f64| 2.0 * smooth(r, 10.0) - r * r - 0.75 * PI * r * r;
    let cases: [(&str, &Frame, &[Piece], Area<'_>); 5] = [
        ("line", &world, &line, &|r| smooth(r, 20.0)),
        ("left", &world, &LEFT, &|r| smooth(r, bend)),
        ("right", &world, &RIGHT, &|r| smooth(r, bend)),
        ("corner", &world, &CORNER, &corner),
        ("tilted", &tilted, &short, &|r| smooth(r, s)),
    ];
    for (what, f, path, area) in cases {
        for span in [[1.0, 1.0 + H], [-1.5 - H, -1.5]] {
            let solids = R.map(|r| band(f, path, r, span));
            let mut inner = 0.0;
            for (k, r) in R.into_iter().enumerate() {
                let case = format!("{what} at {span:?}, zone to {r}");
                let zone = if k == 0 {
                    solids[0].clone()
                } else {
                    cut(&solids[k], &solids[k - 1])
                };
                sound(&case, &zone);
                near(&case, vol(&zone), (area(r) - inner) * H, 1e-9);
                inner = area(r);
            }
        }
    }
    // two spots 2 apart: each zone the union of two discs less the zone inside it
    let discs = |r: f64| {
        let disc = |x: f64| crate::sc_b12::cylinder([x, 0.0, 1.0], [0.0, 0.0, 1.0], r, H);
        united(&[disc(0.0), disc(2.0)])
    };
    // `spots_apart_are_a_disc_each`
    let two = R.map(|r| {
        let disc = |x: f64| crate::sc_b12::cylinder([x, 0.0, 1.0], [0.0, 0.0, 1.0], r, H);
        united(&[disc(0.0), disc(10.0)])
    });
    for (k, solid) in two.iter().enumerate() {
        let (zone, inner) = if k == 0 {
            (solid.clone(), 0.0)
        } else {
            (cut(solid, &two[k - 1]), R[k - 1])
        };
        let case = format!("spots apart, zone {k}");
        sound(&case, &zone);
        let want = 2.0 * PI * (R[k] * R[k] - inner * inner) * H;
        near(&case, vol(&zone), want, 1e-9);
    }
    let area = |r: f64| {
        let lens = 2.0 * r * r * fmath::acos(1.0 / r) - (4.0 * r * r - 4.0).sqrt();
        2.0 * PI * r * r - lens
    };
    let solids = R.map(discs);
    sound("spots, core", &solids[0]);
    near("spots, core", vol(&solids[0]), area(R[0]) * H, 1e-9);
    for k in [1, 2] {
        let zone = cut(&solids[k], &solids[k - 1]);
        let case = format!("spots, zone {k}");
        sound(&case, &zone);
        near(&case, vol(&zone), (area(R[k]) - area(R[k - 1])) * H, 1e-9);
    }
}

/// The area within `r` of a path.
type Area<'a> = &'a dyn Fn(f64) -> f64;

/// A path's end: the place, the way out there, and the angle turned about it.
type End = ([f64; 2], [f64; 2], f64);

/// The lens across a path, half width `R[1]`, reaching `down` and `up` from the faying face:
/// its two arcs' radii and centres' heights.
struct Lens {
    down: f64,
    up: f64,
}

impl Lens {
    fn radius(h: f64) -> f64 {
        (R[1] * R[1] + h * h) / (2.0 * h)
    }

    /// The whole section about `(x, 0)`.
    fn section(&self, x: f64) -> Vec<Segment> {
        let (l, r) = ([x - R[1], 0.0], [x + R[1], 0.0]);
        vec![
            round([x, self.up - Self::radius(self.up)], r, l, Sense::Forward),
            round(
                [x, Self::radius(self.down) - self.down],
                l,
                r,
                Sense::Forward,
            ),
        ]
    }

    /// The half of the section at `x > 0` turned by `to` about the line through `at`
    /// up from the faying face, zero along `x`.
    fn turned(&self, at: [f64; 2], x: [f64; 2], to: f64) -> Brep {
        let rim = [R[1], 0.0];
        let half = vec![
            round(
                [0.0, Self::radius(self.down) - self.down],
                [0.0, -self.down],
                rim,
                Sense::Forward,
            ),
            round(
                [0.0, self.up - Self::radius(self.up)],
                rim,
                [0.0, self.up],
                Sense::Forward,
            ),
            straight([0.0, self.up], [0.0, -self.down]),
        ];
        about(at, x, half, [0.0, to])
    }

    /// The volume along `length`, and with `ends` times a full turn of half the section: a
    /// circular segment swept, and spherical caps.
    fn volume(&self, length: f64, ends: f64) -> f64 {
        [self.down, self.up]
            .iter()
            .map(|&h| {
                let r = Self::radius(h);
                let segment = r * r * fmath::acos((r - h) / r) - (r - h) * R[1];
                length * segment + ends * PI * h * h * (3.0 * r - h) / 3.0
            })
            .sum()
    }

    /// The lens along `path`, round at `ends` (the place, and the way to the side its half turn
    /// starts from) and, by the angle given, on the outer side of a corner.
    fn along(&self, path: &[Piece], ends: &[([f64; 2], [f64; 2], f64)]) -> Brep {
        let mut bodies: Vec<Brep> = path
            .iter()
            .map(|&piece| match piece {
                Line(a, b) => {
                    let t = unit(a, b);
                    let f = frame([a[0], a[1], 0.0], [t[0], t[1], 0.0], [-t[1], t[0], 0.0]);
                    let length = fmath::hypot(b[0] - a[0], b[1] - a[1]);
                    with_cx(|cx| {
                        let region =
                            Region::new(self.section(0.0), Vec::new(), cx.doc.resolution())
                                .unwrap();
                        extrude(&region, &f, Span::new(mm(0.0), mm(length)), cx)
                            .unwrap()
                            .body
                    })
                }
                Arc { c, a, .. } => about(c, unit(c, a), self.section(10.0), [0.0, FRAC_PI_2]),
            })
            .collect();
        bodies.extend(ends.iter().map(|&(at, x, to)| self.turned(at, x, to)));
        united(&bodies)
    }
}

/// `outline`, `(x, z)` in the upright plane through `at` along `x`, turned about the line up
/// through `at`.
fn about(at: [f64; 2], x: [f64; 2], outline: Vec<Segment>, [from, to]: [f64; 2]) -> Brep {
    let f = frame([at[0], at[1], 0.0], [x[1], -x[0], 0.0], [x[0], x[1], 0.0]);
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, &f, Turn::Partial { from, to }, cx)
            .unwrap()
            .body
    })
}

/// `a_nugget_along_a_line_is_a_lens_with_round_ends` and `a_nugget_follows_arcs_and_corners`: a
/// lens 5 wide, 0.75 down and 0.5 up, swept along the path with a half turn of its half at each
/// end, is the swept segment and one ball's cap on each side, whichever way the arc turns. At a
/// square corner its height is the lens's at the distance to the path, and the region within `r`
/// of that is `2 r 20 + (5 pi / 4 - 1) r^2`, so the caps count `5/4 - 1/pi` times.
#[test]
fn a_nugget_is_its_lens_swept_along_the_path() {
    let lens = Lens {
        down: 0.75,
        up: 0.5,
    };
    let bend = 10.0 + 10.0 * FRAC_PI_2;
    let start = ([0.0, 0.0], [0.0, 1.0], PI);
    let quarter = 1.25 - 1.0 / PI;
    let line = [Line([0.0, 0.0], [20.0, 0.0])];
    let cases: [(&str, &[Piece], Vec<End>, f64); 4] = [
        (
            "line",
            &line,
            vec![start, ([20.0, 0.0], [0.0, -1.0], PI)],
            lens.volume(20.0, 1.0),
        ),
        (
            "left",
            &LEFT,
            vec![start, ([20.0, 10.0], [1.0, 0.0], PI)],
            lens.volume(bend, 1.0),
        ),
        (
            "right",
            &RIGHT,
            vec![start, ([20.0, -10.0], [-1.0, 0.0], PI)],
            lens.volume(bend, 1.0),
        ),
        (
            "corner",
            &CORNER,
            vec![
                start,
                ([10.0, 0.0], [0.0, -1.0], FRAC_PI_2),
                ([10.0, 10.0], [1.0, 0.0], PI),
            ],
            lens.volume(20.0, quarter),
        ),
    ];
    for (what, path, ends, want) in cases {
        let nugget = lens.along(path, &ends);
        sound(what, &nugget);
        near(what, vol(&nugget), want, 1e-6);
        let (lo, hi) = reach_box(&nugget);
        assert!(
            (lo[2] + 0.75).abs() < 1e-6 && (hi[2] - 0.5).abs() < 1e-6,
            "{what}: {lo:?} {hi:?}"
        );
    }
}

/// Marks about a straight path: from `from` to `to` along it, the zones' radii, their height.
struct Strip<'a> {
    from: f64,
    to: f64,
    radii: &'a [f64],
    h: f64,
}

const SEAM: Strip<'_> = Strip {
    from: -10.0,
    to: 10.0,
    radii: &R,
    h: H,
};

/// The marks on the face of `sheet` at `p`, looking out along `out`, within each radius of the
/// path through `p` along `t`, seen along `u`.
fn marks(
    sheet: &Brep,
    p: [f64; 3],
    out: [f64; 3],
    t: [f64; 3],
    u: [f64; 3],
    strip: &Strip<'_>,
) -> Vec<Brep> {
    let f = frame(p, u, t);
    let path = [Line([strip.from, 0.0], [strip.to, 0.0])];
    let column = |r: f64, reach: f64| band(&f, &path, r, [-reach, reach]);
    let h = strip.h;
    let widest = R[2].max(strip.radii[strip.radii.len() - 1]) + h;
    let patch = common(&copy_faces(sheet, &[p]), &column(widest, 4.0));
    let how = Thicken::Toward {
        point: p3(along(p, out, h)),
        thickness: mm(h),
    };
    let slab = thick(&patch, how).unwrap_or_else(|e| panic!("marks: {e:?}"));
    let columns: Vec<Brep> = strip.radii.iter().map(|&r| column(r, 5.0)).collect();
    columns
        .iter()
        .enumerate()
        .map(|(k, c)| {
            let zone = common(&slab, c);
            if k == 0 {
                zone
            } else {
                cut(&zone, &columns[k - 1])
            }
        })
        .collect()
}

/// The outline `corners`, `(radius, z)`, turned one radian about z from the plane y = 0.
fn sector(corners: [[f64; 2]; 4]) -> Brep {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let outline = (0..4)
        .map(|k| straight(corners[k], corners[(k + 1) % 4]))
        .collect();
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let turn = Turn::Partial { from: 0.0, to: 1.0 };
        revolve(&region, &f, turn, cx).unwrap().body
    })
}

/// A rolled sheet, one radian round, z -15 to 15.
fn shell(ri: f64, ro: f64) -> Brep {
    sector([[ri, -15.0], [ro, -15.0], [ro, 15.0], [ri, 15.0]])
}

/// The two lapped rolled sheets' outer faces: the sheet, its radius, the way out of it.
fn lapped() -> [(Brep, f64, f64); 2] {
    [
        (shell(51.5, 52.5), 52.5, 1.0),
        (shell(50.0, 51.5), 50.0, -1.0),
    ]
}

/// The marks `h` out (`s` 1 outside, -1 inside) of a cylinder of radius `r` within `rho` of a
/// line `length` long along its axis: at `y` across they are `sqrt(b^2 - y^2) - sqrt(a^2 - y^2)`
/// thick along the line of sight, over the length and a half disc at each end.
fn on_tube(r: f64, s: f64, h: f64, length: f64, rho: f64) -> f64 {
    let (a, b) = if s > 0.0 { (r, r + h) } else { (r - h, r) };
    let strip = |b: f64| rho * (b * b - rho * rho).sqrt() + b * b * fmath::asin(rho / b);
    length * (strip(b) - strip(a))
        + over_disc(rho, |y| (b * b - y * y).sqrt() - (a * a - y * y).sqrt())
}

/// `a_seam_along_a_tube_s_axis_has_each_zone_its_closed_form`, a seam of 20 along the axis of two
/// lapped sheets, R 50 to 51.5 and 51.5 to 52.5; `a_seam_near_a_tube_s_end_is_refused_or_drawn_
/// without_its_edge_zone`, one whose band ends 0.05 short of the sheets' end, the marks cut from a
/// footprint the end cuts off; and `an_edge_zone_held_to_a_hair_past_the_band_on_curved_sheets_is_
/// left_out`, an oval 4 wide and 10 long whose band ends 1e-10 short of it.
#[test]
fn seam_marks_along_a_tube_are_shells_between_cylinders() {
    let u = [fmath::cos(0.5), fmath::sin(0.5), 0.0];
    let up = [0.0, 0.0, 1.0];
    let hair = 13.0 - 1e-10;
    let strips = [
        SEAM,
        Strip {
            to: 12.45,
            radii: &R[..2],
            ..SEAM
        },
        Strip {
            from: hair - 6.0,
            to: hair,
            radii: &[1.1, 2.0],
            h: 0.024,
        },
    ];
    for (sheet, r, s) in lapped() {
        let p = along([0.0; 3], u, r);
        for strip in &strips {
            let zones = marks(&sheet, p, u.map(|v| s * v), up, u, strip);
            let mut inner = 0.0;
            for (zone, &rho) in zones.iter().zip(strip.radii) {
                let case = format!("R {r}, path to {}, zone to {rho}", strip.to);
                sound(&case, zone);
                let want = on_tube(r, s, strip.h, strip.to - strip.from, rho);
                near(&case, vol(zone), want - inner, 1e-6);
                assert!(apart(zone, &sheet), "{case}: inside its sheet");
                inner = want;
            }
        }
    }
}

/// How far the line from `from` along `dir` runs to each face of `body`.
fn depths(body: &Brep, from: [f64; 3], dir: [f64; 3]) -> Vec<f64> {
    met(body, from, dir, EntityKind::Face, 0.0)
        .iter()
        .map(|h| h.depth)
        .collect()
}

fn all_near(case: &str, got: &[f64], want: &[f64]) {
    let same = got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-9);
    assert!(got.len() == want.len() && same, "{case}: {got:?} {want:?}");
}

/// `a_seam_whose_sheets_part_along_it_is_refused`: the outer sheet's inside is a cone that touches
/// the inner sheet at z = -10 and lifts 0.01 a mm, so along the seam's line it is 0.2 off at 10.
#[test]
fn a_cone_parts_from_a_tube_by_its_slope() {
    let inside = |z: f64| 51.5 + 0.01 * (z + 10.0);
    let upper = sector([
        [inside(-15.0), -15.0],
        [52.5, -15.0],
        [52.5, 15.0],
        [inside(15.0), 15.0],
    ]);
    sound("the outer sheet", &upper);
    let lower = shell(50.0, 51.5);
    let (c, s) = (fmath::cos(0.5), fmath::sin(0.5));
    for (z, gap) in [(-10.0, 0.0), (0.0, 0.1), (10.0, 0.2)] {
        let from = [60.0 * c, 60.0 * s, z];
        let case = format!("at z {z}");
        all_near(
            &case,
            &depths(&upper, from, [-c, -s, 0.0]),
            &[7.5, 8.5 - gap],
        );
        all_near(&case, &depths(&lower, from, [-c, -s, 0.0]), &[8.5, 10.0]);
    }
}

/// `a_path_passing_a_face_edge_is_refused_with_the_width_that_fits` and
/// `an_edge_zone_near_a_face_edge_is_drawn_only_as_far_as_the_room`: a notch in the upper sheet
/// 1.5 from the middle of the path, whose ends are 20 from any edge: the path's line passes the
/// notch's three edges on the faying face at 1.5, and no edge nearer.
#[test]
fn a_path_past_a_notch_has_the_room_to_it() {
    let plate = block([-20.0, -20.0, 1.5], [40.0, 40.0, 1.0]);
    let sheet = cut(&plate, &block([-2.0, 1.5, 1.0], [4.0, 30.0, 2.0]));
    sound("notched", &sheet);
    near("notched", vol(&sheet), 1600.0 - 4.0 * 18.5, 1e-12);
    let from = [-15.0, 0.0, 1.5];
    let room: Vec<f64> = met(&sheet, from, [1.0, 0.0, 0.0], EntityKind::Edge, 2.0)
        .iter()
        .filter(|h| h.depth < 30.0)
        .map(|h| h.distance)
        .collect();
    // the notch's edge along the path, and the two up from its ends; the top's is farther up
    let near_ones = room.iter().filter(|d| (*d - 1.5).abs() < 1e-9).count();
    assert!(
        near_ones >= 3 && room.iter().all(|d| *d > 1.5 - 1e-9),
        "{room:?}"
    );
}

/// `a_seam_on_a_tilted_sheet_names_the_gap_the_overlap_and_the_tilt`: on a sheet tilted 5 degrees
/// across or along the path, seen straight down, each zone is the flat one over cos 5, outside
/// the sheet and on its top. `a_seam_arc_reads_the_gap_at_its_middle`: its lower face is
/// `10 tan 5` below the lower sheet's top at x = 10, as much above it at -10, and on it at 0.
#[test]
fn seam_marks_on_a_tilted_sheet_are_the_flat_ones_over_its_cosine() {
    let (c, s) = (fmath::cos(PI / 36.0), fmath::sin(PI / 36.0));
    let down = [0.0, 0.0, 1.0];
    for (what, n, x) in [
        ("across", [s, 0.0, c], [c, 0.0, -s]),
        ("along", [0.0, -s, c], [1.0, 0.0, 0.0]),
    ] {
        let y = [
            n[1] * x[2] - n[2] * x[1],
            n[2] * x[0] - n[0] * x[2],
            n[0] * x[1] - n[1] * x[0],
        ];
        let corner = along(along([0.0, 0.0, 1.5], x, -20.0), y, -20.0);
        let size = [40.0, 40.0, 1.0].map(mm);
        let sheet = with_cx(|cx| {
            scx_make::block(&frame(corner, n, x), size, cx)
                .unwrap()
                .body
        });
        for x in [-10.0, 0.0, 10.0] {
            // the same places along x where the tilt is across it
            let at = if what == "across" {
                [x, 0.0, -10.0]
            } else {
                [0.0, -x, -10.0]
            };
            let low = 11.5 - x * s / c;
            let case = format!("{what} at {x}");
            all_near(&case, &depths(&sheet, at, down), &[low, low + 1.0 / c]);
        }
        // where the line straight up from the middle of the path leaves the sheet
        let p = [0.0, 0.0, 1.5 + 1.0 / c];
        let mut inner = 0.0;
        for (zone, rho) in marks(&sheet, p, n, [1.0, 0.0, 0.0], down, &SEAM)
            .iter()
            .zip(R)
        {
            let case = format!("{what}, zone to {rho}");
            sound(&case, zone);
            let area = smooth(rho, 20.0);
            near(&case, vol(zone), (area - inner) * H / c, 1e-9);
            assert!(apart(zone, &sheet), "{case}: inside its sheet");
            inner = area;
        }
    }
}
