// Written for solidcorex. Apache-2.0.
//! SolidCraft's groove, flare and sketch-path welds and their passes (#35311, rows PF6258 and
//! PF6460), restated as geometry: the channel between two walls filled by
//! `scx_planar::fill`, extruded, turned or swept along the joint, joined to the parts and cut
//! into passes. Each body is held to its closed form (a polygon's area and centroid, circular
//! segments, Pappus) and to the full check. The names follow SolidCraft's tests; reading the
//! walls off picked faces is SolidCraft's own and is not here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, Span, Turn, extrude, revolve, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::fill::{Channel, Contour, FillOptions, fill};
use scx_planar::{Region, Seg2, Segment};

pub(crate) type P = (f64, f64);

/// A corner joint: its name, its two parts, the left and the right wall, the way out, the area.
type Corner<'a> = (&'a str, &'a [P], &'a [P], [P; 2], [P; 2], P, f64);

/// The joint's length.
pub(crate) const LONG: f64 = 120.0;

pub(crate) fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

pub(crate) fn pt(p: P) -> Point2 {
    Point2::new(p.0, p.1)
}

pub(crate) fn tan(degrees: f64) -> f64 {
    scx_num::fmath::tan(degrees.to_radians())
}

pub(crate) fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

pub(crate) fn volume(b: &Brep) -> f64 {
    measure(b).volume
}

pub(crate) fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// `b` is one sound solid of volume `want`.
pub(crate) fn solid(b: &Brep, want: f64, what: &str) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
    // the outside has a shell of its own over the same faces, so ask the solid regions
    let shells: Vec<usize> = b
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect();
    assert_eq!(shells, [1], "{what}: one lump, no void");
    near(volume(b), want, what);
}

/// The body's box is `lo` to `hi`, to 1e-6.
fn boxed(b: &Brep, lo: [f64; 3], hi: [f64; 3], what: &str) {
    let e = run(|cx| scx_bodyq::tight_body_boxes(b, cx)).unwrap().inner;
    let (l, h) = (e.min(), e.max());
    let got = [l.x, l.y, l.z, h.x, h.y, h.z];
    let want = [lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]];
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-6, "{what}: {got:?}, want {want:?}");
    }
}

pub(crate) fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx)).unwrap().body
}

pub(crate) fn united(bodies: &[&Brep]) -> Brep {
    let mut all = bodies[0].clone();
    for b in &bodies[1..] {
        all = joined(&all, b, BooleanOp::Union);
    }
    all
}

/// The area and centroid of a polygon, counter-clockwise or not.
pub(crate) fn moments(poly: &[P]) -> (f64, P) {
    let (mut a, mut x, mut y) = (0.0, 0.0, 0.0);
    for i in 0..poly.len() {
        let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
        let c = p.0 * q.1 - q.0 * p.1;
        a += c / 2.0;
        x += c * (p.0 + q.0) / 6.0;
        y += c * (p.1 + q.1) / 6.0;
    }
    (a.abs(), (x / a, y / a))
}

/// The area of the circular segment of chord `c` and height `h`.
pub(crate) fn segment(c: f64, h: f64) -> f64 {
    let r = (c * c / 4.0 + h * h) / (2.0 * h);
    r * r * scx_num::fmath::acos((r - h) / r) - (r - h) * (c / 2.0)
}

pub(crate) fn polygon(poly: &[P]) -> Region {
    let n = poly.len();
    let sides = (0..n)
        .map(|i| Segment::line(pt(poly[i]), pt(poly[(i + 1) % n])))
        .collect();
    Region::new(sides, vec![], Document::default().resolution()).unwrap()
}

/// `region` of the xy plane swept straight over z `from` to `to`.
pub(crate) fn straight(region: &Region, from: f64, to: f64) -> Brep {
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    run(|cx| extrude(region, &Frame::WORLD, span, cx))
        .unwrap()
        .body
}

pub(crate) fn plate(poly: &[P]) -> Brep {
    straight(&polygon(poly), 0.0, LONG)
}

/// `region`, its x the radius and its y along the axis, turned all round the world's y axis.
pub(crate) fn turned(region: &Region) -> Brep {
    run(|cx| revolve(region, &Frame::WORLD, Turn::Full, cx))
        .unwrap()
        .body
}

/// The volume of `poly` (radius, along the axis) turned all round, by Pappus.
pub(crate) fn pappus(poly: &[P]) -> f64 {
    let (a, c) = moments(poly);
    2.0 * PI * c.0 * a
}

pub(crate) fn wall(points: &[P]) -> Vec<Seg2> {
    points
        .windows(2)
        .map(|w| Seg2::Line {
            a: pt(w[0]),
            b: pt(w[1]),
        })
        .collect()
}

fn arc(centre: P, radius: f64, start: f64, sweep: f64) -> Seg2 {
    Seg2::Arc {
        centre: pt(centre),
        radius,
        start,
        sweep,
    }
}

pub(crate) fn filled(
    left: Vec<Seg2>,
    right: Vec<Seg2>,
    out: P,
    face: Contour,
    depth: Option<f64>,
) -> Region {
    let channel = Channel {
        left,
        right,
        depth_normal: Some(Vec2::new(out.0, out.1)),
    };
    let options = FillOptions {
        face,
        second_face: None,
        depth,
        run_out: None,
    };
    fill(&channel, &options, Document::default().resolution())
        .unwrap()
        .region
}

/// The channel between two walls of lines opening up +y, filled flush.
pub(crate) fn flush(left: &[P], right: &[P]) -> Region {
    filled(wall(left), wall(right), (0.0, 1.0), Contour::Flat, None)
}

// ---- the section, along a straight joint ----------------------------------------------

/// `the_section_s_area_is_the_groove_s`, `a_v_groove_s_fill_is_g_h_plus_h_squared_tan_beta` and
/// `a_butt_weld_between_two_plates_builds_from_its_record`: a V of 30 degrees a side fills
/// `g T + T^2 tan 30`, `g + 2 T tan 30` wide at the top, and joins its two plates into one body.
#[test]
fn a_v_groove_s_fill_is_g_h_plus_h_squared_tan_beta() {
    for (t, g) in [(6.0, 2.0), (8.0, 1.0), (8.0, 3.9), (10.0, 0.5)] {
        let (r, top) = (g / 2.0, g / 2.0 + t * tan(30.0));
        let section = flush(&[(-top, 0.0), (-r, -t)], &[(top, 0.0), (r, -t)]);
        let area = g * t + t * t * tan(30.0);
        near(section.area(), area, "the section");
        let weld = straight(&section, 0.0, LONG);
        solid(&weld, area * LONG, "the weld");
        boxed(&weld, [-top, -t, 0.0], [top, 0.0, LONG], "the weld");
        let left = [(-40.0, 0.0), (-40.0, -t), (-r, -t), (-top, 0.0)];
        let right = [(top, 0.0), (r, -t), (40.0, -t), (40.0, 0.0)];
        let all = united(&[&plate(&left), &weld, &plate(&right)]);
        solid(&all, 80.0 * t * LONG, "the welded plates");
        assert_eq!(all.faces().len(), 6, "the welded plates are one block");
    }
}

/// `a_groove_prepared_as_iso_9692_1_fills_its_plates`: the V, bevel, X and K of ISO 9692-1 at the
/// middle of the table's ranges, and each mirrored.
#[test]
fn a_groove_prepared_as_iso_9692_1_fills_its_plates() {
    // half gap, root face, depth, the left and the right wall's angle from the depth
    let grooves = [
        ("v", 1.0, 1.0, 6.0, 25.0, 25.0, 12.0 + 25.0 * tan(25.0)),
        (
            "bevel",
            1.5,
            1.5,
            6.0,
            0.0,
            47.5,
            18.0 + 4.5 * 4.5 * tan(47.5) / 2.0,
        ),
        (
            "half x",
            1.0,
            0.5,
            10.0,
            25.0,
            25.0,
            20.0 + 9.5 * 9.5 * tan(25.0),
        ),
        (
            "half k",
            1.25,
            0.5,
            10.0,
            0.0,
            47.5,
            25.0 + 9.5 * 9.5 * tan(47.5) / 2.0,
        ),
        (
            "60 degrees, no gap",
            0.0,
            1.0,
            6.0,
            30.0,
            30.0,
            25.0 * tan(30.0),
        ),
    ];
    for (name, g, c, t, left, right, area) in grooves {
        for (l, r) in [(left, right), (right, left)] {
            let side = |s: f64, angle: f64| {
                let toe = s * (g + (t - c) * tan(angle));
                if angle == 0.0 {
                    vec![(toe, 0.0), (s * g, -t)]
                } else if g == 0.0 {
                    vec![(toe, 0.0), (0.0, c - t)]
                } else {
                    vec![(toe, 0.0), (s * g, c - t), (s * g, -t)]
                }
            };
            let section = flush(&side(-1.0, l), &side(1.0, r));
            near(section.area(), area, name);
            solid(&straight(&section, 0.0, LONG), area * LONG, name);
        }
    }
}

/// `every_groove_shape_is_read_and_built_as_one_bead` and
/// `a_single_j_on_a_t_fills_the_j_from_its_round_picked`: a U and a J, round at the root and
/// leaning 20 degrees above it. Half of one is the root opening, a quarter disc short of the
/// lean's `r^2 (90 deg - b) / 2 - r^2 sin b cos b / 2`, and the lean's trapezoid.
#[test]
fn a_u_and_a_j_groove_fill_their_round_and_their_lean() {
    let (t, c, r, g) = (20.0, 3.0, 8.0, 1.0);
    let b = 20f64.to_radians();
    let (sin, cos) = (scx_num::fmath::sin(b), scx_num::fmath::cos(b));
    // the round's middle; the lean leaves it at the angle -b
    let y = c + r - t;
    let rise = -(y - r * sin);
    let half = r * r * (FRAC_PI_2 - b) / 2.0 - r * r * sin * cos / 2.0
        + rise * (2.0 * r * cos + rise * tan(20.0)) / 2.0;
    let side = |s: f64| {
        let toe = (s * (g + r * cos + rise * tan(20.0)), 0.0);
        let tangent = (s * (g + r * cos), y - r * sin);
        let mut w = wall(&[toe, tangent]);
        w.push(if s > 0.0 {
            arc((g, y), r, -b, b - FRAC_PI_2)
        } else {
            arc((-g, y), r, PI + b, FRAC_PI_2 - b)
        });
        w.extend(wall(&[(s * g, c - t), (s * g, -t)]));
        w
    };
    let square = |s: f64| wall(&[(s * g, 0.0), (s * g, -t)]);
    let up = (0.0, 1.0);
    for (name, left, right, area) in [
        ("a U", side(-1.0), side(1.0), 2.0 * g * t + 2.0 * half),
        (
            "a J on the right",
            square(-1.0),
            side(1.0),
            2.0 * g * t + half,
        ),
        (
            "a J on the left",
            side(-1.0),
            square(1.0),
            2.0 * g * t + half,
        ),
    ] {
        let section = filled(left, right, up, Contour::Flat, None);
        near(section.area(), area, name);
        solid(&straight(&section, 0.0, LONG), area * LONG, name);
    }
}

/// `a_round_groove_is_filled_flat_along_its_arc_walls`: the 2 by 8 gap and two quarter discs of
/// radius 8, between plates whose edges are hollowed to them.
#[test]
fn a_round_groove_is_filled_flat_along_its_arc_walls() {
    let left = vec![arc((-1.0, 0.0), 8.0, PI, FRAC_PI_2)];
    let right = vec![arc((1.0, 0.0), 8.0, 0.0, -FRAC_PI_2)];
    let section = filled(left, right, (0.0, 1.0), Contour::Flat, None);
    let weld = straight(&section, 0.0, LONG);
    solid(&weld, (16.0 + 32.0 * PI) * LONG, "the round groove");
    boxed(
        &weld,
        [-9.0, -8.0, 0.0],
        [9.0, 0.0, LONG],
        "the round groove",
    );
}

/// `plates_not_level_are_filled_toe_to_toe_with_a_notice_past_iso_5817_level_b`: a Y groove whose
/// right plate stands lower or higher is filled from toe to toe, down to the lower underside;
/// a depth of 4 runs from the lower toe.
#[test]
fn plates_not_level_are_filled_toe_to_toe() {
    let top = 0.5 + 7.0 * tan(30.0);
    for drop in [0.6, 2.0, -2.0] {
        let left = [(-top, 0.0), (-0.5, -7.0), (-0.5, -8.0)];
        let right = [(top, -drop), (0.5, -7.0 - drop), (0.5, -8.0 - drop)];
        let whole: Vec<P> = left.iter().chain(right.iter().rev()).copied().collect();
        let weld = straight(&flush(&left, &right), 0.0, LONG);
        solid(&weld, moments(&whole).0 * LONG, "toe to toe");
        let (high, low) = ((-drop).max(0.0), (-drop).min(0.0));
        boxed(
            &weld,
            [-top, low - 8.0, 0.0],
            [top, high, LONG],
            "toe to toe",
        );
        let up = (0.0, 1.0);
        let cut = filled(wall(&left), wall(&right), up, Contour::Flat, Some(4.0));
        let floor = low - 4.0;
        let at = |w: &[P; 3]| (w[0].0 + (w[1].0 - w[0].0) * (w[0].1 - floor) / 7.0, floor);
        let part = straight(&cut, 0.0, LONG);
        let want = moments(&[left[0], at(&left), at(&right), right[0]]).0;
        solid(&part, want * LONG, "4 deep");
    }
}

/// `a_beveled_corner_joint_is_filled_to_its_groove`, `a_135_degree_corner_is_filled_whichever_part`
/// `_is_first` and `a_bevelled_web_on_a_plate_takes_a_groove_bead_in_its_bevel_only`: a corner's
/// groove is the triangle between its two plates, and the weld joins them with nothing over.
#[test]
fn a_corner_s_and_a_t_s_groove_is_filled_and_joins_its_plates() {
    let lying = [(-40.0, 0.0), (-40.0, -8.0), (0.0, -8.0), (0.0, 0.0)];
    let sloped = [(0.0, -8.0), (28.0, -36.0), (32.0, -32.0), (4.0, -4.0)];
    let upright = [(0.0, -48.0), (8.0, -48.0), (8.0, 0.0), (0.0, -8.0)];
    let base = [(-40.0, -8.0), (40.0, -8.0), (40.0, 0.0), (-40.0, 0.0)];
    let stem = [
        (2.0, 0.0),
        (10.0, 0.0),
        (10.0, 60.0),
        (-4.0, 60.0),
        (-4.0, 6.0),
    ];
    let h = 0.5f64.sqrt();
    // the wall on the left seen from outside, the one on the right, the way out, the area
    let corners: [Corner<'_>; 3] = [
        (
            "90 degrees",
            &lying,
            &upright,
            [(0.0, 0.0), (0.0, -8.0)],
            [(8.0, 0.0), (0.0, -8.0)],
            (0.0, 1.0),
            32.0,
        ),
        (
            "135 degrees",
            &lying,
            &sloped,
            [(0.0, 0.0), (0.0, -8.0)],
            [(4.0, -4.0), (0.0, -8.0)],
            (h, h),
            16.0,
        ),
        (
            "a T",
            &base,
            &stem,
            [(-4.0, 0.0), (2.0, 0.0)],
            [(-4.0, 6.0), (2.0, 0.0)],
            (-1.0, 0.0),
            18.0,
        ),
    ];
    for (name, a, b, left, right, out, area) in corners {
        let section = filled(wall(&left), wall(&right), out, Contour::Flat, None);
        let weld = straight(&section, 0.0, LONG);
        solid(&weld, area * LONG, name);
        let want = moments(a).0 + moments(b).0 + area;
        for order in [[a, b], [b, a]] {
            let all = united(&[&plate(order[0]), &weld, &plate(order[1])]);
            solid(&all, want * LONG, name);
        }
    }
}

/// `a_fillet_over_a_bevelled_t_sits_on_the_groove_overgroove` and
/// `a_convex_fillet_over_a_t_joints_groove_adds_its_crest`: a fillet of legs 8 on a bevel's flush
/// face, drawn as one channel from toe to toe, flat and with a crest 1 high.
#[test]
fn a_convex_fillet_over_a_t_joints_groove_adds_its_crest() {
    let h = 0.5f64.sqrt();
    // the plate's top out to 8 past the stem's side x = 0; the bevel (0, 6) to (6, 0)
    let left = [(-8.0, 0.0), (6.0, 0.0)];
    let right = [(0.0, 8.0), (0.0, 6.0), (6.0, 0.0)];
    for (face, more) in [
        (Contour::Flat, 0.0),
        (Contour::Convex { height: 1.0 }, segment(128f64.sqrt(), 1.0)),
    ] {
        let section = filled(wall(&left), wall(&right), (-h, h), face, None);
        solid(
            &straight(&section, 0.0, LONG),
            (50.0 + more) * LONG,
            "a fillet over the groove",
        );
    }
}

/// `a_groove_on_a_backing_strip_is_filled_through_to_it`: a V open 4 at the root on a strip 5
/// thick; plates, weld and strip are one body.
#[test]
fn a_groove_on_a_backing_strip_joins_plates_and_strip() {
    let top = 2.0 + 8.0 * tan(30.0);
    let left = plate(&[(-40.0, 0.0), (-40.0, -8.0), (-2.0, -8.0), (-top, 0.0)]);
    let right = plate(&[(top, 0.0), (2.0, -8.0), (40.0, -8.0), (40.0, 0.0)]);
    let strip = plate(&[(-15.0, -13.0), (15.0, -13.0), (15.0, -8.0), (-15.0, -8.0)]);
    let section = flush(&[(-top, 0.0), (-2.0, -8.0)], &[(top, 0.0), (2.0, -8.0)]);
    let weld = straight(&section, 0.0, LONG);
    let all = united(&[&left, &right, &weld, &strip]);
    solid(&all, (640.0 + 150.0) * LONG, "on its strip");
    let other = united(&[&strip, &weld, &right, &left]);
    solid(&other, (640.0 + 150.0) * LONG, "the strip first");
}

/// `a_butt_weld_is_built_at_the_root_gap_asked`: a bead 3 wide between plates that touch lies in
/// them and adds nothing; between plates 1 apart it adds the gap alone.
#[test]
fn a_butt_weld_is_built_at_the_root_gap_asked() {
    let section = flush(&[(-1.5, 0.0), (-1.5, -6.0)], &[(1.5, 0.0), (1.5, -6.0)]);
    let weld = straight(&section, 0.0, LONG);
    solid(&weld, 18.0 * LONG, "3 wide");
    boxed(&weld, [-1.5, -6.0, 0.0], [1.5, 0.0, LONG], "3 wide");
    for g in [0.0, 0.5] {
        let left = plate(&[(-40.0, 0.0), (-40.0, -6.0), (-g, -6.0), (-g, 0.0)]);
        let right = plate(&[(g, 0.0), (g, -6.0), (40.0, -6.0), (40.0, 0.0)]);
        solid(
            &united(&[&left, &weld, &right]),
            480.0 * LONG,
            "the plates and the bead",
        );
    }
}

/// `a_groove_weld_past_a_part_s_end_stops_there_with_a_note` and
/// `a_butt_weld_s_from_to_cuts_its_bead_along_the_groove`: a bead beside a plate 100 of the
/// joint's 120 long, and 50 cut from it from 10 on.
#[test]
fn a_bead_shorter_than_its_joint_joins_plates_of_two_lengths() {
    let left = plate(&[(-40.0, 0.0), (-40.0, -8.0), (-0.5, -8.0), (-0.5, 0.0)]);
    let right = polygon(&[(0.5, 0.0), (0.5, -8.0), (40.0, -8.0), (40.0, 0.0)]);
    let right = straight(&right, 0.0, 100.0);
    let section = flush(&[(-0.5, 0.0), (-0.5, -8.0)], &[(0.5, 0.0), (0.5, -8.0)]);
    let weld = straight(&section, 0.0, 100.0);
    solid(&weld, 800.0, "100 long");
    let all = united(&[&left, &weld, &right]);
    solid(&all, 316.0 * 220.0 + 800.0, "plates of two lengths");
    let slab = polygon(&[(-50.0, -20.0), (50.0, -20.0), (50.0, 20.0), (-50.0, 20.0)]);
    let part = joined(&weld, &straight(&slab, 10.0, 60.0), BooleanOp::Intersect);
    solid(&part, 400.0, "from 10 to 60");
    boxed(&part, [-0.5, -8.0, 10.0], [0.5, 0.0, 60.0], "from 10 to 60");
}

// ---- flares ----------------------------------------------------------------------------

/// The section between a rod of radius 5 standing `gap` off y = 0 above x = 0 and the plate's top,
/// on the rod's `side` (1 or -1), flush with the rod's side.
fn flare_bevel(gap: f64, side: f64) -> Region {
    let rod = vec![if side > 0.0 {
        arc((0.0, 5.0 + gap), 5.0, 0.0, -FRAC_PI_2)
    } else {
        arc((0.0, 5.0 + gap), 5.0, PI, FRAC_PI_2)
    }];
    let plate = wall(&[(side * 5.0, 0.0), (0.0, 0.0)]);
    let (left, right) = if side > 0.0 {
        (rod, plate)
    } else {
        (plate, rod)
    };
    filled(left, right, (side, 0.0), Contour::Flat, None)
}

/// `a_rod_lying_on_a_plate_gets_a_flush_flare_bevel_on_the_side_picked` and
/// `a_rod_standing_off_the_plate_is_filled_across_the_gap`: the r by r (or r + 1) strip less a
/// quarter disc, a cusp where the rod touches the plate.
#[test]
fn a_rod_on_a_plate_gets_a_flush_flare_bevel_on_either_side() {
    for gap in [0.0, 1.0] {
        let area = 5.0 * (5.0 + gap) - 25.0 * FRAC_PI_4;
        for side in [1.0, -1.0] {
            let weld = straight(&flare_bevel(gap, side), 10.0, 90.0);
            solid(&weld, area * 80.0, "a flare bevel");
            boxed(
                &weld,
                [5.0 * side.min(0.0), 0.0, 10.0],
                [5.0 * side.max(0.0), 5.0 + gap, 90.0],
                "a flare bevel",
            );
        }
    }
}

fn rod(centre: P) -> Brep {
    let (c, r) = (centre, 5.0);
    let half = |from: f64, to: f64| {
        Segment::arc(
            pt(c),
            pt((c.0 + from, c.1)),
            pt((c.0 + to, c.1)),
            scx_num::frame::Sense::Forward,
        )
    };
    let res = Document::default().resolution();
    let disc = Region::new(vec![half(r, -r), half(-r, r)], vec![], res).unwrap();
    straight(&disc, 10.0, 90.0)
}

/// `a_flare_groove_welded_on_both_sides_fills_both_channels`: a rod welded to its plate on both
/// sides, standing 1 off it (the beads meet under it) and lying on it.
#[test]
fn a_rod_welded_to_its_plate_on_both_sides_is_one_body() {
    let base = polygon(&[(-30.0, -10.0), (30.0, -10.0), (30.0, 0.0), (-30.0, 0.0)]);
    let base = straight(&base, 0.0, 100.0);
    for gap in [1.0, 0.0] {
        let bar = rod((0.0, 5.0 + gap));
        let beads = [1.0, -1.0].map(|s| straight(&flare_bevel(gap, s), 10.0, 90.0));
        let area = 2.0 * (5.0 * (5.0 + gap) - 25.0 * FRAC_PI_4) + 25.0 * PI;
        let all = united(&[&base, &beads[0], &beads[1], &bar]);
        solid(&all, 60_000.0 + area * 80.0, "welded on both sides");
    }
}

/// `two_rods_side_by_side_get_a_flush_flare_v_on_the_side_picked`: `(10 + g) 5` between the axes
/// and the tops less two quarter discs, the rods 1 apart and touching.
#[test]
fn two_rods_side_by_side_get_a_flush_flare_v_on_either_side() {
    for gap in [1.0, 0.0] {
        let c = 5.0 + gap / 2.0;
        let mut beads = Vec::new();
        for up in [1.0, -1.0] {
            let (a, b) = (
                arc((-c, 0.0), 5.0, up * FRAC_PI_2, -up * FRAC_PI_2),
                arc((c, 0.0), 5.0, up * FRAC_PI_2, up * FRAC_PI_2),
            );
            let (left, right) = if up > 0.0 { (a, b) } else { (b, a) };
            let section = filled(vec![left], vec![right], (0.0, up), Contour::Flat, None);
            let weld = straight(&section, 10.0, 90.0);
            let area = (10.0 + gap) * 5.0 - 12.5 * PI;
            solid(&weld, area * 80.0, "a flare V");
            boxed(
                &weld,
                [-c, 5.0 * up.min(0.0), 10.0],
                [c, 5.0 * up.max(0.0), 90.0],
                "a flare V",
            );
            beads.push(weld);
        }
        let all = united(&[&beads[0], &rod((-c, 0.0)), &beads[1], &rod((c, 0.0))]);
        let want = 25.0 * PI + (10.0 + gap) * 10.0;
        solid(&all, want * 80.0, "two rods welded on both sides");
    }
}

// ---- turned ----------------------------------------------------------------------------

/// `a_butt_weld_round_two_tubes_builds_from_its_record`, `a_tube_turned_about_the_axis_gives_the_same_weld`,
/// `a_groove_between_two_tubes_is_read_round_their_axis` and
/// `a_butt_weld_round_two_tubes_on_a_backing_ring_builds_the_v_backingringpipe`: a V with a root
/// face round tubes of radius 40 to 48, joined to them and to a ring in the bore.
#[test]
fn a_butt_weld_round_two_tubes_joins_them_and_their_backing_ring() {
    let o = 1.0 + 6.0 * tan(30.0);
    let left = [(48.0, -o), (42.0, -1.0), (40.0, -1.0)];
    let right = [(48.0, o), (42.0, 1.0), (40.0, 1.0)];
    // looking out along +x, the lesser y lies to the right
    let section = filled(wall(&right), wall(&left), (1.0, 0.0), Contour::Flat, None);
    let whole: Vec<P> = left.iter().chain(right.iter().rev()).copied().collect();
    let weld = turned(&section);
    solid(&weld, pappus(&whole), "the V");
    let tube = |s: f64| {
        let end = [
            (48.0, s * 40.0),
            (48.0, s * o),
            (42.0, s),
            (40.0, s),
            (40.0, s * 40.0),
        ];
        turned(&polygon(&if s > 0.0 {
            end.to_vec()
        } else {
            end.iter().rev().copied().collect()
        }))
    };
    let spin = Affine::rotation(Point3::ORIGIN, Vec3::Y, 1.0).unwrap();
    let (a, b) = (tube(-1.0), moved(&tube(1.0), &spin));
    let pipe = PI * (48.0f64 * 48.0 - 1600.0) * 80.0;
    let all = united(&[&a, &weld, &b]);
    solid(&all, pipe, "the welded tubes, one turned about the axis");
    let ring = polygon(&[(36.0, -10.0), (40.0, -10.0), (40.0, 10.0), (36.0, 10.0)]);
    let ring = turned(&ring);
    let extra = PI * (1600.0 - 36.0 * 36.0) * 20.0;
    solid(&united(&[&all, &ring]), pipe + extra, "on a backing ring");
}

/// `square_ends_two_apart_are_filled_by_their_planes_alone`,
/// `a_square_butt_welded_from_the_bore_fills_inwards` and
/// `a_butt_weld_between_solid_round_bars_fills_to_the_centre_solidbarcentre`.
#[test]
fn square_ends_apart_are_filled_from_either_side_and_to_the_centre() {
    let (l, r) = ([(48.0, -1.0), (40.0, -1.0)], [(48.0, 1.0), (40.0, 1.0)]);
    let out = filled(wall(&r), wall(&l), (1.0, 0.0), Contour::Flat, None);
    let back = |w: [P; 2]| wall(&[w[1], w[0]]);
    let inward = filled(back(l), back(r), (-1.0, 0.0), Contour::Flat, None);
    for section in [out, inward] {
        solid(
            &turned(&section),
            PI * (48.0 * 48.0 - 1600.0) * 2.0,
            "a ring 2 wide",
        );
    }
    let (l, r) = ([(12.0, -1.5), (0.0, -1.5)], [(12.0, 1.5), (0.0, 1.5)]);
    let section = filled(wall(&r), wall(&l), (1.0, 0.0), Contour::Flat, None);
    let weld = turned(&section);
    solid(&weld, PI * 144.0 * 3.0, "to the centre");
    let bar = |a: f64, b: f64| turned(&polygon(&[(0.0, a), (12.0, a), (12.0, b), (0.0, b)]));
    let all = united(&[&bar(-30.0, -1.5), &weld, &bar(1.5, 30.0)]);
    solid(&all, PI * 144.0 * 60.0, "one bar");
    assert_eq!(all.faces().len(), 3, "one bar");
}

/// `a_butt_weld_round_a_disc_in_a_ring_plate_builds_the_round_v_roundplateinring`: a V round the
/// axis, opening along it, between a disc and the ring plate about it.
#[test]
fn a_disc_in_a_ring_plate_is_welded_round_its_v() {
    let (r, t, land) = (30.0, 10.0, 2.0);
    let o = (t - land) * tan(30.0);
    let disc = [(0.0, -t), (r, -t), (r, land - t), (r - o, 0.0), (0.0, 0.0)];
    let far = r + 2.0;
    let ring = [
        (far, land - t),
        (far, -t),
        (60.0, -t),
        (60.0, 0.0),
        (far + o, 0.0),
    ];
    let section = flush(
        &[(r - o, 0.0), (r, land - t), (r, -t)],
        &[(far + o, 0.0), (far, land - t), (far, -t)],
    );
    let whole = [
        (r - o, 0.0),
        (r, land - t),
        (r, -t),
        (far, -t),
        (far, land - t),
        (far + o, 0.0),
    ];
    let weld = turned(&section);
    solid(&weld, pappus(&whole), "the round V");
    let all = united(&[&turned(&polygon(&disc)), &weld, &turned(&polygon(&ring))]);
    solid(&all, PI * 3600.0 * t, "disc, weld and ring");
}

// ---- passes ----------------------------------------------------------------------------

/// `a_v_groove_s_passes_fill_it_round_bead_on_round_bead`, `a_prism_weld_s_passes_are_the_body_`
/// `booleans_passes_kept_to_it` and `with_no_parts_the_passes_are_kept_to_the_weld_and_fill_it_exactly`:
/// a V 8 deep, 2 open, in layers of one, two and three passes, each layer's top an arc 0.5
/// proud between its toes on the walls, the edge of the cutting body lying on the weld's wall.
/// Each pass has its own closed form; together they are the weld and nothing is left.
#[test]
fn a_v_groove_s_six_passes_add_up_to_the_weld() {
    let (t, h) = (tan(30.0), 0.5);
    let top = 1.0 + 8.0 * t;
    let section = flush(&[(-top, 0.0), (-1.0, -8.0)], &[(top, 0.0), (1.0, -8.0)]);
    let weld = straight(&section, 0.0, LONG);
    let half = |s: f64| 1.0 + s * t;
    let radius = |s: f64| (half(s) * half(s) + h * h) / (2.0 * h);
    let under = |s: f64| 2.0 * s + s * s * t + segment(2.0 * half(s), h);
    // everything below a layer's round top
    let below = |s: f64| {
        let (w, y, r) = (half(s), s - 8.0, radius(s));
        let mut sides = vec![Segment::arc(
            pt((0.0, y + h - r)),
            pt((w, y)),
            pt((-w, y)),
            scx_num::frame::Sense::Forward,
        )];
        let round = [
            (-w, y),
            (-20.0, y),
            (-20.0, -20.0),
            (20.0, -20.0),
            (20.0, y),
            (w, y),
        ];
        sides.extend(round.windows(2).map(|e| Segment::line(pt(e[0]), pt(e[1]))));
        let res = Document::default().resolution();
        straight(&Region::new(sides, vec![], res).unwrap(), -5.0, LONG + 5.0)
    };
    let between = |a: f64, b: f64| {
        let slab = polygon(&[(a, -20.0), (b, -20.0), (b, 20.0), (a, 20.0)]);
        straight(&slab, -5.0, LONG + 5.0)
    };
    let (s1, s2) = (2.5, 5.0);
    let (c1, c2) = (below(s1), below(s2));
    let root = joined(&weld, &c1, BooleanOp::Intersect);
    let fill = joined(
        &joined(&weld, &c2, BooleanOp::Intersect),
        &c1,
        BooleanOp::Subtract,
    );
    let cap = joined(&weld, &c2, BooleanOp::Subtract);
    let keep = |body: &Brep, a: f64, b: f64| joined(body, &between(a, b), BooleanOp::Intersect);
    // the cap over -1.5 to 1.5: down from y = 0 to the arc
    let r = radius(s2);
    let round = 1.5 * (r * r - 2.25).sqrt() + r * r * scx_num::fmath::asin(1.5 / r);
    let middle = 3.0 * (8.0 - s2 - h + r) - round;
    let (second, third) = (under(s2) - under(s1), section.area() - under(s2));
    let passes = [
        (root, under(s1)),
        (keep(&fill, -20.0, 0.0), second / 2.0),
        (keep(&fill, 0.0, 20.0), second / 2.0),
        (keep(&cap, -20.0, -1.5), (third - middle) / 2.0),
        (keep(&cap, -1.5, 1.5), middle),
        (keep(&cap, 1.5, 20.0), (third - middle) / 2.0),
    ];
    let mut total = 0.0;
    for (k, (pass, area)) in passes.iter().enumerate() {
        solid(pass, area * LONG, &format!("pass {}", k + 1));
        total += volume(pass);
    }
    near(total, volume(&weld), "the passes");
    let bodies: Vec<&Brep> = passes.iter().map(|p| &p.0).collect();
    let all = united(&bodies);
    solid(&all, volume(&weld), "the passes united");
}

/// `a_butt_weld_round_thick_tubes_is_laid_in_pipering_passes`: a V round tubes 16 thick cut by
/// cylinders about the axis into three rings, each by Pappus.
#[test]
fn a_butt_weld_round_thick_tubes_is_laid_in_rings() {
    let t = tan(30.0);
    let half = |r: f64| 1.0 + (r - 40.0) * t;
    let trapezoid =
        |a: f64, b: f64| polygon(&[(a, -half(a)), (b, -half(b)), (b, half(b)), (a, half(a))]);
    let weld = turned(&trapezoid(40.0, 56.0));
    let mut total = 0.0;
    for (a, b) in [(40.0, 45.0), (45.0, 50.5), (50.5, 56.0)] {
        let tool = polygon(&[(a, -30.0), (b, -30.0), (b, 30.0), (a, 30.0)]);
        let ring = joined(&weld, &turned(&tool), BooleanOp::Intersect);
        let want = pappus(&[(a, -half(a)), (b, -half(b)), (b, half(b)), (a, half(a))]);
        solid(&ring, want, "a ring");
        total += volume(&ring);
    }
    near(total, volume(&weld), "the rings");
}

// ---- moved -----------------------------------------------------------------------------

pub(crate) fn moved(body: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(by, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// `a_groove_weld_follows_its_plates`, `a_groove_s_passes_follow_their_plates_read_back` and
/// `a_revolved_groove_follows_its_tubes_read_back`: a weld drawn between plates (tubes) that
/// were turned 37 degrees about (1, 2, 3) and moved is the weld moved, and joins them.
#[test]
fn a_weld_drawn_on_moved_parts_is_the_weld_moved() {
    let turn = Affine::rotation(
        Point3::new(10.0, -20.0, 5.0),
        Vec3::new(1.0, 2.0, 3.0),
        37f64.to_radians(),
    )
    .unwrap();
    let by = Affine::translation(Vec3::new(1.0, 2.0, 3.0)) * turn;
    let there = Frame::new(
        by.apply(Point3::ORIGIN),
        by.apply_vec(Vec3::Z),
        by.apply_vec(Vec3::X),
    )
    .unwrap();
    let top = 0.5 + 8.0 * tan(30.0);
    let section = flush(&[(-top, 0.0), (-0.5, -8.0)], &[(top, 0.0), (0.5, -8.0)]);
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(LONG));
    let plates = [
        [(-40.0, 0.0), (-40.0, -8.0), (-0.5, -8.0), (-top, 0.0)],
        [(top, 0.0), (0.5, -8.0), (40.0, -8.0), (40.0, 0.0)],
    ];
    let tubes = [
        [(48.0, -40.0), (48.0, -1.0), (40.0, -1.0), (40.0, -40.0)],
        [(40.0, 40.0), (40.0, 1.0), (48.0, 1.0), (48.0, 40.0)],
    ];
    let ring = polygon(&[(40.0, -1.0), (48.0, -1.0), (48.0, 1.0), (40.0, 1.0)]);
    let cases = [
        (
            straight(&section, 0.0, LONG),
            run(|cx| extrude(&section, &there, span, cx)).unwrap().body,
            plates.map(|p| moved(&plate(&p), &by)),
            640.0 * LONG,
        ),
        (
            turned(&ring),
            run(|cx| revolve(&ring, &there, Turn::Full, cx))
                .unwrap()
                .body,
            tubes.map(|p| moved(&turned(&polygon(&p)), &by)),
            PI * (48.0 * 48.0 - 1600.0) * 80.0,
        ),
    ];
    for (here, drawn, parts, whole) in cases {
        let (a, b) = (measure(&moved(&here, &by)), measure(&drawn));
        near(b.volume, a.volume, "the weld");
        near(b.volume, volume(&here), "the weld");
        let apart = (a.first * (1.0 / a.volume) - b.first * (1.0 / b.volume)).length();
        assert!(apart < 1e-7, "the two lie {apart} apart");
        solid(&united(&[&parts[0], &drawn, &parts[1]]), whole, "the parts");
    }
}

// ---- along a path ----------------------------------------------------------------------

/// A step of a path: a line of a length, or an arc of a radius and a turn to the left about +z
/// (a negative turn is to the right).
#[derive(Clone, Copy)]
pub(crate) enum Step {
    Line(f64),
    Arc(f64, f64),
    /// A sharp corner: a turn on the spot.
    Turn(f64),
}

/// `region` (its x to the left of the path, its y up) swept along `steps` from the origin along +x.
pub(crate) fn along(region: &Region, steps: &[Step]) -> Brep {
    let (mut p, mut a) = (Point3::ORIGIN, 0.0f64);
    let mut pieces = Vec::new();
    for &s in steps {
        let (sin, cos) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        match s {
            Step::Line(l) => {
                let q = p + Vec3::new(cos, sin, 0.0) * l;
                pieces.push(Piece::Line { from: p, to: q });
                p = q;
            }
            Step::Arc(r, turn) => {
                let left = Vec3::new(-sin, cos, 0.0) * (r * turn.signum());
                let centre = p + left;
                pieces.push(Piece::Arc {
                    centre,
                    axis: Vec3::new(0.0, 0.0, turn.signum()).normalized().unwrap(),
                    start: p,
                    angle: turn.abs(),
                });
                let by = Affine::rotation(centre, Vec3::Z, turn).unwrap();
                p = by.apply(p);
                a += turn;
            }
            Step::Turn(turn) => a += turn,
        }
    }
    let path = Path::new(&pieces, Document::default().resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    run(|cx| sweep(region, &frame, &path, &PathFrame::Shaped(Shape::PLAIN), cx))
        .unwrap()
        .body
}

/// The fillet of legs 6, its corner on the path: on the left of it or on the right, up.
fn fillet(side: f64) -> Region {
    if side > 0.0 {
        polygon(&[(0.0, 0.0), (6.0, 0.0), (0.0, 6.0)])
    } else {
        polygon(&[(0.0, 0.0), (0.0, 6.0), (-6.0, 0.0)])
    }
}

/// `along_an_arc_the_weld_is_its_section_turned_either_way`,
/// `an_arc_with_a_negative_angle_is_the_arc_about_the_reversed_axis` and
/// `a_tangent_run_of_lines_and_an_arc_is_one_sweep_as_exact_as_its_pieces`: 18 mm^2, its centroid 2
/// left of the path, along lines and an arc of 50 either way.
#[test]
fn a_tangent_run_of_lines_and_an_arc_is_one_sweep() {
    let q = FRAC_PI_2;
    for (turn, r) in [(q, 48.0), (-q, 52.0)] {
        let bend = along(&fillet(1.0), &[Step::Arc(50.0, turn)]);
        solid(&bend, 18.0 * r * q, "an arc");
        let run = [Step::Line(50.0), Step::Arc(50.0, turn), Step::Line(50.0)];
        let run = along(&fillet(1.0), &run);
        solid(&run, 18.0 * (100.0 + r * q), "a tangent run");
    }
}

/// `a_convex_face_reaches_as_far_as_its_arc_convexreach`: legs 6 with a face 1 proud reach 6
/// towards a bend's centre, not the 6.49 of the face's whole circle, so they turn round an arc of
/// radius 6.3.
#[test]
fn a_convex_face_reaches_as_far_as_its_arc() {
    let h = 0.5f64.sqrt();
    let (left, right) = ([(0.0, 6.0), (0.0, 0.0)], [(6.0, 0.0), (0.0, 0.0)]);
    let convex = Contour::Convex { height: 1.0 };
    let section = filled(wall(&left), wall(&right), (h, h), convex, None);
    let bead = along(&section, &[Step::Arc(6.3, FRAC_PI_2)]);
    // the segment's centroid lies on the bisector, c^3 / 12 A from the circle's middle
    let c = 72f64.sqrt();
    let seg = segment(c, 1.0);
    let r = (18.0 + 1.0) / 2.0;
    let out = c * c * c / (12.0 * seg) - r + 1.0 + 3.0 * 2f64.sqrt();
    let want = (18.0 * 4.3 + seg * (6.3 - out * h)) * FRAC_PI_2;
    solid(&bead, want, "round a bend of 6.3");
}

/// `a_square_butt_between_bent_sheets_is_filled_along_both_flanges_and_round_the_bend`,
/// `a_v_groove_from_the_inside_of_the_bend_fills_outwards`, both `bentpick` tests and
/// `a_bent_sheet_beveled_on_a_plate_..._bentpicktee`: a groove along a flange of 30, round a bend of
/// 12 and along a flange of 24, its face on the outside of the bend or on the inside.
#[test]
fn a_groove_between_bent_sheets_runs_round_the_bend() {
    let o = 1.0 + 3.0 * tan(30.0);
    let square = vec![(-1.0, 0.0), (-1.0, -4.0), (1.0, -4.0), (1.0, 0.0)];
    let v = vec![
        (-o, 0.0),
        (-1.0, -3.0),
        (-1.0, -4.0),
        (1.0, -4.0),
        (1.0, -3.0),
        (o, 0.0),
    ];
    let tee = vec![(0.0, 0.0), (0.0, -3.0), (3.0, 0.0)];
    for (name, poly) in [("a square butt", square), ("a V", v), ("a bevel", tee)] {
        let (area, centre) = moments(&poly);
        // the section stands with its depth across the bend: x left is the depth's way
        for side in [1.0, -1.0] {
            let laid: Vec<P> = poly.iter().map(|p| (-side * p.1, p.0)).collect();
            let steps = [
                Step::Line(30.0),
                Step::Arc(12.0, FRAC_PI_2),
                Step::Line(24.0),
            ];
            let weld = along(&polygon_ccw(&laid), &steps);
            let want = area * (54.0 + (12.0 + side * centre.1) * FRAC_PI_2);
            solid(&weld, want, name);
        }
    }
}

/// [`polygon`] turned to run counter-clockwise.
pub(crate) fn polygon_ccw(poly: &[P]) -> Region {
    let twice: f64 = (0..poly.len())
        .map(|i| {
            let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
            p.0 * q.1 - q.0 * p.1
        })
        .sum();
    if twice > 0.0 {
        polygon(poly)
    } else {
        polygon(&poly.iter().rev().copied().collect::<Vec<_>>())
    }
}

/// `a_sketched_rectangle_unites_its_inside_corners_and_wraps_its_outside_ones`, inside: round a 40
/// by 25 rectangle the pieces overlap 72 at each corner, swept in one with mitres or united.
#[test]
fn a_fillet_inside_a_rectangle_overlaps_at_its_corners() {
    let want = 18.0 * 130.0 - 4.0 * 72.0;
    let q = Step::Turn(FRAC_PI_2);
    let (l, s) = (Step::Line(40.0), Step::Line(25.0));
    solid(&along(&fillet(1.0), &[l, q, s, q, l, q, s]), want, "swept");
    solid(
        &united(&around(1.0).iter().collect::<Vec<_>>()),
        want,
        "united",
    );
}

/// The four straight pieces of a fillet round the 40 by 25 rectangle, on its inside or outside.
fn around(side: f64) -> Vec<Brep> {
    let q = FRAC_PI_2;
    [
        (0.0, 0.0, 40.0),
        (40.0, 0.0, 25.0),
        (40.0, 25.0, 40.0),
        (0.0, 25.0, 25.0),
    ]
    .iter()
    .enumerate()
    .map(|(k, &(x, y, l))| {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, q * k as f64).unwrap();
        let by = Affine::translation(Vec3::new(x, y, 0.0)) * turn;
        moved(&along(&fillet(side), &[Step::Line(l)]), &by)
    })
    .collect()
}

/// The same rectangle, outside: each corner adds a quarter cone of radius and height 6, 18 pi; and
/// `an_outside_corner_wraps_a_section_taller_than_it_is_wide`: legs 1 along and 100 up.
#[test]
fn a_fillet_outside_a_corner_wraps_round_it() {
    let cone = |r: f64, h: f64, at: P, from: f64| {
        let region = polygon(&[(0.0, 0.0), (r, 0.0), (0.0, h)]);
        // revolve about the frame's y, the world's z
        let frame = Frame::new(
            Point3::new(at.0, at.1, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::X,
        )
        .unwrap();
        let turn = Turn::Partial {
            from,
            to: from + FRAC_PI_2,
        };
        run(|cx| revolve(&region, &frame, turn, cx)).unwrap().body
    };
    let q = FRAC_PI_2;
    let mut bodies = around(-1.0);
    let corners = [
        ((0.0, 0.0), 2.0 * q),
        ((40.0, 0.0), 3.0 * q),
        ((40.0, 25.0), 0.0),
        ((0.0, 25.0), q),
    ];
    for (at, from) in corners {
        bodies.push(cone(6.0, 6.0, at, from));
    }
    let all = united(&bodies.iter().collect::<Vec<_>>());
    solid(&all, 18.0 * 130.0 + 72.0 * PI, "round the rectangle");
    // turning right at the end of 100: the left side is the outside of the corner
    let tall = polygon(&[(0.0, 0.0), (1.0, 0.0), (0.0, 100.0)]);
    let first = along(&tall, &[Step::Line(100.0)]);
    let by = Affine::translation(Vec3::new(100.0, 0.0, 0.0))
        * Affine::rotation(Point3::ORIGIN, Vec3::Z, -q).unwrap();
    let second = moved(&first, &by);
    let all = united(&[&first, &cone(1.0, 100.0, (100.0, 0.0), 0.0), &second]);
    let want = 50.0 * 200.0 + 50.0 / 3.0 * q;
    solid(&all, want, "taller than it is wide");
}
