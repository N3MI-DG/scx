// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_spot_tests.rs` on curved sheets: the marks, balls and pins of a spot on a
//! pressed dome, a small pipe and a sheet with a bump, each cut from the faces it lies on.

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath;
use scx_planar::{Region, Segment};

use super::{
    along, apart, arc, back, column, dish_zone, dished, line, mark_zones, over_disc, side_holding,
    zones,
};
use crate::sc_b12::{
    area, block, common, copy_faces, cut, frame, mm, near, p2, sound, sphere, vol, with_cx,
};

/// The spot's diameter on the dome and the bump.
const D: f64 = 5.0;

/// The outline `(x, z)` turned about the z axis from the plane y = 0.
fn turned_up(outline: Vec<Segment>, turn: Turn) -> Brep {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, &f, turn, cx).unwrap().body
    })
}

/// A sphere's shell about the origin between radii `ri` and `ro`, out to the polar angle `rim`.
fn dome(ri: f64, ro: f64, rim: f64) -> Brep {
    let at = |r: f64| [r * fmath::sin(rim), r * fmath::cos(rim)];
    turned_up(
        vec![
            line([0.0, ri], [0.0, ro]),
            arc(0.0, [0.0, ro], at(ro), true),
            line(at(ro), at(ri)),
            arc(0.0, at(ri), [0.0, ri], false),
        ],
        Turn::Full,
    )
}

/// A pipe's wall about z between radii `ri` and `ro`, z -15 to 15, turned 0 to 2.5 radians.
fn pipe(ri: f64, ro: f64) -> Brep {
    turned_up(
        vec![
            line([ri, -15.0], [ro, -15.0]),
            line([ro, -15.0], [ro, 15.0]),
            line([ro, 15.0], [ri, 15.0]),
            line([ri, 15.0], [ri, -15.0]),
        ],
        Turn::Partial { from: 0.0, to: 2.5 },
    )
}

/// The unit direction at `polar` from +z, one radian round it.
fn radial(polar: f64) -> [f64; 3] {
    let s = fmath::sin(polar);
    [s * fmath::cos(1.0), s * fmath::sin(1.0), fmath::cos(polar)]
}

/// The volume between the spheres of radii `a < b` within `rho` of a line through their centre,
/// on one side of it.
fn sphere_disc(a: f64, b: f64, rho: f64) -> f64 {
    let beyond = |r: f64| r * r * r - fmath::powf(r * r - rho * rho, 1.5);
    2.0 * PI / 3.0 * (beyond(b) - beyond(a))
}

/// A dome's two sheets and a spot on them: R 50 to 51.5 out to `low`, 51.5 to 52.5 out to 0.5.
struct Domes {
    lower: Brep,
    upper: Brep,
    u: [f64; 3],
}

impl Domes {
    fn new(low: f64, polar: f64) -> Self {
        Self {
            lower: dome(50.0, 51.5, low),
            upper: dome(51.5, 52.5, 0.5),
            u: radial(polar),
        }
    }

    /// The place at radius `r` on the spot's line.
    fn at(&self, r: f64) -> [f64; 3] {
        along([0.0; 3], self.u, r)
    }

    /// The two outer faces: the sheet, its face alone, the point on it, the way out of it, its
    /// radius and which way it curves (1 convex, seen from outside, -1 concave).
    fn outers(&self) -> [(&Brep, Brep, [f64; 3], [f64; 3], f64, f64); 2] {
        [(&self.upper, 52.5, 1.0), (&self.lower, 50.0, -1.0)].map(|(sheet, r, s)| {
            let p = self.at(r);
            let out = self.u.map(|v| s * v);
            (sheet, copy_faces(sheet, &[p]), p, out, r, s)
        })
    }

    /// `body` cut by both outer faces, the part on the faying face.
    fn between(&self, body: &Brep, r: f64) -> Brep {
        let mut kept = body.clone();
        for (_, face, p, out, _, _) in self.outers() {
            let cutter = common(&face, &column(p, out, 1.05 * r, [-4.0, 4.0]));
            kept = side_holding(&kept, &cutter, self.at(51.5));
        }
        kept
    }
}

/// The marks of `on_a_dome_each_mark_zone_and_the_pin_are_their_closed_form` and
/// `near_a_dome_s_rim_the_marks_held_to_the_room_build`: each zone on the convex top and on the
/// concave underside is the solid between its sphere and the one 0.03 out, between two cylinders
/// about the line, and shares nothing with its sheet. Near the rim the edge zone runs to 2.55,
/// where the faying face's own rim is.
#[test]
fn marks_on_a_dome_are_shells_between_spheres() {
    let h = 0.006 * D;
    let room = 1.02 * D / 2.0;
    let near_rim = 0.5 - fmath::asin(room / 51.5);
    for (low, polar, edge) in [(0.5, 0.25, 0.525 * D), (0.6, near_rim, room)] {
        let domes = Domes::new(low, polar);
        let radii = [0.275 * D, 0.5 * D, edge];
        for (sheet, face, p, out, r, s) in domes.outers() {
            let (a, b) = if s > 0.0 { (r, r + h) } else { (r - h, r) };
            let marks = mark_zones(&face, p, out, &radii, h, 4.0);
            let mut inner = 0.0;
            for (mark, rho) in marks.iter().zip(radii) {
                let case = format!("polar {polar}, R {r}, zone to {rho}");
                sound(&case, mark);
                let want = sphere_disc(a, b, rho) - sphere_disc(a, b, inner);
                near(&case, vol(mark), want, 1e-6);
                assert!(apart(mark, sheet), "{case}: inside its sheet");
                inner = rho;
            }
        }
    }
}

/// What a dished end `c` deep takes off a pin of radius `r` whose end is a sphere of radius
/// `rf` (`s` 1 convex, -1 concave): the volume between the face and the ball's cap, out to where
/// the ball leaves the face or to the pin's wall.
fn dished_end(rf: f64, s: f64, r: f64, c: f64) -> f64 {
    let rp = (r * r + c * c) / (2.0 * c);
    let face = |rho: f64| s * ((rf * rf - rho * rho).sqrt() - rf);
    let ball = |rho: f64| rp - c - (rp * rp - rho * rho).sqrt();
    let (mut lo, mut hi) = (0.0, r);
    if face(r) >= ball(r) {
        lo = r;
    } else {
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if face(mid) > ball(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
    }
    sag(rf, s, lo)
        - (PI * (rp - c) * lo * lo
            - 2.0 * PI / 3.0 * (rp * rp * rp - fmath::powf(rp * rp - lo * lo, 1.5)))
}

/// The volume within `rho` of the line of a sphere's height off its tangent plane there.
fn sag(rf: f64, s: f64, rho: f64) -> f64 {
    let cube = fmath::powf(rf * rf - rho * rho, 1.5);
    s * (2.0 * PI / 3.0 * (rf * rf * rf - cube) - PI * rf * rho * rho)
}

/// The insides of `on_a_dome_each_mark_zone_and_the_pin_are_their_closed_form` and
/// `on_a_dome_the_dished_looks_are_their_closed_form`: the thin pin is the solid between the
/// outer spheres within its radius, the ball its lens inside R 52.5 less its lens inside R 50,
/// and the pin of the spot's own diameter loses a ball's cap at each end, 0.3 of the sheet deep.
#[test]
fn a_pin_and_a_ball_in_a_dome_end_on_its_outer_spheres() {
    let domes = Domes::new(0.5, 0.25);
    let mid = domes.at(51.5);
    let thin = 0.275 * D;
    let pin = domes.between(&column(mid, domes.u, thin, [-4.0, 4.0]), thin);
    sound("thin pin", &pin);
    near("thin pin", vol(&pin), sphere_disc(50.0, 52.5, thin), 1e-6);

    let r = D / 2.0;
    let ball = domes.between(&sphere(mid, r), r);
    sound("ball", &ball);
    let lens = |big: f64| {
        let d = 51.5;
        let shape =
            d * d + 2.0 * d * r - 3.0 * r * r + 2.0 * d * big + 6.0 * r * big - 3.0 * big * big;
        PI * (big + r - d) * (big + r - d) * shape / (12.0 * d)
    };
    near("ball", vol(&ball), lens(52.5) - lens(50.0), 1e-6);

    let mut pin = domes.between(&column(mid, domes.u, r, [-4.0, 4.0]), r);
    let mut want = sphere_disc(50.0, 52.5, r);
    for ((_, _, p, out, rf, s), c) in domes.outers().into_iter().zip([0.3, 0.45]) {
        let radius = (r * r + c * c) / (2.0 * c);
        pin = cut(&pin, &sphere(along(p, out, radius - c), radius));
        want -= dished_end(rf, s, r, c);
    }
    sound("dished pin", &pin);
    near("dished pin", vol(&pin), want, 1e-6);
}

/// The marks of `on_a_dome_the_dished_looks_are_their_closed_form`: between the face and a
/// sphere 0.2 off it at the rim and 0.02 in the middle.
#[test]
fn dished_marks_on_a_dome_lie_between_two_spheres() {
    let domes = Domes::new(0.5, 0.25);
    let radii = [0.275 * D, 0.5 * D, 0.525 * D];
    let dish = [radii[2], 0.04 * D, 0.004 * D];
    for (sheet, face, p, out, r, s) in domes.outers() {
        let solid = dished(&face, p, out, dish, 4.0);
        let mut inner = 0.0;
        for (mark, rho) in zones(&solid, p, out, &radii, 4.0).iter().zip(radii) {
            let case = format!("R {r}, zone to {rho}");
            sound(&case, mark);
            let want = dish_zone(inner, rho, dish) - sag(r, s, rho) + sag(r, s, inner);
            near(&case, vol(mark), want, 1e-6);
            assert!(apart(mark, sheet), "{case}: inside its sheet");
            inner = rho;
        }
    }
}

/// `a_footprint_s_short_column_cuts_what_a_long_one_does`: what a cylinder about the line cuts
/// from a face is one patch of its closed-form area, however far the cylinder runs past it: a
/// cap of a sphere, or of a pipe the arc `2 R asin(x / R)` over the chords of the disc.
#[test]
fn a_cylinder_cuts_the_same_footprint_long_or_short() {
    let domes = Domes::new(0.5, 0.25);
    let pipe_u = [fmath::cos(1.25), fmath::sin(1.25), 0.0];
    let on_pipe = |r: f64| along([0.0; 3], pipe_u, r);
    let (inner, outer) = (pipe(2.0, 2.8), pipe(2.8, 3.6));
    let cap = |r: f64, rho: f64| 2.0 * PI * r * (r - (r * r - rho * rho).sqrt());
    let arch = |r: f64, rho: f64| over_disc(rho, |a| r / (r * r - a * a).sqrt());
    let mut asks = Vec::new();
    for (sheet, rs) in [(&domes.lower, [50.0, 51.5]), (&domes.upper, [51.5, 52.5])] {
        for r in rs {
            asks.extend(
                [2.5, 5.0].map(|rho| (sheet, domes.at(r), domes.u, rho, cap(r, rho), 1.0 + rho)),
            );
        }
    }
    for (sheet, rs) in [(&inner, [2.0, 2.8]), (&outer, [2.8, 3.6])] {
        for r in rs {
            asks.extend([0.6, 1.2].map(|rho| (sheet, on_pipe(r), pipe_u, rho, arch(r, rho), 1.5)));
        }
    }
    for (sheet, p, u, rho, want, short) in asks {
        let face = copy_faces(sheet, &[p]);
        for reach in [short, 1000.0] {
            let patch = common(&face, &column(p, u, rho, [-reach, reach]));
            let case = format!("{p:?} rho {rho} reach {reach}");
            assert_eq!(patch.faces().len(), 1, "{case}");
            near(&case, area(&patch), want, 1e-6);
        }
    }
}

/// `dished_marks_a_concave_face_curves_into_are_refused_with_a_diameter_that_builds`: on the
/// inside of a pipe of R 2 the face rises `2 - sqrt(4 - x^2)` towards the axis, past the dish's
/// rim at a diameter of 1.2 (0.0506 against 0.048); a spot of 0.5 stays under it (0.0086 against
/// 0.02), and its marks are the solids between, on both faces of the stack.
#[test]
fn dished_marks_in_a_pipe_lie_between_its_wall_and_a_sphere() {
    let d = 0.5;
    let u = [fmath::cos(1.25), fmath::sin(1.25), 0.0];
    let radii = [0.275 * d, 0.5 * d, 0.525 * d];
    let dish = [radii[2], 0.04 * d, 0.004 * d];
    let walls = [
        (pipe(2.0, 2.8), 2.0, back(u), 1.0),
        (pipe(2.8, 3.6), 3.6, u, -1.0),
    ];
    for (sheet, r, out, s) in walls {
        let p = along([0.0; 3], u, r);
        let rise = |rho: f64| over_disc(rho, |a| s * (r - (r * r - a * a).sqrt()));
        let solid = dished(&copy_faces(&sheet, &[p]), p, out, dish, 1.0);
        let mut inner = 0.0;
        for (mark, rho) in zones(&solid, p, out, &radii, 1.0).iter().zip(radii) {
            let case = format!("R {r}, zone to {rho}");
            sound(&case, mark);
            let want = dish_zone(inner, rho, dish) - rise(rho) + rise(inner);
            near(&case, vol(mark), want, 1e-6);
            assert!(apart(mark, &sheet), "{case}: inside its sheet");
            inner = rho;
        }
    }
}

/// `marks_thicker_than_a_concave_face_curves_are_refused_with_a_diameter_that_builds`: marks on
/// the inside of a pipe of R 2 that reach past its axis (2.4) are refused, and marks 1.2 thick on
/// a spot of 0.6 are the solid between R 0.8 and R 2 within each zone's radius of the line.
#[test]
fn marks_in_a_pipe_reach_short_of_its_axis_or_are_refused() {
    let u = [fmath::cos(1.25), fmath::sin(1.25), 0.0];
    let p = along([0.0; 3], u, 2.0);
    let face = copy_faces(&pipe(2.0, 2.8), &[p]);
    let slab = |r: f64, h: f64| {
        let patch = common(&face, &column(p, u, r, [-1.9, 1.0]));
        let how = scx_offset::Thicken::Toward {
            point: crate::sc_b12::p3(along(p, u, -0.5)),
            thickness: mm(h),
        };
        crate::sc_b12::thick(&patch, how)
    };
    assert!(slab(1.2, 2.4).is_err(), "the offset folds");
    let radii = [0.165, 0.3, 0.315];
    let slab = slab(1.515, 1.2).unwrap();
    let mut inner = 0.0;
    for (mark, rho) in zones(&slab, p, back(u), &radii, 1.0).iter().zip(radii) {
        let case = format!("zone to {rho}");
        sound(&case, mark);
        let disc = |rho: f64| over_disc(rho, |a| (4.0 - a * a).sqrt() - (0.64 - a * a).sqrt());
        near(&case, vol(mark), disc(rho) - disc(inner), 1e-6);
        inner = rho;
    }
}

/// The bump's top: `z = 1 + 3 t (1 - t)`, `t = (x + 30) / 60`; its slope.
fn bump(x: f64) -> [f64; 2] {
    let t = (x + 30.0) / 60.0;
    [1.0 + 3.0 * t * (1.0 - t), 3.0 * (1.0 - 2.0 * t) / 60.0]
}

/// `a_spot_on_an_extruded_spline_face_builds_every_look`, its top one cubic: a sheet with a
/// bump along x on a flat sheet 1.5 thick, the spot picked at x = 4 off the crest, so its line
/// leans and crosses the flat underside at a slant. The marks on the bump lie between the curve
/// and its offset, those on the underside are slanted discs of its thickness, and the pin runs
/// from one to the other.
#[test]
fn a_spot_on_an_extruded_spline_face_follows_it() {
    let lower = block([-30.0, -20.0, -1.5], [60.0, 40.0, 1.5]);
    let top = Segment::Cubic {
        start: p2(-30.0, 1.0),
        c1: p2(-10.0, 2.0),
        c2: p2(10.0, 2.0),
        end: p2(30.0, 1.0),
    };
    let outline = vec![
        line([30.0, 0.0], [-30.0, 0.0]),
        line([-30.0, 0.0], [-30.0, 1.0]),
        top,
        line([30.0, 1.0], [30.0, 0.0]),
    ];
    let seat = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let upper = with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, &seat, Span::new(mm(-20.0), mm(20.0)), cx)
            .unwrap()
            .body
    });
    let [z0, slope] = bump(4.0);
    let c = 1.0 / slope.hypot(1.0);
    let n = [-slope * c, 0.0, c];
    let p = [4.0, 3.0, z0];
    // the height along the line, off the plane square to it at `p`, of the curve `s` out of the
    // bump, `a` along that plane
    let height = |s: f64, a: f64| {
        let at = |x: f64| {
            let [z, m] = bump(x);
            let k = 1.0 / m.hypot(1.0);
            let (dx, dz) = (x - s * m * k - 4.0, z + s * k - z0);
            [dx * c + dz * slope * c, dz * c - dx * slope * c]
        };
        let (mut lo, mut hi) = (-10.0, 18.0);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if at(mid)[0] < a { lo = mid } else { hi = mid }
        }
        at(0.5 * (lo + hi))[1]
    };
    let h = 0.006 * D;
    let radii = [0.275 * D, 0.5 * D, 0.525 * D];
    let bump_face = copy_faces(&upper, &[p]);
    let mut inner = 0.0;
    for (mark, rho) in mark_zones(&bump_face, p, n, &radii, h, 4.0)
        .iter()
        .zip(radii)
    {
        let case = format!("on the bump, zone to {rho}");
        sound(&case, mark);
        let disc = |rho: f64| over_disc(rho, |a| height(h, a) - height(0.0, a));
        near(&case, vol(mark), disc(rho) - disc(inner), 1e-6);
        assert!(apart(mark, &upper), "{case}: inside its sheet");
        inner = rho;
    }

    let length = (z0 + 1.5) / c;
    let q = along(p, n, -length);
    let under = copy_faces(&lower, &[q]);
    inner = 0.0;
    for (mark, rho) in mark_zones(&under, q, back(n), &radii, h, 4.0)
        .iter()
        .zip(radii)
    {
        let case = format!("on the underside, zone to {rho}");
        sound(&case, mark);
        near(
            &case,
            vol(mark),
            PI * (rho * rho - inner * inner) * h / c,
            1e-6,
        );
        inner = rho;
    }

    let r = 0.275 * D;
    let mid = along(p, n, -0.5 * length);
    let mut pin = column(mid, n, r, [-6.0, 6.0]);
    for (face, at) in [(&bump_face, p), (&under, q)] {
        let cutter = common(face, &column(at, n, 1.05 * r, [-4.0, 4.0]));
        pin = side_holding(&pin, &cutter, mid);
    }
    sound("pin", &pin);
    let want = PI * r * r * length + over_disc(r, |a| height(0.0, a));
    near("pin", vol(&pin), want, 1e-6);
}

/// The distance `a_spot_near_a_dome_s_rim_is_refused_with_the_distance_to_the_line` names: a
/// line 0.03 radians inside the dome's rim passes the inner sphere's rim at 50 sin 0.03, so a
/// cylinder of that radius less a hair cuts one whole cap and one of a hair more is cut off by
/// the rim.
#[test]
fn a_footprint_is_whole_up_to_the_dome_s_rim() {
    let domes = Domes::new(0.5, 0.47);
    let p = domes.at(50.0);
    let face = copy_faces(&domes.lower, &[p]);
    let room = 50.0 * fmath::sin(0.03);
    let cap = |rho: f64| 100.0 * PI * (50.0 - (2500.0 - rho * rho).sqrt());
    for (k, whole) in [(0.99, true), (1.01, false)] {
        let rho = k * room;
        let tool = column(p, domes.u, rho, [-4.0, 4.0]);
        let patch = with_cx(|cx| boolean(&face, &tool, BooleanOp::Intersect, cx)).unwrap();
        let lost = cap(rho) - area(&patch.body);
        assert_eq!(lost.abs() < 1e-6 * cap(rho), whole, "{k}: {lost}");
        assert!(lost > -1e-6 * cap(rho), "{k}: {lost}");
    }
}
