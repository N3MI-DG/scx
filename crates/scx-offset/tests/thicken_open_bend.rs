// Written for solidcorex. Apache-2.0.
//! An open bent sheet thickened toward its bend's axis by the bend's radius or more (row
//! `PF5727`, SolidCraft's `a_surface_thickened_past_its_bends_radius_fills_behind_the_bend`,
//! solidcraft#13704): a floor 10 long, a quarter-cylinder bend of radius 2 and a wall 10 long,
//! all 8 wide. The bend's offset collapses; the floor's and the wall's offsets are mated across
//! it (they meet behind the bend), and each open end of the bend closes on that meeting, the
//! apex (the pin's `side_walls_to_apexes`). Each is held to its closed form: the section is the
//! two strips `t` wide, which overlap in a square of side `t - 2` behind the bend, and the
//! quarter disc of radius 2 about the bend's axis, `8 (20 t - (t - 2)^2 + pi)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// SolidCraft's bent sheet, its section in the xz plane run 8 along y: the floor z = 0 for
/// x in [-10, 0], the quarter cylinder of radius 2 about the line x = 0, z = 2 from (0, 0) to
/// (2, 2), and the wall x = 2 for z in [2, 12].
fn bent() -> Brep {
    sheet(Up::Away, Section::Line)
}

/// Which way the sheet's natural normal points: toward the bend's axis or away from it.
#[derive(Clone, Copy)]
enum Up {
    Axis,
    Away,
}

/// The sheet past the bend: the wall x = 2, or the cubic from (2, 2) to (3, 12) tangent to it
/// at the bend, bending away from the axis (control points (2, 2), (2, 5), (2.5, 9), (3, 12)).
#[derive(Clone, Copy)]
enum Section {
    Line,
    Cubic,
}

/// The cubic wall's control points in the xz plane.
const CUBIC: [[f64; 2]; 4] = [[2.0, 2.0], [2.0, 5.0], [2.5, 9.0], [3.0, 12.0]];

/// The bent sheet past the bend `section`, its natural normal `up` (with the plane wall: the
/// stitch turns the floor to agree with the bend and the wall).
fn sheet(up: Up, section: Section) -> Brep {
    let floor = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let floor = on_box(&Surface::Plane(floor), -10.0, 0.0, 0.0, 8.0);
    // u (arc length) 0 at (2, 2) and pi (a quarter turn of radius 2) at (0, 0): the frame's y
    // is -z
    // reversed, the cylinder's v runs against its axis
    let (sense, v) = match up {
        Up::Axis => (Sense::Reversed, [-8.0, 0.0]),
        Up::Away => (Sense::Forward, [0.0, 8.0]),
    };
    let c = Cylinder::new(
        frame([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(2.0),
        sense,
    )
    .unwrap();
    let bend = on_box(&Surface::Cylinder(c), 0.0, v[0], PI, v[1]);
    let wall = match section {
        Section::Line => {
            // its frame's y is z turned with its normal
            let (x, z) = match up {
                Up::Axis => (-1.0, [-12.0, -2.0]),
                Up::Away => (1.0, [2.0, 12.0]),
            };
            let wall = Plane::new(frame([2.0, 0.0, 0.0], [x, 0.0, 0.0], [0.0, 1.0, 0.0]));
            on_box(&Surface::Plane(wall), 0.0, z[0], 8.0, z[1])
        }
        Section::Cubic => {
            // u along the cubic, v along y
            let net = CUBIC
                .iter()
                .flat_map(|p| [[p[0], 0.0, p[1]], [p[0], 8.0, p[1]]])
                .collect();
            let s = NurbsSurface::new(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 2, net).unwrap(),
                None,
            )
            .unwrap();
            on_box(&Surface::Nurbs(Arc::new(s)), 0.0, 0.0, 1.0, 1.0)
        }
    };
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The section's area thickened by `t` toward the bend's axis: under the radius the two strips
/// and the quarter ring between the radii `2 - t` and 2; at or past it the two strips less the
/// square they share and the quarter disc.
fn section(t: f64) -> f64 {
    if t < 2.0 {
        20.0 * t + PI / 4.0 * (4.0 - (2.0 - t) * (2.0 - t))
    } else {
        20.0 * t - (t - 2.0) * (t - 2.0) + PI
    }
}

/// The solid's area at or past the radius: the sheet (160 + 8 pi), the moved floor and wall
/// (each `12 - t` long), the two side walls (the section) and the two end walls (`t` by 8).
fn area_past(t: f64) -> f64 {
    160.0 + 8.0 * PI + 16.0 * (12.0 - t) + 2.0 * section(t) + 16.0 * t
}

fn thickened(t: f64) -> Brep {
    let sheet = bent();
    // a point inside the bend's corner: the sheet's point nearest it is on the wall, whose
    // side toward it is the bend's axis's side
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(t),
    };
    with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
        .body
}

fn held(t: f64) {
    let made = thickened(t);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(v, 8.0 * section(t));
    let a = area(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(a, area_past(t));
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "by {t}: {report:?}");
    // the bend is gone from the moved layer: the sheet's three faces, the floor's and the
    // wall's offsets, two side walls and two end walls
    assert_eq!(made.faces().count(), 9, "by {t}");
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&thickened(t)).unwrap()
    );
}

#[test]
fn a_bent_sheet_thickened_by_its_bends_radius_closes_on_the_axis() {
    // SolidCraft's 8 (40 + pi)
    close(8.0 * section(2.0), 8.0 * (40.0 + PI));
    held(2.0);
}

#[test]
fn a_bent_sheet_thickened_past_its_bends_radius_fills_behind_the_bend() {
    // SolidCraft's 8 (60 - 1 + pi)
    close(8.0 * section(3.0), 8.0 * (59.0 + PI));
    held(3.0);
}

#[test]
fn a_bent_sheet_thickened_under_its_bends_radius_keeps_its_bend() {
    // SolidCraft's 8 (20 + 3 pi / 4)
    close(8.0 * section(1.0), 8.0 * (20.0 + 0.75 * PI));
    let made = thickened(1.0);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(v, 8.0 * section(1.0));
}

/// The section's area on the side away from the bend's axis, `t` thick: the two strips and the
/// quarter ring between the radii 2 and `2 + t`.
fn outer(t: f64) -> f64 {
    20.0 * t + PI / 4.0 * ((2.0 + t) * (2.0 + t) - 4.0)
}

/// The volume and area of `made`, and that it is a solid with no finding.
fn measured(made: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let report = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    (v, a)
}

/// The bent sheet, its natural normal `up`, thickened `toward` on the bend's axis's side and
/// `away` on the other (row `PF5777`).
fn both_ways(up: Up, toward: f64, away: f64) -> Brep {
    let how = match up {
        Up::Axis => Thicken::Both {
            out: mm(toward),
            inside: mm(away),
        },
        Up::Away => Thicken::Both {
            out: mm(away),
            inside: mm(toward),
        },
    };
    let sheet = sheet(up, Section::Line);
    with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("by {toward} and {away}: {e:?}"))
        .body
}

/// Row `PF5777`: the bent sheet grown both ways, by its bend's radius or more on the axis's
/// side. Whichever way the sheet's normal points, the axis's side is mated across the bend and
/// the other keeps it, a quarter ring of radius `2 + away`: the section is `section(toward) +
/// outer(away)`. The area: the far layer's floor, bend and wall (`160 + 4 pi (2 + away)`), the
/// near layer's floor and wall (`12 - toward` long), the two side walls and the two end walls
/// (`toward + away` by 8). The pin, its sheet's normal away from the axis, gives these by -4 and
/// -6 symmetric (740.530964914873, 1109.079632679490, 9 faces); by 4 and 6 it loses the bend (768
/// and 1152): the solidcore bug `symmetric-thicken-past-a-bend-loses-the-bend`.
#[test]
fn a_bent_sheet_grown_both_ways_past_its_bends_radius_fills_behind_it_either_way_up() {
    close(8.0 * (section(2.0) + outer(2.0)), 740.530964914873);
    close(8.0 * (section(3.0) + outer(3.0)), 1109.079632679490);
    for up in [Up::Axis, Up::Away] {
        for (toward, away) in [(2.0, 2.0), (3.0, 3.0), (3.0, 1.0), (2.5, 0.5)] {
            let made = both_ways(up, toward, away);
            let (v, a) = measured(&made);
            close(v, 8.0 * (section(toward) + outer(away)));
            let far = 160.0 + 4.0 * PI * (2.0 + away);
            let near = 16.0 * (12.0 - toward);
            let walls = 2.0 * (section(toward) + outer(away)) + 16.0 * (toward + away);
            close(a, far + near + walls);
            // the far layer's three faces, the near layer's two, two side and two end walls
            assert_eq!(made.faces().count(), 9, "by {toward} and {away}");
        }
    }
}

/// The section of the sheet with the cubic wall thickened by `t` toward the bend's axis, past
/// its radius: the polygon round the sheet's section (floor, quarter circle, cubic), the cubic
/// moved `t` along its normal back to where it meets the floor moved `t` up, and that line,
/// each curve sampled at `n` points (the chords' area converges as `1 / n^2`).
fn cubic_section(t: f64, n: u32) -> f64 {
    let at = |s: f64| {
        let r = 1.0 - s;
        let w = [r * r * r, 3.0 * s * r * r, 3.0 * s * s * r, s * s * s];
        let p = |k: usize| (0..4).map(|i| w[i] * CUBIC[i][k]).sum::<f64>();
        let d = [r * r, 2.0 * s * r, s * s];
        let q = |k: usize| {
            (0..3)
                .map(|i| d[i] * 3.0 * (CUBIC[i + 1][k] - CUBIC[i][k]))
                .sum::<f64>()
        };
        let len = hypot(q(0), q(1));
        // its normal toward the axis: the tangent turned a quarter turn left
        ([p(0), p(1)], [p(0) - t * q(1) / len, p(1) + t * q(0) / len])
    };
    // where the moved cubic meets z = t
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if at(mid).1[1] < t {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let meet = 0.5 * (lo + hi);
    let k = f64::from(n);
    let mut pts = vec![[-10.0, 0.0], [0.0, 0.0]];
    for i in 1..n {
        let a = -PI / 2.0 + PI / 2.0 * f64::from(i) / k;
        pts.push([2.0 * cos(a), 2.0 + 2.0 * sin(a)]);
    }
    pts.extend((0..=n).map(|i| at(f64::from(i) / k).0));
    pts.extend((0..=n).map(|i| at(1.0 - (1.0 - meet) * f64::from(i) / k).1));
    pts.push([-10.0, t]);
    let twice: f64 = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            p[0] * q[1] - q[0] * p[1]
        })
        .sum();
    twice.abs() / 2.0
}

/// Row `PF5777`: the bent sheet with a cubic wall past the bend (a spline neighbour of the
/// collapsed bend) thickened toward the bend's axis by its radius and past it: the floor's and
/// the cubic's offsets are mated across the bend and its open ends close on their meet, as with
/// the plane wall. The volume is 8 times the section (`cubic_section`, its chords' relative
/// error under 1e-8 at 20000 points; an independent Simpson integral gives 428.461937915048
/// at 2.5 and 504.553804203881 at 3). scx's fitted offset and the pin's (`thicken(sheet, -3)`:
/// 504.553817257304) are each within 3e-8 relative of it, 9 faces. By the radius exactly (row
/// `PF5879`, the pin's 348.731135516341 at 2) the floor's offset meets the cubic's on the
/// cubic's first ruling, the two square there: a crossing at the offset's end, not a tangency.
#[test]
fn a_bent_sheet_with_a_spline_wall_thickened_past_its_bend_fills_behind_it() {
    let sheet = sheet(Up::Away, Section::Cubic);
    for (t, pin) in [
        (2.0, 348.731_135_516_341),
        (2.5, 0.0),
        (3.0, 504.553817257304),
    ] {
        let how = Thicken::Toward {
            point: Point3::new(1.0, 4.0, 6.0),
            thickness: mm(t),
        };
        let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
            .body;
        let (v, _) = measured(&made);
        let truth = 8.0 * cubic_section(t, 20_000);
        assert!((v - truth).abs() <= 3e-8 * truth, "by {t}: {v} != {truth}");
        if pin > 0.0 {
            assert!((pin - truth).abs() <= 3e-8 * truth, "by {t}: pin {pin}");
        }
        assert_eq!(made.faces().count(), 9, "by {t}");
    }
}
