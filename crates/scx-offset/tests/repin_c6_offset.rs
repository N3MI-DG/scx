// Written for solidcorex. Apache-2.0.
//! The pin's offset, move-face and shell cases from the repin-c6 test run (row `PF4590`), each
//! built in scx from plain values and held to the pin test's closed form: the block with a bore
//! moved sideways (#32711) or through a side (#32203), what stands in a closed cavity moved
//! (#32756), the flat face of a cut ball moved in every orientation (#32547) and a plate's top
//! moved down beside a tangent torus groove (#32498).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A frame at `o` with z up, its x turned `turn` about z.
fn turned_at(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(turn.cos(), turn.sin(), 0.0),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    turned_at(o, 0.0)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn block_on(f: &Frame, size: [f64; 3]) -> Brep {
    let d = Document::default();
    scx_make::block(f, size.map(mm), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    block_on(&up(at), size)
}

fn cylinder(at: [f64; 3], r: f64, h: f64) -> Brep {
    let d = Document::default();
    scx_make::cylinder(&up(at), mm(r), mm(h), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn sphere(at: [f64; 3], r: f64) -> Brep {
    let d = Document::default();
    scx_make::sphere(&up(at), mm(r), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn torus(at: [f64; 3], major: f64, minor: f64) -> Brep {
    let d = Document::default();
    scx_make::torus(&up(at), mm(major), mm(minor), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The one face of `b` whose box is `[lo, hi]` (within 1e-3, the box being grown by the
/// face's accuracy).
fn face_in_box(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.bounding_box().is_some_and(|bx| {
                let (a, z) = (bx.min(), bx.max());
                [
                    a.x - lo[0],
                    a.y - lo[1],
                    a.z - lo[2],
                    z.x - hi[0],
                    z.y - hi[1],
                    z.z - hi[2],
                ]
                .iter()
                .all(|g| g.abs() < 1e-3)
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "faces in the box {lo:?} {hi:?}: {found:?}");
    found[0]
}

/// The one plane face of `b` through `p` with its normal along `n` either way.
fn flat_through(b: &Brep, p: [f64; 3], n: [f64; 3]) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                let z = pl.frame().z().as_vec();
                let o = pl.frame().origin();
                let along = (z.x * n[0] + z.y * n[1] + z.z * n[2]).abs();
                let off = (p[0] - o.x) * z.x + (p[1] - o.y) * z.y + (p[2] - o.z) * z.z;
                along > 1.0 - 1e-9
                    && off.abs() < 1e-6 * (1.0 + p.iter().map(|c| c.abs()).sum::<f64>())
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "flat faces through {p:?}: {found:?}");
    found[0]
}

/// `b`'s faces on a cylinder of radius `r`.
fn walls(b: &Brep, r: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9 * r))
        .map(scx_brep::Face::id)
        .collect()
}

fn offset(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, scx_offset::OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|done| done.body)
}

fn moved(b: &Brep, faces: &[FaceId], by: [f64; 3]) -> Result<Brep, scx_local::LocalError> {
    with_cx(|cx| {
        move_faces(
            b,
            faces,
            Motion::Translate(Vec3::new(by[0], by[1], by[2])),
            cx,
        )
    })
    .map(|done| done.body)
}

/// The pin's poses for the bored block: at the origin, and turned 30 degrees about z and moved
/// `far` off it.
fn poses(far: [f64; 3]) -> [(f64, [f64; 3]); 2] {
    [(0.0, [0.0; 3]), (PI / 6.0, far)]
}

/// A block `60k x 40k x 25k` less a through bore of radius `5k` about `(30k, 20k)`, in the pose
/// `(turn, far)`.
fn bored_block(k: f64, turn: f64, far: [f64; 3]) -> Brep {
    let (c, s) = (turn.cos(), turn.sin());
    let placed = |[x, y, z]: [f64; 3]| [c * x - s * y + far[0], s * x + c * y + far[1], z + far[2]];
    let b = block_on(&turned_at(far, turn), [60.0 * k, 40.0 * k, 25.0 * k]);
    let got = op(
        &b,
        &cylinder(placed([30.0 * k, 20.0 * k, 0.0]), 5.0 * k, 25.0 * k),
        BooleanOp::Subtract,
    );
    assert_eq!(counts(&got), [7, 15, 10]);
    got
}

/// #32711 (`a_large_bores_wall_moved_sideways_keeps_its_seam`): the bored block at scale 1000,
/// its wall moved `m` along -x and staying inside the block. Only the bore's place changes, so
/// the body is the block less the bore, `6e13 - 25000 pi 5000^2`, with the bored block's counts.
#[test]
fn a_large_bores_wall_moved_sideways_keeps_its_seam() {
    let mut wrong = Vec::new();
    for (turn, far) in poses([1.0e6, -7.0e5, 3.0e5]) {
        let (c, s) = (turn.cos(), turn.sin());
        for m in [6000.0, 8000.0, 10000.0, 24999.99998] {
            let b = bored_block(1000.0, turn, far);
            let wall = walls(&b, 5000.0);
            let got = match moved(&b, &wall, [-m * c, -m * s, 0.0]) {
                Ok(got) => got,
                Err(e) => {
                    wrong.push(format!("turn {turn} m {m}: {e:?}"));
                    continue;
                }
            };
            let want = 60000.0 * 40000.0 * 25000.0 - 25000.0 * PI * 5000.0 * 5000.0;
            let (v, k, n) = (vol(&got), class(&got), counts(&got));
            if k != Class::Solid || rel(v, want) > 1e-9 || n != [7, 15, 10] {
                wrong.push(format!("turn {turn} m {m}: {k:?} {v} vs {want}, {n:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// #32203 (`a_bores_wall_moved_through_a_side_leaves_a_slot`): the bored block at scale 1, its
/// wall moved through the side x = 0 (or x = 60) to `g` short of the bore's full width past it:
/// the bore's axis `d = 5 - g` inside the side, the body the block less the part of the bore's
/// disc inside the block, `25 (25 pi - (25 acos(d / 5) - d h))`, `h = sqrt(25 - d^2)`.
#[test]
fn a_bores_wall_moved_through_a_side_leaves_a_slot() {
    let mut wrong = Vec::new();
    for (turn, far) in poses([1000.0, -700.0, 300.0]) {
        let (c, s) = (turn.cos(), turn.sin());
        for (g, dir) in [(2.0_f64, -1.0), (0.01, -1.0), (2.0, 1.0), (0.01, 1.0)] {
            let d = 5.0 - g;
            let h = (25.0 - d * d).sqrt();
            let b = bored_block(1.0, turn, far);
            let wall = walls(&b, 5.0);
            let dx = dir * (30.0 - d);
            let got = match moved(&b, &wall, [dx * c, dx * s, 0.0]) {
                Ok(got) => got,
                Err(e) => {
                    wrong.push(format!("turn {turn} g {g} dir {dir}: {e:?}"));
                    continue;
                }
            };
            let disc = 25.0 * PI - (25.0 * (d / 5.0).acos() - d * h);
            let want = 60.0 * 40.0 * 25.0 - 25.0 * disc;
            let (v, k, n) = (vol(&got), class(&got), counts(&got));
            let n_want = if dir < 0.0 { [9, 21, 14] } else { [8, 18, 12] };
            if k != Class::Solid || rel(v, want) > 1e-9 || n != n_want {
                wrong.push(format!(
                    "turn {turn} g {g} dir {dir}: {k:?} {v} vs {want}, {n:?} vs {n_want:?}"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A 40 x 40 x 20 block with a closed 30 x 30 x 10 cavity, `tool` joined to it inside.
fn in_a_cavity(tool: &Brep) -> Brep {
    let hollow = op(
        &block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]),
        &block([-15.0, -15.0, 5.0], [30.0, 30.0, 10.0]),
        BooleanOp::Subtract,
    );
    op(&hollow, tool, BooleanOp::Union)
}

/// #32756 (`what_stands_in_a_closed_cavity_moves_its_own_way`): a pin, block, ball or column
/// standing on a closed cavity's floor, or the cavity's floor or wall, offset 0.5 (or -0.5):
/// the face moves into the cavity's empty space, never into the material around it. The part
/// is `23000` (the hollow block) plus what stands in it, in closed form.
#[test]
fn what_stands_in_a_closed_cavity_moves_its_own_way() {
    let pin = || in_a_cavity(&cylinder([0.0, 0.0, 4.0], 4.0, 6.0));
    let cube = || in_a_cavity(&block([-4.0, -4.0, 4.0], [8.0, 8.0, 6.0]));
    let ball = || in_a_cavity(&sphere([0.0, 0.0, 5.0], 4.0));
    let column = || in_a_cavity(&cylinder([0.0, 0.0, 4.0], 4.0, 12.0));
    let disk = |r: f64| PI * r * r;
    let half_ball = |r: f64| 2.0 / 3.0 * PI * r * r * r;
    type Row<'a> = (&'a str, &'a dyn Fn() -> Brep, [[f64; 3]; 2], f64, f64);
    let rows: [Row<'_>; 9] = [
        (
            "the pin's side out",
            &pin,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + disk(4.5) * 5.0,
        ),
        (
            "the pin's side in",
            &pin,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 10.0]],
            -0.5,
            23000.0 + disk(3.5) * 5.0,
        ),
        (
            "the pin's top",
            &pin,
            [[-4.0, -4.0, 10.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + disk(4.0) * 5.5,
        ),
        (
            "the block's side",
            &cube,
            [[4.0, -4.0, 5.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + 8.5 * 8.0 * 5.0,
        ),
        (
            "the block's top",
            &cube,
            [[-4.0, -4.0, 10.0], [4.0, 4.0, 10.0]],
            0.5,
            23000.0 + 8.0 * 8.0 * 5.5,
        ),
        (
            "the ball",
            &ball,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 9.0]],
            0.5,
            23000.0 + half_ball(4.5),
        ),
        (
            "the column's side",
            &column,
            [[-4.0, -4.0, 5.0], [4.0, 4.0, 15.0]],
            0.5,
            23000.0 + disk(4.5) * 10.0,
        ),
        (
            "the cavity's floor",
            &pin,
            [[-15.0, -15.0, 5.0], [15.0, 15.0, 5.0]],
            0.5,
            23000.0 + 900.0 * 0.5 + disk(4.0) * 4.5,
        ),
        (
            "the cavity's wall",
            &pin,
            [[15.0, -15.0, 5.0], [15.0, 15.0, 15.0]],
            0.5,
            23000.0 + 300.0 * 0.5 + disk(4.0) * 5.0,
        ),
    ];
    let mut wrong = Vec::new();
    for (what, body, [lo, hi], d, want) in rows {
        let b = body();
        let face = face_in_box(&b, lo, hi);
        match offset(&b, &[face], d) {
            Ok(got) => {
                let (v, k) = (vol(&got), class(&got));
                if k != Class::Solid || rel(v, want) > 1e-9 {
                    wrong.push(format!("{what}: {k:?} {v}, not {want}"));
                }
            }
            Err(e) => wrong.push(format!("{what}: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A ball of radius `r` about `c` less the half space `axis * sign >= h` (a 40-cube).
fn cut_ball(c: [f64; 3], r: f64, axis: usize, sign: f64, h: f64) -> Brep {
    let mut corner = [c[0] - 20.0, c[1] - 20.0, c[2] - 20.0];
    corner[axis] = c[axis] + if sign > 0.0 { h } else { -h - 40.0 };
    op(
        &sphere(c, r),
        &block(corner, [40.0; 3]),
        BooleanOp::Subtract,
    )
}

/// #32547 (`issue_32528_offset_flat_face_of_cut_ball_every_orientation`): a ball r 10 cut flat
/// `h` from its centre along each of the six axis directions, its flat face moved out or in by
/// 1: the cap's volume `pi (2 r^3 / 3 + r^2 h' - h'^3 / 3)` at `h' = h + d`, the face count
/// kept. A ball r 7.5 off the origin likewise; moves that take the flat past the ball's pole
/// are refused.
#[test]
fn the_flat_face_of_a_cut_ball_moves_in_every_orientation() {
    let cap = |r: f64, h: f64| PI * (2.0 * r * r * r / 3.0 + r * r * h - h * h * h / 3.0);
    let mut wrong = Vec::new();
    let mut case = |label: String, c: [f64; 3], r: f64, axis: usize, sign: f64, h: f64, d: f64| {
        let b = cut_ball(c, r, axis, sign, h);
        let mut p = c;
        p[axis] += sign * h;
        let mut n = [0.0; 3];
        n[axis] = 1.0;
        let flat = flat_through(&b, p, n);
        let before = counts(&b)[0];
        match offset(&b, &[flat], d) {
            Ok(got) => {
                let (v, k, f) = (vol(&got), class(&got), counts(&got)[0]);
                let want = cap(r, h + d);
                if k != Class::Solid || rel(v, want) > 1e-6 || f != before {
                    wrong.push(format!(
                        "{label}: {k:?} {v} vs {want}, faces {f} vs {before}"
                    ));
                }
            }
            Err(e) => wrong.push(format!("{label}: {e:?}")),
        }
    };
    for (axis, sign) in [
        (0, 1.0),
        (0, -1.0),
        (1, 1.0),
        (1, -1.0),
        (2, 1.0),
        (2, -1.0),
    ] {
        for h in [-3.0, 0.0, 3.0, 5.0] {
            for d in [1.0, -1.0] {
                case(
                    format!("axis {axis} sign {sign} h {h} d {d}"),
                    [0.0; 3],
                    10.0,
                    axis,
                    sign,
                    h,
                    d,
                );
            }
        }
    }
    case(
        "off the origin".into(),
        [17.0, -23.0, 9.0],
        7.5,
        1,
        1.0,
        2.5,
        1.0,
    );
    for (label, h, d) in [("past the top", 5.0, 6.0), ("past the bottom", -3.0, -8.0)] {
        let b = cut_ball([0.0; 3], 10.0, 1, 1.0, h);
        let flat = flat_through(&b, [0.0, h, 0.0], [0.0, 1.0, 0.0]);
        if let Ok(got) = offset(&b, &[flat], d) {
            wrong.push(format!("{label}: built, {:?} {}", class(&got), vol(&got)));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// #32498 (`issue_32413_offset_face_beside_tangent_torus_groove`): a 40 x 40 x 14 plate less
/// a bore of radius `R` and a ring groove (`R`, `r`) tangent to its top, the top moved down by
/// `d`: the block less the bore and the outer half of the ring below the new top, in closed
/// form, the face count kept.
#[test]
fn a_top_moves_down_beside_a_tangent_ring_groove() {
    let exact = |big: f64, small: f64, zc: f64, d: f64| {
        let top = 14.0 - d;
        let u = (top - zc).min(small);
        let theta = (u / small).asin();
        let int_sqrt =
            0.5 * small * small * (theta + 0.5 * PI) + 0.5 * u * (small * small - u * u).sqrt();
        let int_quad = small * small * (u + small) - (u * u * u + small * small * small) / 3.0;
        1600.0 * top - PI * big * big * top - PI * (2.0 * big * int_sqrt + int_quad)
    };
    let mut wrong = Vec::new();
    for (big, small, d) in [
        (4.5, 1.0, 0.5),
        (6.0, 1.0, 0.5),
        (6.0, 2.0, 1.0),
        (6.0, 2.0, 0.5),
        (10.0, 4.0, 1.5),
    ] {
        let zc = 14.0 - small;
        let plate = op(
            &block([-20.0, -20.0, 0.0], [40.0, 40.0, 14.0]),
            &cylinder([0.0, 0.0, -1.0], big, 40.0),
            BooleanOp::Subtract,
        );
        let b = op(
            &plate,
            &torus([0.0, 0.0, zc], big, small),
            BooleanOp::Subtract,
        );
        let top = flat_through(&b, [18.0, 18.0, 14.0], [0.0, 0.0, 1.0]);
        let before = counts(&b)[0];
        match offset(&b, &[top], -d) {
            Ok(got) => {
                let (v, k, f) = (vol(&got), class(&got), counts(&got)[0]);
                let want = exact(big, small, zc, d);
                if k != Class::Solid || rel(v, want) > 1e-5 || f != before {
                    wrong.push(format!(
                        "R {big} r {small} d {d}: {k:?} {v} vs {want}, faces {f} vs {before}"
                    ));
                }
            }
            Err(e) => wrong.push(format!("R {big} r {small} d {d}: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
