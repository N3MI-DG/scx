// Written for solidcorex. Apache-2.0.
//! A rectangle swept along rolled arcs in a row, joined smoothly, each a bend the rectangle
//! reaches past the axis of (PF4222; fuzz family 1, found by PF4203): every bend is swept by
//! its sides (module `bent`) and the sides of consecutive bends are united. Each profile line
//! sweeps a cone about each bend's axis, and the two cones meet the joint's plane in that
//! line, tangent all along it (scx-ssi's `tangent_cones`). Before, the union refused
//! `CornerJoin` (the pair traced, `Uncertified` or `Unresolved`); the pin (22ba5d37ce)
//! builds each, and these are its volumes and face counts. Each case is swept as drawn and
//! turned 1.234 rad about `(0.3, -0.7, 0.648)` and moved by `(812.5, -377.25, 1093)`: the
//! same body in both frames.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

type V = [f64; 3];

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V) -> V {
    mul(a, 1.0 / dot(a, a).sqrt())
}

/// `v` turned by `angle` about the unit `axis` (Rodrigues).
fn turned(v: V, axis: V, angle: f64) -> V {
    let (s, c) = (fmath::sin(angle), fmath::cos(angle));
    add(
        add(mul(v, c), mul(cross(axis, v), s)),
        mul(axis, dot(axis, v) * (1.0 - c)),
    )
}

/// A path piece: a line of a length, or an arc of a radius, an angle and a roll of its
/// centre about the tangent from the frame's normal.
#[derive(Clone, Copy)]
enum Seg {
    Line(f64),
    Arc(f64, f64, f64),
}

/// The fuzz generator's rigid placement: identity, or the turn and move named in the module
/// docs.
struct Place {
    far: bool,
}

impl Place {
    fn axis() -> V {
        unit([0.3, -0.7, 0.648])
    }

    fn vec(&self, v: V) -> V {
        if self.far {
            turned(v, Self::axis(), 1.234)
        } else {
            v
        }
    }

    fn point(&self, v: V) -> Point3 {
        let p = if self.far {
            add(self.vec(v), [812.5, -377.25, 1093.0])
        } else {
            v
        };
        Point3::new(p[0], p[1], p[2])
    }

    fn unit(&self, v: V) -> Vec3 {
        let v = self.vec(v);
        Vec3::new(v[0], v[1], v[2])
    }
}

/// The sweep of the rectangle `(centre x, centre y, width, height)` in the plane square to
/// `z` at the origin along `segs` from there (heading `z`, the frame's normal `x`), placed
/// by `place`.
fn swept(segs: &[Seg], rect: [f64; 4], place: &Place) -> Brep {
    let doc = Document::default();
    let (mut p, mut t, mut n) = ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut pieces = Vec::new();
    for &s in segs {
        let m = cross(t, n);
        match s {
            Seg::Line(l) => {
                let q = add(p, mul(t, l));
                pieces.push(Piece::Line {
                    from: place.point(p),
                    to: place.point(q),
                });
                p = q;
            }
            Seg::Arc(r, angle, roll) => {
                let d = add(mul(n, fmath::cos(roll)), mul(m, fmath::sin(roll)));
                let c = add(p, mul(d, r));
                let a = unit(cross(t, d));
                pieces.push(Piece::Arc {
                    centre: place.point(c),
                    axis: place.unit(a).normalized().unwrap(),
                    start: place.point(p),
                    angle,
                });
                p = add(c, turned(sub(p, c), a, angle));
                t = unit(turned(t, a, angle));
                n = unit(turned(n, a, angle));
            }
        }
    }
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let frame = Frame::new(
        place.point([0.0; 3]),
        place.unit([0.0, 0.0, 1.0]),
        place.unit([1.0, 0.0, 0.0]),
    )
    .unwrap();
    let [cx, cy, w, h] = rect;
    let q = [
        [cx - w / 2.0, cy - h / 2.0],
        [cx + w / 2.0, cy - h / 2.0],
        [cx + w / 2.0, cy + h / 2.0],
        [cx - w / 2.0, cy + h / 2.0],
    ];
    let sides = (0..4)
        .map(|i| {
            let (a, b) = (q[i], q[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    sweep(
        &region,
        &frame,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Swept in both frames: a Solid with no findings in the Full check, `faces` faces and the
/// pin's `want` volume (to 1e-9).
fn builds(segs: &[Seg], rect: [f64; 4], faces: usize, want: f64) {
    for far in [false, true] {
        let b = swept(segs, rect, &Place { far });
        let found = scx_check::check(
            &b,
            &mut PlainCx::new().cx(&Document::default()),
            scx_check::Scope::Full,
        )
        .unwrap();
        assert_eq!(found.class, scx_check::Class::Solid, "far {far}");
        assert!(found.list.is_empty(), "far {far}: {:?}", found.list);
        assert_eq!(b.faces().count(), faces, "far {far}");
        let v = volume(&b);
        assert!((v - want).abs() <= 1e-9 * want, "far {far}: {v} vs {want}");
    }
}

/// Seed 5 case 79: two bends in a row after a line and a bend; the corner join's cones
/// meet along the profile's line alone inside their extents (the pin: 120.37975386294, 31
/// faces).
#[test]
fn two_rolled_bends_in_a_row_join_along_the_profile_line() {
    builds(
        &[
            Seg::Line(8.78281220429866),
            Seg::Arc(7.560130513063822, 0.37896791384715844, 0.1156319058941984),
            Seg::Line(0.44059609526188026),
            Seg::Arc(4.603173522406343, 0.4975244363324602, 2.1142281313852824),
            Seg::Arc(4.856286005116729, 1.294145105005098, 4.702115586581018),
            Seg::Line(9.064227848443455),
        ],
        [
            -3.7894061849713854,
            -4.070074800589218,
            0.5398375043670929,
            8.314100074797828,
        ],
        31,
        120.379_753_862_94,
    );
}

/// Seed 4 case 188: three bends in a row; a joint's cones also cross along the rest of
/// their quartic (a conic through the profile's line) inside both extents (the pin:
/// 743.5502751802, 28 faces, drawn; the pin refuses the moved frame, "no radial").
#[test]
fn three_rolled_bends_in_a_row_join_where_their_cones_also_cross() {
    builds(
        &[
            Seg::Line(0.8350703155490276),
            Seg::Arc(3.5515283972728557, 0.7336140527684816, 1.924571492171451),
            Seg::Arc(9.184727005899411, 1.3931021740147844, 5.977125075125134),
            Seg::Arc(7.10309000684564, 2.427349763361306, 3.41022915391481),
            Seg::Line(5.943807737580337),
        ],
        [
            1.6206457722971193,
            5.919807443895037,
            2.5647050861857705,
            6.533586740668403,
        ],
        28,
        743.550_275_180_2,
    );
}
