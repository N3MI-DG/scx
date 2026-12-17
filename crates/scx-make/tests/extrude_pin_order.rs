// Written for solidcorex. Apache-2.0.
//! Extrusions number their faces, edges and vertices as the pin numbers its own (PF4826): a
//! design saved on the pin that picks a face, edge or vertex of an extrusion by index finds
//! the same one here. Every expectation is the pin's, read by a pin probe of SolidCraft's
//! `kernel::extrude` (and `extrude_whole_sides` for a side drawn in two lines), each profile
//! extruded from 0 to 30: face by face the cap (`T`, `B`) or a wall by the middle of its
//! corners, edge by edge its two ends in the pin's direction, vertex by vertex its point.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude_joined};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

/// A face: the top or bottom cap, or a wall by the middle of its corners in plan.
#[derive(Debug, PartialEq)]
enum Is {
    T,
    B,
    W(f64, f64),
}
use Is::{B, T, W};

/// What the pin makes of one profile.
struct Pin {
    faces: &'static [Is],
    vertices: &'static [[f64; 3]],
    /// Each edge's start and end, by vertex.
    edges: &'static [[usize; 2]],
}

fn round(v: f64) -> f64 {
    (v * 1e3).round() / 1e3 + 0.0
}

fn p(q: Point3) -> [f64; 3] {
    [q.x, q.y, q.z].map(round)
}

fn pt((x, y): (f64, f64)) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(pt(a), pt(b))
}

/// The counter-clockwise arc about `c` from `a` to `b`.
fn arc(c: (f64, f64), a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::arc(pt(c), pt(a), pt(b), Sense::Forward)
}

fn circle(c: (f64, f64), r: f64) -> Segment {
    Segment::circle(pt(c), r, Sense::Forward)
}

fn poly(corners: &[(f64, f64)]) -> Vec<Segment> {
    corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| line(a, b))
        .collect()
}

fn made(loops: Vec<Vec<Segment>>) -> Brep {
    made_joined(loops, &[])
}

/// [`made`] with the segments `joins` names on the curve before them ([`extrude_joined`]).
fn made_joined(mut loops: Vec<Vec<Segment>>, joins: &[Vec<bool>]) -> Brep {
    let d = Document::default();
    let outer = loops.remove(0);
    let r = Region::new(outer, loops, d.resolution()).unwrap();
    extrude_joined(
        &r,
        joins,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn faces(b: &Brep) -> Vec<Is> {
    b.faces()
        .map(|f| {
            let mut corners: Vec<[f64; 3]> = Vec::new();
            for l in f.loops() {
                for u in l.uses() {
                    let q = p(u.start().point());
                    if !corners.contains(&q) {
                        corners.push(q);
                    }
                }
            }
            let n = corners.len() as f64;
            if corners.iter().all(|q| q[2] == 30.0) {
                T
            } else if corners.iter().all(|q| q[2] == 0.0) {
                B
            } else {
                W(
                    round(corners.iter().map(|q| q[0]).sum::<f64>() / n),
                    round(corners.iter().map(|q| q[1]).sum::<f64>() / n),
                )
            }
        })
        .collect()
}

fn check(b: &Brep, pin: &Pin) {
    assert_eq!(faces(b), pin.faces);
    let vertices: Vec<[f64; 3]> = b.vertices().map(|v| p(v.point())).collect();
    assert_eq!(vertices, pin.vertices);
    let edges: Vec<[[f64; 3]; 2]> = b
        .edges()
        .map(|e| [p(e.start().point()), p(e.end().point())])
        .collect();
    let want: Vec<[[f64; 3]; 2]> = pin
        .edges
        .iter()
        .map(|&[a, z]| [pin.vertices[a], pin.vertices[z]])
        .collect();
    assert_eq!(edges, want);
}

/// The box's order: the top, the sides `+y, -x, -y, +x`, the bottom.
#[test]
fn a_rectangle_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![poly(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 20.0),
            (0.0, 20.0),
        ])]),
        &Pin {
            faces: &[T, W(5.0, 20.0), W(0.0, 10.0), W(5.0, 0.0), W(10.0, 10.0), B],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [10.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 3],
                [4, 5],
                [5, 0],
                [5, 6],
                [6, 1],
                [6, 7],
                [7, 2],
                [7, 4],
            ],
        },
    );
}

/// Given clockwise: numbered as the region runs it, counter-clockwise, its rims along it.
#[test]
fn a_clockwise_rectangle_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![poly(&[
            (0.0, 0.0),
            (0.0, 20.0),
            (10.0, 20.0),
            (10.0, 0.0),
        ])]),
        &Pin {
            faces: &[T, W(5.0, 20.0), W(0.0, 10.0), W(5.0, 0.0), W(10.0, 10.0), B],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [10.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 3],
                [4, 5],
                [5, 0],
                [5, 6],
                [6, 1],
                [6, 7],
                [7, 2],
                [7, 4],
            ],
        },
    );
}

/// Started at another corner: the sides follow the given start.
#[test]
fn a_rectangle_from_another_corner_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![poly(&[
            (10.0, 20.0),
            (0.0, 20.0),
            (0.0, 0.0),
            (10.0, 0.0),
        ])]),
        &Pin {
            faces: &[T, W(5.0, 0.0), W(10.0, 10.0), W(5.0, 20.0), W(0.0, 10.0), B],
            vertices: &[
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
                [10.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 3],
                [4, 5],
                [5, 0],
                [5, 6],
                [6, 1],
                [6, 7],
                [7, 2],
                [7, 4],
            ],
        },
    );
}

/// A hole's walls come between the top and the bottom, the outer walls after the bottom.
#[test]
fn a_rectangle_with_a_square_hole_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![
            poly(&[(0.0, 0.0), (10.0, 0.0), (10.0, 20.0), (0.0, 20.0)]),
            poly(&[(3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0)]),
        ]),
        &Pin {
            faces: &[
                T,
                W(7.0, 5.0),
                W(5.0, 3.0),
                W(3.0, 5.0),
                W(5.0, 7.0),
                B,
                W(5.0, 0.0),
                W(10.0, 10.0),
                W(5.0, 20.0),
                W(0.0, 10.0),
            ],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [7.0, 3.0, 30.0],
                [3.0, 3.0, 30.0],
                [3.0, 7.0, 30.0],
                [7.0, 7.0, 30.0],
                [7.0, 7.0, 0.0],
                [7.0, 3.0, 0.0],
                [3.0, 3.0, 0.0],
                [3.0, 7.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [10.0, 20.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 5],
                [5, 6],
                [6, 7],
                [7, 4],
                [8, 7],
                [8, 9],
                [9, 4],
                [9, 10],
                [10, 5],
                [10, 11],
                [11, 6],
                [11, 8],
                [12, 13],
                [14, 12],
                [15, 14],
                [13, 15],
                [13, 1],
                [15, 2],
                [14, 3],
                [12, 0],
            ],
        },
    );
}

#[test]
fn an_l_given_clockwise_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![poly(&[
            (0.0, 0.0),
            (0.0, 20.0),
            (5.0, 20.0),
            (5.0, 5.0),
            (20.0, 5.0),
            (20.0, 0.0),
        ])]),
        &Pin {
            faces: &[
                T,
                W(2.5, 20.0),
                W(0.0, 10.0),
                W(10.0, 0.0),
                W(20.0, 2.5),
                W(12.5, 5.0),
                W(5.0, 12.5),
                B,
            ],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [20.0, 0.0, 30.0],
                [20.0, 5.0, 30.0],
                [5.0, 5.0, 30.0],
                [5.0, 20.0, 30.0],
                [5.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [20.0, 0.0, 0.0],
                [20.0, 5.0, 0.0],
                [5.0, 5.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 4],
                [4, 5],
                [5, 0],
                [6, 5],
                [6, 7],
                [7, 0],
                [7, 8],
                [8, 1],
                [8, 9],
                [9, 2],
                [9, 10],
                [10, 3],
                [10, 11],
                [11, 4],
                [11, 6],
            ],
        },
    );
}

#[test]
fn a_triangle_with_a_square_hole_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![
            poly(&[(0.0, 0.0), (20.0, 0.0), (0.0, 20.0)]),
            poly(&[(2.0, 2.0), (6.0, 2.0), (6.0, 6.0), (2.0, 6.0)]),
        ]),
        &Pin {
            faces: &[
                T,
                W(6.0, 4.0),
                W(4.0, 2.0),
                W(2.0, 4.0),
                W(4.0, 6.0),
                B,
                W(10.0, 0.0),
                W(10.0, 10.0),
                W(0.0, 10.0),
            ],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [20.0, 0.0, 30.0],
                [6.0, 2.0, 30.0],
                [2.0, 2.0, 30.0],
                [2.0, 6.0, 30.0],
                [6.0, 6.0, 30.0],
                [6.0, 6.0, 0.0],
                [6.0, 2.0, 0.0],
                [2.0, 2.0, 0.0],
                [2.0, 6.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [20.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 0],
                [3, 4],
                [4, 5],
                [5, 6],
                [6, 3],
                [7, 6],
                [7, 8],
                [8, 3],
                [8, 9],
                [9, 4],
                [9, 10],
                [10, 5],
                [10, 7],
                [11, 12],
                [13, 11],
                [12, 13],
                [12, 1],
                [13, 2],
                [11, 0],
            ],
        },
    );
}

/// Lines and counter-clockwise arcs: numbered as lines are.
#[test]
fn a_slot_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![vec![
            line((0.0, 0.0), (10.0, 0.0)),
            arc((10.0, 5.0), (10.0, 0.0), (10.0, 10.0)),
            line((10.0, 10.0), (0.0, 10.0)),
            arc((0.0, 5.0), (0.0, 10.0), (0.0, 0.0)),
        ]]),
        &Pin {
            faces: &[T, W(5.0, 10.0), W(0.0, 5.0), W(5.0, 0.0), W(10.0, 5.0), B],
            vertices: &[
                [0.0, 10.0, 30.0],
                [0.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 10.0, 30.0],
                [10.0, 10.0, 0.0],
                [0.0, 10.0, 0.0],
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 3],
                [4, 5],
                [5, 0],
                [5, 6],
                [6, 1],
                [6, 7],
                [7, 2],
                [7, 4],
            ],
        },
    );
}

#[test]
fn a_filleted_corner_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![vec![
            line((0.0, 0.0), (7.0, 0.0)),
            arc((7.0, 3.0), (7.0, 0.0), (10.0, 3.0)),
            line((10.0, 3.0), (10.0, 20.0)),
            line((10.0, 20.0), (0.0, 20.0)),
            line((0.0, 20.0), (0.0, 0.0)),
        ]]),
        &Pin {
            faces: &[
                T,
                W(5.0, 20.0),
                W(0.0, 10.0),
                W(3.5, 0.0),
                W(8.5, 1.5),
                W(10.0, 11.5),
                B,
            ],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [7.0, 0.0, 30.0],
                [10.0, 3.0, 30.0],
                [10.0, 20.0, 30.0],
                [10.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [7.0, 0.0, 0.0],
                [10.0, 3.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 4],
                [4, 0],
                [5, 4],
                [5, 6],
                [6, 0],
                [6, 7],
                [7, 1],
                [7, 8],
                [8, 2],
                [8, 9],
                [9, 3],
                [9, 5],
            ],
        },
    );
}

#[test]
fn a_rectangle_with_a_round_hole_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![
            poly(&[(0.0, 0.0), (10.0, 0.0), (10.0, 20.0), (0.0, 20.0)]),
            vec![circle((5.0, 10.0), 2.0)],
        ]),
        &Pin {
            faces: &[
                T,
                W(7.0, 10.0),
                B,
                W(5.0, 0.0),
                W(10.0, 10.0),
                W(5.0, 20.0),
                W(0.0, 10.0),
            ],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [7.0, 10.0, 30.0],
                [7.0, 10.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [10.0, 20.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 4],
                [5, 4],
                [5, 5],
                [6, 7],
                [8, 6],
                [9, 8],
                [7, 9],
                [7, 1],
                [9, 2],
                [8, 3],
                [6, 0],
            ],
        },
    );
}

/// An outer circle is one run with one wall, its seam at its start.
#[test]
fn a_disc_with_a_square_hole_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![
            vec![circle((0.0, 0.0), 10.0)],
            poly(&[(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]),
        ]),
        &Pin {
            faces: &[
                T,
                W(2.0, 0.0),
                W(0.0, -2.0),
                W(-2.0, 0.0),
                W(0.0, 2.0),
                B,
                W(10.0, 0.0),
            ],
            vertices: &[
                [10.0, 0.0, 30.0],
                [2.0, -2.0, 30.0],
                [-2.0, -2.0, 30.0],
                [-2.0, 2.0, 30.0],
                [2.0, 2.0, 30.0],
                [2.0, 2.0, 0.0],
                [2.0, -2.0, 0.0],
                [-2.0, -2.0, 0.0],
                [-2.0, 2.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 0],
                [1, 2],
                [2, 3],
                [3, 4],
                [4, 1],
                [5, 4],
                [5, 6],
                [6, 1],
                [6, 7],
                [7, 2],
                [7, 8],
                [8, 3],
                [8, 5],
                [9, 9],
                [9, 0],
            ],
        },
    );
}

/// Two lines that carry on straight, joined, are one side, as the pin's Extrude
/// (`extrude_whole_sides`) joins them.
#[test]
fn a_side_drawn_in_two_lines_joined_is_numbered_as_the_pin_numbers_it() {
    check(
        &made_joined(
            vec![poly(&[
                (0.0, 0.0),
                (5.0, 0.0),
                (10.0, 0.0),
                (10.0, 20.0),
                (0.0, 20.0),
            ])],
            &[vec![false, true, false, false, false]],
        ),
        &Pin {
            faces: &[T, W(5.0, 20.0), W(0.0, 10.0), W(5.0, 0.0), W(10.0, 10.0), B],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [10.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 0],
                [4, 3],
                [4, 5],
                [5, 0],
                [5, 6],
                [6, 1],
                [6, 7],
                [7, 2],
                [7, 4],
            ],
        },
    );
}

/// The cylinder's order: the wall, the top, the bottom; the seam, the bottom rim, the top rim.
#[test]
fn a_lone_circle_is_numbered_as_the_pin_numbers_a_cylinder() {
    check(
        &made(vec![vec![circle((0.0, 0.0), 5.0)]]),
        &Pin {
            faces: &[W(5.0, 0.0), T, B],
            vertices: &[[5.0, 0.0, 0.0], [5.0, 0.0, 30.0]],
            edges: &[[0, 1], [0, 0], [1, 1]],
        },
    );
}

/// Not joined, the two lines are two sides, as the pin's `kernel::extrude` keeps them.
#[test]
fn a_side_drawn_in_two_lines_is_numbered_as_the_pin_numbers_it() {
    check(
        &made(vec![poly(&[
            (0.0, 0.0),
            (5.0, 0.0),
            (10.0, 0.0),
            (10.0, 20.0),
            (0.0, 20.0),
        ])]),
        &Pin {
            faces: &[
                T,
                W(5.0, 20.0),
                W(0.0, 10.0),
                W(2.5, 0.0),
                W(7.5, 0.0),
                W(10.0, 10.0),
                B,
            ],
            vertices: &[
                [0.0, 20.0, 30.0],
                [0.0, 0.0, 30.0],
                [5.0, 0.0, 30.0],
                [10.0, 0.0, 30.0],
                [10.0, 20.0, 30.0],
                [10.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0, 0.0, 0.0],
                [5.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
            ],
            edges: &[
                [0, 1],
                [1, 2],
                [2, 3],
                [3, 4],
                [4, 0],
                [5, 4],
                [5, 6],
                [6, 0],
                [6, 7],
                [7, 1],
                [7, 8],
                [8, 2],
                [8, 9],
                [9, 3],
                [9, 5],
            ],
        },
    );
}
