// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-forms/src/form_limit.rs` (pin a04dce878a, #32523), which has no upstream.
// Changes: the pin's inline tests over scx's `Cage` (creases and corners as lists, the rounding
// bound passed beside the cage) and `Incidence`, with `Point3` places.
//! The pin's tests of the limit surface's cells.

use super::*;
use crate::cage::{Primitive, build};
use scx_num::fmath;

/// A cage of a primitive, its points moved a little so nothing is symmetric.
fn cage(primitive: Primitive, spans: usize) -> Cage {
    let made = build(primitive, [20.0; 3], [spans; 3], [0.0; 2], &[]).unwrap();
    let points = made
        .points
        .iter()
        .enumerate()
        .map(|(i, &p)| p + Vec3::new(0.31, -0.17, 0.23) * ((i * 7 % 5) as f64 - 2.0))
        .collect();
    Cage::new(points, made.faces)
}

/// A flat 4 x 4 grid of faces, 8 mm across.
fn flat() -> Cage {
    Cage::from(build(Primitive::Plane, [8.0; 3], [4; 3], [0.0; 2], &[]).unwrap())
}

/// Cages with valences 3, 4 and 5, a sharp crease, semi-sharp creases, a sharp and a
/// semi-sharp vertex, and a boundary.
fn cages() -> Vec<Cage> {
    let mut creased = cage(Primitive::Box, 2);
    let edges: Vec<[usize; 2]> = creased
        .incidence()
        .unwrap()
        .lookup
        .keys()
        .copied()
        .collect();
    for (edge, sharpness) in [(edges[0], 10.0), (edges[5], 1.5), (edges[9], 0.4)] {
        creased.creases.push(Crease { edge, sharpness });
    }
    for (vertex, sharpness) in [(3, 10.0), (7, 0.7)] {
        creased.corners.push(Corner { vertex, sharpness });
    }
    // a fan of five quads: one vertex of valence 5, the rest on the boundary
    let mut fan = Cage::default();
    fan.points.push(Point3::new(0.0, 0.0, 3.0));
    for k in 0..10 {
        let a = std::f64::consts::TAU * f64::from(k) / 10.0;
        let r = if k % 2 == 0 { 10.0 } else { 14.0 };
        fan.points.push(Point3::new(
            r * fmath::cos(a),
            r * fmath::sin(a),
            0.5 * f64::from(k % 3),
        ));
    }
    for k in 0..5 {
        fan.faces
            .push(vec![0, 1 + 2 * k, 2 + 2 * k, 1 + (2 * k + 2) % 10]);
    }
    vec![
        cage(Primitive::Box, 1),
        cage(Primitive::Quadball, 3),
        cage(Primitive::Plane, 4),
        creased,
        fan,
    ]
}

/// The cells of `cage` after `rounds` of splitting every cell, with their places.
fn cells(cage: &Cage, rounds: usize) -> Vec<(Place, Cell)> {
    let inc = cage.incidence().unwrap();
    let mut out: Vec<(Place, Cell)> = (0..cage.faces.len())
        .map(|face| {
            let place = Place {
                face,
                cuts: Vec::new(),
            };
            (place, Cell::of_face(cage, 0.0, &inc, face).unwrap())
        })
        .collect();
    for _ in 0..rounds {
        out = out
            .into_iter()
            .flat_map(|(place, cell)| {
                cell.split(1e-9).unwrap().into_iter().map(move |(cut, c)| {
                    let mut cuts = place.cuts.clone();
                    cuts.push(cut);
                    (
                        Place {
                            face: place.face,
                            cuts,
                        },
                        c,
                    )
                })
            })
            .collect();
    }
    out
}

/// Whether `x` is in the hull of `points` as far as 13 pairs of directions can tell.
fn in_hull(x: Point3, points: &[Point3], slack: f64) -> bool {
    (-1..=1)
        .flat_map(|a| (-1..=1).flat_map(move |b| (-1..=1).map(move |c| (a, b, c))))
        .all(|(a, b, c)| {
            let u = Vec3::new(f64::from(a), f64::from(b), f64::from(c));
            let most = points
                .iter()
                .map(|p| p.to_vec().dot(u))
                .fold(f64::NEG_INFINITY, f64::max);
            x.to_vec().dot(u) <= most + slack
        })
}

/// The faces of `cage` whose cell is one patch.
fn patch_faces(cage: &Cage) -> Vec<usize> {
    cells(cage, 0)
        .into_iter()
        .filter(|(_, c)| matches!(c.shape, Shape::Patch(_)))
        .map(|(place, _)| place.face)
        .collect()
}

#[test]
fn a_cell_encloses_every_cell_it_splits_into() {
    for cage in cages() {
        for (_, cell) in cells(&cage, 2) {
            for (_, child) in cell.split(1e-9).unwrap() {
                for (_, grandchild) in child.split(1e-9).unwrap() {
                    let x = grandchild.centre().unwrap();
                    assert!(in_hull(x, child.points(), 1e-9), "{x:?}");
                    assert!(in_hull(x, cell.points(), 1e-9), "{x:?}");
                }
                assert!(child.error > cell.error && child.error < 1e-10);
            }
        }
    }
}

#[test]
fn the_middle_of_a_cell_is_the_limit_of_the_whole_cage_refined() {
    // A face's own vertex after one step is in the middle of the face, and its position
    // after many steps of the whole cage is the limit: no ring, no patch, no limit mask.
    for mut cage in cages() {
        let inc = cage.incidence().unwrap();
        let faces = cage.faces.len();
        let expected: Vec<Point3> = (0..faces)
            .map(|f| {
                let cell = Cell::of_face(&cage, 0.0, &inc, f).unwrap();
                cell.centre().unwrap()
            })
            .collect();
        let first = cage.points.len() + inc.edges.len();
        for _ in 0..6 {
            cage = cage.refine().unwrap();
        }
        for (f, x) in expected.into_iter().enumerate() {
            // six steps leave the vertex within the size of a face of 20 / 64 mm, squared
            let near = cage.points[first + f];
            assert!(x.distance(near) < 5e-3, "face {f}: {x:?} {near:?}");
        }
    }
}

#[test]
fn a_place_is_the_same_mean_of_the_controls_as_its_cells_middle() {
    for cage in cages() {
        let inc = cage.incidence().unwrap();
        let mut weights = Weights::new(&cage, &inc);
        for (place, cell) in cells(&cage, 4).into_iter().step_by(3) {
            let row = weights.of(&place).unwrap();
            let sum: f64 = row.iter().map(|r| r.1).sum();
            assert!((sum - 1.0).abs() < 1e-12 && row.iter().all(|r| r.1 > -1e-15));
            let x = row
                .iter()
                .fold(Vec3::ZERO, |x, &(id, w)| x + cage.points[id].to_vec() * w)
                .to_point();
            let middle = cell.centre().unwrap();
            assert!(x.distance(middle) < 1e-11, "{place:?}: {x:?} {middle:?}");
        }
    }
}

#[test]
#[expect(
    clippy::cast_possible_truncation,
    reason = "exact whole numbers below 2^127"
)]
#[expect(
    clippy::cast_precision_loss,
    reason = "a difference far below 2^53 units"
)]
fn a_turned_cage_far_from_the_origin_is_within_its_bound() {
    // Exact in units of 2^-92: points of up to 2^10 mm in steps of 2^-40, axes in steps of
    // 2^-52 and origins of up to 2^20 mm in steps of 2^-32 all make whole numbers below 2^127.
    let two = |n: i32| fmath::powi(2.0, n);
    let exact = |x: f64, steps: i32| (x * two(steps)) as i128;
    let stepped = |p: [f64; 3], steps: i32| p.map(|x| (x * two(steps)).round() / two(steps));
    let mut worst = 0.0_f64;
    for turn in 1..=40 {
        let (s, c) = fmath::sin_cos(0.37 * f64::from(turn));
        let (t, d) = fmath::sin_cos(1.13 * f64::from(turn));
        let axes = [[c, s, 0.0], [-s * d, c * d, t], [s * t, -c * t, d]]
            .map(|axis| Vec3::from_array(stepped(axis, 52)));
        let points: Vec<Point3> = (1..=50)
            .map(|i| {
                let f = f64::from(i * turn);
                let p = [fmath::sin(f), fmath::cos(2.3 * f), fmath::sin(0.7 * f)];
                Point3::from_array(stepped(p.map(|x| x * 900.0), 40))
            })
            .collect();
        for far in [0.0, 1.0, 1e3, 1e6] {
            let origin = Point3::from_array(stepped([s * far, -d * far, c * t * far], 32));
            let cage = Cage::new(points.clone(), Vec::new());
            let (placed, error) = cage.placed(0.0, origin, axes);
            for (p, q) in points.iter().zip(&placed.points) {
                for at in 0..3 {
                    let mut off = exact(q.to_array()[at], 92) - exact(origin.to_array()[at], 92);
                    for (x, axis) in p.to_array().into_iter().zip(axes) {
                        off -= exact(x, 40) * exact(axis.to_array()[at], 52);
                    }
                    let off = off.abs() as f64 / two(92);
                    assert!(off <= error, "{turn} {far}: {off} {error}");
                    worst = worst.max(off / error);
                }
            }
        }
    }
    // and the bound is not far above what is rounded
    assert!(worst > 0.05, "{worst}");
}

#[test]
fn a_placed_cage_goes_along_its_axes_and_keeps_its_error() {
    let cage = Cage::new(vec![Point3::new(1.0, 2.0, 3.0)], Vec::new());
    // its X, Y and Z run along Y, Z and X
    let axes = [Vec3::Y, Vec3::Z, Vec3::X];
    let (placed, error) = cage.placed(0.5, Point3::new(10.0, 20.0, 30.0), axes);
    assert_eq!(placed.points, [Point3::new(13.0, 21.0, 32.0)]);
    assert!(error >= 0.5, "{error}");
}

#[test]
fn a_flat_grid_is_flat_and_hostile_cages_are_refused() {
    let mut cage = flat();
    assert_eq!(
        patch_faces(&cage).len(),
        4,
        "the inner 2 x 2 faces have no boundary corner"
    );
    assert!(cells(&cage, 3).iter().all(|(_, c)| c.bend() < 1e-12));
    let inc = cage.incidence().unwrap();
    assert!(Cell::of_face(&cage, 0.0, &inc, 99).is_err());
    assert!(Cell::of_face(&cage, f64::NAN, &inc, 0).is_err());
    cage.faces[0][0] = 10_000;
    assert!(cage.incidence().is_err());
    cage.faces[0][0] = 0;
    cage.points[0] = Point3::new(f64::NAN, 0.0, 0.0);
    assert!(cage.incidence().is_err());
}

/// A sharpness that is no number is neither sharp nor smooth: the cage is refused before a
/// cell takes its face for a smooth patch. None and the ends of the range are taken.
#[test]
fn a_crease_whose_sharpness_is_out_of_range_is_refused() {
    let cage = flat();
    let inner = patch_faces(&cage)[0];
    let (a, b) = (cage.faces[inner][0], cage.faces[inner][1]);
    for sharpness in [f64::NAN, f64::INFINITY, -0.5, 10.5] {
        let mut pointed = cage.clone();
        pointed.corners.push(Corner {
            vertex: a,
            sharpness,
        });
        assert!(pointed.incidence().is_err(), "vertex {sharpness}");
        let mut creased = cage.clone();
        creased.creases.push(Crease {
            edge: [a, b],
            sharpness,
        });
        assert!(creased.incidence().is_err(), "edge {sharpness}");
    }
    for sharpness in [0.0, 10.0] {
        let mut taken = cage.clone();
        taken.corners.push(Corner {
            vertex: a,
            sharpness,
        });
        taken.creases.push(Crease {
            edge: [a, b],
            sharpness,
        });
        assert!(taken.incidence().is_ok(), "{sharpness}");
    }
}

/// An incidence can be older than its cage. A corner whose sharpness is no number since it was
/// made is refused where a face's patch is chosen, as a step of the cage refuses it, for a cell
/// and for a place's weights; another face's patch does not read it.
#[test]
fn a_sharpness_changed_after_the_links_is_asked_again() {
    let mut cage = flat();
    let inc = cage.incidence().unwrap();
    let patches = patch_faces(&cage);
    let (inner, other) = (patches[0], patches[3]);
    // (the four inner faces share one point; this corner is the first one's alone)
    let corner = cage.faces[inner]
        .iter()
        .copied()
        .find(|v| !cage.faces[other].contains(v))
        .unwrap();
    let place = |face: usize| Place {
        face,
        cuts: Vec::new(),
    };
    cage.corners.push(Corner {
        vertex: corner,
        sharpness: f64::NAN,
    });
    assert!(cage.refine_with(&inc).is_err());
    assert!(Cell::of_face(&cage, 0.0, &inc, inner).is_err());
    assert!(Weights::new(&cage, &inc).of(&place(inner)).is_err());
    assert!(Cell::of_face(&cage, 0.0, &inc, other).is_ok());
    cage.corners[0].sharpness = 0.0;
    assert!(Cell::of_face(&cage, 0.0, &inc, inner).is_ok());
    assert!(Weights::new(&cage, &inc).of(&place(inner)).is_ok());
}

/// A cubic's halves by hand, and points near the largest number: their means are the points,
/// where adding two of them first would be infinite.
#[test]
fn a_cubics_halves_are_its_means_and_stay_finite() {
    let v = Point3::new;
    let (low, high) = halve(
        v(0.0, 0.0, 0.0),
        v(4.0, 0.0, 0.0),
        v(8.0, 8.0, 0.0),
        v(0.0, 8.0, 8.0),
    );
    // ab (2,0,0), bc (6,4,0), cd (4,8,4); abc (4,2,0), bcd (5,6,2); the middle (4.5,4,1)
    let middle = v(4.5, 4.0, 1.0);
    assert_eq!(
        low,
        [v(0.0, 0.0, 0.0), v(2.0, 0.0, 0.0), v(4.0, 2.0, 0.0), middle]
    );
    assert_eq!(
        high,
        [middle, v(5.0, 6.0, 2.0), v(4.0, 8.0, 4.0), v(0.0, 8.0, 8.0)]
    );
    let far = v(0.75 * f64::MAX, 0.75 * f64::MAX, -0.75 * f64::MAX);
    let (low, high) = halve(far, far, far, far);
    assert_eq!((low, high), ([far; 4], [far; 4]));
}

/// The fan's first quad has four children: a fifth corner is no place of it (it was the next
/// face's first child). A patch has no corners, a ring no halves, and no corner follows a
/// half.
#[test]
fn a_cut_its_cell_does_not_have_is_refused() {
    let all = cages();
    let fan = all.last().unwrap();
    let inc = fan.incidence().unwrap();
    let mut weights = Weights::new(fan, &inc);
    let place = |face: usize, cuts: &[Cut]| Place {
        face,
        cuts: cuts.to_vec(),
    };
    assert!(matches!(
        Cell::of_face(fan, 0.0, &inc, 0).unwrap().shape,
        Shape::Ring(_)
    ));
    for corner in 0..4 {
        assert!(weights.of(&place(0, &[Cut::Corner(corner)])).is_ok());
    }
    assert!(weights.of(&place(0, &[Cut::Corner(4)])).is_err());
    assert!(
        weights
            .of(&place(0, &[Cut::Corner(0), Cut::Corner(4)]))
            .is_err()
    );
    assert!(weights.of(&place(0, &[Cut::U(false)])).is_err());
    assert!(weights.of(&place(0, &[Cut::V(true)])).is_err());
    assert!(weights.of(&place(99, &[])).is_err());

    let cage = flat();
    let inc = cage.incidence().unwrap();
    let inner = patch_faces(&cage)[0];
    let mut weights = Weights::new(&cage, &inc);
    assert!(
        weights
            .of(&place(inner, &[Cut::U(true), Cut::V(false)]))
            .is_ok()
    );
    assert!(weights.of(&place(inner, &[Cut::Corner(0)])).is_err());
    assert!(
        weights
            .of(&place(inner, &[Cut::U(true), Cut::Corner(0)]))
            .is_err()
    );
}

/// The weights of a place in a ring ask before each pass over the ring, and end with what
/// the asking answers. The fan's ring has 11 points: four passes for its first step alone.
#[test]
fn the_weights_of_a_ring_ask_between_their_passes() {
    let all = cages();
    let fan = all.last().unwrap();
    let inc = fan.incidence().unwrap();
    let place = Place {
        face: 0,
        cuts: vec![Cut::Corner(0)],
    };
    let mut asked = 0_usize;
    let whole = Weights::new(fan, &inc)
        .of_watched(&place, || {
            asked += 1;
            Ok::<(), CageError>(())
        })
        .unwrap();
    assert_eq!(whole, Weights::new(fan, &inc).of(&place).unwrap());
    let passes = asked;
    assert!(passes >= 4, "{passes}");
    for stop in 1..=passes {
        let mut asked = 0_usize;
        let stopped = Weights::new(fan, &inc).of_watched(&place, || {
            asked += 1;
            if asked == stop {
                return Err(bad("stopped here"));
            }
            Ok(())
        });
        let message = format!("{:?}", stopped.unwrap_err());
        assert!(message.contains("stopped here"), "{stop}: {message}");
        assert_eq!(asked, stop);
    }
}

/// The incidence's rings, moved faces and parts on the flat grid: a corner face's ring is the
/// 2 x 2 block at that corner, a middle control moves the faces of the two rings around it,
/// and two faces with none between them are two parts.
#[test]
fn an_incidence_reads_rings_moved_faces_and_parts() {
    let cage = flat();
    let inc = cage.incidence().unwrap();
    // face 0 is the corner face of the 4 x 4 grid: its ring is the 2 x 2 block of 9 controls
    let ring = inc.ring_points(&cage, &[0]);
    assert_eq!(ring.len(), 9, "{ring:?}");
    let corner = cage.faces[0]
        .iter()
        .copied()
        .find(|&v| inc.around[v].len() == 1)
        .unwrap();
    // the grid's corner control is in the rings of the 2 x 2 block's faces only
    assert_eq!(inc.moved_faces(&cage, &BTreeSet::from([corner])).len(), 4);
    assert_eq!(inc.parts(&[0, 15]).len(), 2);
    let row: Vec<usize> = (0..16)
        .filter(|&f| cage.faces[f].iter().any(|v| cage.faces[0].contains(v)))
        .collect();
    assert_eq!(inc.parts(&row).len(), 1, "{row:?}");
}
