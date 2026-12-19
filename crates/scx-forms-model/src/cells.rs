// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-forms/src/form_limit.rs` (pin a04dce878a, #32523), which has no upstream.
// Changes: the pin's `ControlCage` is scx's [`Cage`] with the bound on its coordinates' rounding
// passed beside it (`error`), and its `Links` are [`Incidence`] (with the faces at each control,
// `around`). A ring's creases are read from the incidence's edges, so an edge's sharpness is the
// incidence's own everywhere (the pin reads it from the links for a patch and from the cage for a
// ring). Places are `Point3`; the pin's `InvalidInput { operation: "Form limit surface", .. }` is
// `CageError::Invalid { op: "cage::cells", .. }` with the pin's reasons, and a cage past the
// step's caps is `CageError::TooLarge`. A place's weights take the caller's error type for the
// cancel check (`of_watched`). The cubic halving is the pin kernel's `eval::query::halves` for
// four points (scx has no copy at this layer: `scx_surface` halves homogeneous nets and adds
// before halving; `scx_algo` halves scalar Bernstein functions).
//! The limit surface of an editable Catmull–Clark cage as cells that enclose it: what a proof
//! about the whole surface (its clearance from a body) is made on.
//!
//! **A face's ring encloses its surface.** Every rule of [`step_points`] is a weighted mean with
//! weights that are not negative and add up to 1: a face's centroid; an edge point, smooth, on a
//! boundary or a semi-sharp blend of the two; a vertex point on a crease, at a corner, a blend of
//! two rules, or smooth (for valence 2 the term `p (n - 3)` is cancelled by the midpoints, which
//! hold `p`). Every vertex of a child face's ring (the faces that touch it) is made from vertices
//! of its parent's ring. So the hulls of the rings are nested, and the limit surface over a face
//! lies in the hull of its ring's control points, at every level, at every valence and next to
//! creases and boundaries.
//!
//! **A regular ring is one patch.** Where the ring is a smooth 4 x 4 grid the surface over its
//! middle face is a bicubic Bézier patch ([`regular_bezier`]), whose own 16 points enclose it more
//! closely. It is halved by de Casteljau's algorithm.
//!
//! A [`Cell`] is one or the other, with a bound on the rounding its control points carry. A ring
//! splits into the cells of its face's children, a patch into two halves: no point of the surface
//! is lost. Around an extraordinary vertex each split leaves patches and one smaller ring, so
//! such a place needs no rule of its own.
//!
//! No recursion: the caller splits cells one at a time.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::certified::gamma;
use scx_num::math::UnitVec3;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{CageError, Result, invalid};
use crate::model::{Cage, Corner, Crease, Incidence, key};
use crate::subdivision::{is_sharpness, regular_bezier, regular_net, smooth_limit};

const OP: &str = "cage::cells";

const fn bad(why: &'static str) -> CageError {
    invalid(OP, why)
}

/// What one level of halving a cubic can put a coordinate off by where halving underflows,
/// beside its sum's rounding: each of the two halves loses at most half the smallest positive
/// number, and a sum that small is exact. A bound on a halved piece adds this once a level (the
/// pin kernel's `eval::query::HALVING_UNDERFLOW`).
pub const HALVING_UNDERFLOW: f64 = f64::from_bits(1);

/// The most subdivision terms one refined coordinate sums: a vertex of 64 faces and 65 edges,
/// each a centroid of up to 32 points or a midpoint, with the weights' own products.
const STEP_ROUNDINGS: usize = 512;

/// The largest coordinate of `points`.
#[must_use]
pub fn largest(points: &[Point3]) -> f64 {
    let all = points.iter().flat_map(|p| p.to_array());
    all.fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The largest coordinate of `v`.
fn largest_of(v: Vec3) -> f64 {
    largest(&[v.to_point()])
}

/// A face's sides, `(from, to)` in its cycle's order.
fn sides(face: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
        .take(face.len())
}

/// The corners of `faces`.
fn corners<'a>(cage: &Cage, faces: impl IntoIterator<Item = &'a usize>) -> BTreeSet<usize> {
    let faces = faces.into_iter().filter_map(|&f| cage.faces.get(f));
    faces.flatten().copied().collect()
}

/// The first face of the refined cage that came from `face`; the others follow it, one a
/// corner.
fn first_child(cage: &Cage, face: usize) -> usize {
    cage.faces.iter().take(face).map(Vec::len).sum()
}

impl Incidence {
    /// The faces that have any of `points` as a corner.
    fn touching<'a>(&self, points: impl IntoIterator<Item = &'a usize>) -> BTreeSet<usize> {
        let around = points.into_iter().filter_map(|&v| self.around.get(v));
        around.flatten().copied().collect()
    }

    /// The controls of every ring of `faces`: those the surface over them is made of.
    #[must_use]
    pub fn ring_points(&self, cage: &Cage, faces: &[usize]) -> BTreeSet<usize> {
        corners(cage, &self.touching(&corners(cage, faces)))
    }

    /// The faces whose surface moves with any of `points`: those whose ring has one of them.
    #[must_use]
    pub fn moved_faces(&self, cage: &Cage, points: &BTreeSet<usize>) -> Vec<usize> {
        let touched = corners(cage, &self.touching(points));
        self.touching(&touched).into_iter().collect()
    }

    /// The first face of each connected part of `faces`, joined by edges.
    #[must_use]
    pub fn parts(&self, faces: &[usize]) -> Vec<usize> {
        let mut left: BTreeSet<usize> = faces.iter().copied().collect();
        let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for edge in &self.edges {
            if let [Some(a), Some(b)] = edge.faces {
                beside.entry(a).or_default().push(b);
                beside.entry(b).or_default().push(a);
            }
        }
        let mut out = Vec::new();
        while let Some(first) = left.pop_first() {
            out.push(first);
            let mut reached = vec![first];
            while let Some(face) = reached.pop() {
                for &next in beside.get(&face).into_iter().flatten() {
                    if left.remove(&next) {
                        reached.push(next);
                    }
                }
            }
        }
        out
    }
}

impl Cage {
    /// The cage placed by a frame, and the bound on its coordinates' rounding: its control
    /// `(x, y, z)` goes to `origin + x axes[0] + y axes[1] + z axes[2]`, and `error`, how far
    /// each coordinate was from its exact value, grows by what that rounds.
    #[must_use]
    pub fn placed(mut self, error: f64, origin: Point3, axes: [Vec3; 3]) -> (Self, f64) {
        let [along_x, along_y, along_z] = axes;
        let [a, b, c] = axes.map(largest_of);
        let mut size = 0.0_f64;
        for p in &mut self.points {
            let [x, y, z] = p.to_array();
            *p = origin + along_x * x + along_y * y + along_z * z;
            size = size.max(x.abs() * a + y.abs() * b + z.abs() * c);
        }
        // A term of a coordinate rounds at most four times: in its product and in three sums. So
        // the coordinate is within gamma_4 of its terms' sizes together, which `size` and the
        // origin bound but for their own roundings, no more than five; gamma_10 covers both.
        // What a point was off before goes along the three axes.
        let error =
            error * (a + b + c) * (1.0 + gamma(4)) + gamma(10) * (largest(&[origin]) + size);
        (self, error)
    }

    /// The cage refined once ([`Cage::refine`] over `inc`) and the bound on its coordinates'
    /// rounding, from `error`, the cage's.
    fn step_bounded(&self, inc: &Incidence, error: f64) -> Result<(Self, f64)> {
        let refined = self.refine_with(inc)?;
        // the weights' magnitudes add up to at most 3 (a vertex of valence 2)
        let rounding = gamma(STEP_ROUNDINGS) * 3.0 * (largest(&self.points) + error);
        Ok((refined, error + rounding))
    }

    /// The grid of controls around `face` when the surface over it is one patch
    /// ([`regular_net`]). The incidence can be older than the cage, so the sharpness of the
    /// face's corners, all a patch reads of the cage's own tags, is asked again here. (An
    /// edge's is the incidence's own.)
    ///
    /// # Errors
    ///
    /// [`CageError::Invalid`] for a corner whose sharpness is not within `0..=10`.
    fn net(&self, inc: &Incidence, face: usize) -> Result<Option<[usize; 16]>> {
        let at_face: Vec<&Corner> = self
            .corners
            .iter()
            .filter(|c| self.faces.get(face).is_some_and(|f| f.contains(&c.vertex)))
            .collect();
        if at_face.iter().any(|c| !is_sharpness(c.sharpness)) {
            return Err(bad("a crease's sharpness is not between 0 and 10"));
        }
        let sharp = |v: usize| at_face.iter().any(|c| c.vertex == v && c.sharpness > 0.0);
        Ok(regular_net(
            &self.faces,
            &inc.edges,
            &inc.incident,
            sharp,
            face,
        ))
    }

    /// The ring of `face` as a cage of its own, and for each of its controls the one of `self`
    /// it is. A control the face does not have can be met by faces of the ring that do not touch
    /// each other there; each group of them gets its own copy, so every fan is whole. Such a
    /// control's refined position is wrong (its other faces are missing), and no child of
    /// `face` has it in its ring.
    fn ring(&self, inc: &Incidence, face: usize) -> Result<(Ring, Vec<usize>)> {
        let face_corners = self
            .faces
            .get(face)
            .ok_or_else(|| bad("no such face in the cage"))?;
        let ring = inc.touching(face_corners);
        // the group of ring faces each face belongs to at each of its vertices: the lowest face
        // of those joined to it there by edges
        let group = |v: usize, from: usize| -> usize {
            let mut reached = vec![from];
            let mut next = 0;
            while let Some(&f) = reached.get(next) {
                next += 1;
                for edge in inc.incident.get(v).into_iter().flatten() {
                    let Some(edge) = inc.edges.get(*edge) else {
                        continue;
                    };
                    if let [Some(x), Some(y)] = edge.faces {
                        for (near, far) in [(x, y), (y, x)] {
                            if near == f && ring.contains(&far) && !reached.contains(&far) {
                                reached.push(far);
                            }
                        }
                    }
                }
            }
            reached.into_iter().min().unwrap_or(from)
        };
        let sharpness_at: BTreeMap<usize, f64> = self
            .corners
            .iter()
            .map(|c| (c.vertex, c.sharpness))
            .collect();
        let mut local: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut cage = Self::default();
        let mut creases: BTreeMap<[usize; 2], f64> = BTreeMap::new();
        let mut ids = Vec::new();
        let mut own = None;
        for &f in &ring {
            if f == face {
                own = Some(cage.faces.len());
            }
            let mut cycle = Vec::new();
            for &v in self.faces.get(f).into_iter().flatten() {
                let at = if face_corners.contains(&v) {
                    usize::MAX
                } else {
                    group(v, f)
                };
                let fresh = ids.len();
                let id = *local.entry((v, at)).or_insert(fresh);
                if id == fresh {
                    ids.push(v);
                    cage.points.push(
                        self.points
                            .get(v)
                            .copied()
                            .ok_or_else(|| bad("a face names a point the cage does not have"))?,
                    );
                    if let Some(&sharpness) = sharpness_at.get(&v) {
                        cage.corners.push(Corner {
                            vertex: id,
                            sharpness,
                        });
                    }
                }
                cycle.push(id);
            }
            for (a, b) in sides(&cycle) {
                let (Some(&p), Some(&q)) = (ids.get(a), ids.get(b)) else {
                    continue;
                };
                let edge = inc.lookup.get(&key(p, q)).and_then(|&e| inc.edges.get(e));
                if let Some(edge) = edge.filter(|e| e.sharpness != 0.0) {
                    creases.insert(key(a, b), edge.sharpness);
                }
            }
            cage.faces.push(cycle);
        }
        cage.creases = creases
            .into_iter()
            .map(|(edge, sharpness)| Crease { edge, sharpness })
            .collect();
        let face = own.ok_or_else(|| bad("a face is missing from its own ring"))?;
        Ok((Ring { cage, face }, ids))
    }
}

/// A face and the faces that touch it, as a cage of their own.
#[derive(Clone, Debug)]
pub struct Ring {
    cage: Cage,
    face: usize,
}

/// What a cell's control points are.
#[derive(Clone, Debug)]
pub enum Shape {
    /// A bicubic Bézier patch's, U fastest: the surface is the patch.
    Patch(Box<[Point3; 16]>),
    /// A face's ring's: the surface is the part over that face.
    Ring(Box<Ring>),
}

/// How a cell is cut out of the one it was split from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Cut {
    /// The child at this corner of a ring's face.
    Corner(u8),
    /// A half of a patch across U, the upper one when true.
    U(bool),
    /// A half of a patch across V, the upper one when true.
    V(bool),
}

/// A piece of the limit surface, enclosed by the hull of its control points.
#[derive(Clone, Debug)]
pub struct Cell {
    /// Its control points.
    pub shape: Shape,
    /// How far each coordinate of a control point may be from its exact value.
    pub error: f64,
}

impl Cell {
    /// The cell of `face` of `cage`, whose coordinates are each within `error` of their exact
    /// values.
    ///
    /// # Errors
    ///
    /// [`CageError::Invalid`] for a face the cage does not have, an error that is not a
    /// distance, or a corner of the face whose sharpness is not between 0 and 10.
    pub fn of_face(cage: &Cage, error: f64, inc: &Incidence, face: usize) -> Result<Self> {
        if !(error >= 0.0 && error.is_finite()) {
            return Err(bad("the cage's rounding bound is not a distance"));
        }
        let Some(net) = cage.net(inc, face)? else {
            return Ok(Self {
                shape: Shape::Ring(Box::new(cage.ring(inc, face)?.0)),
                error,
            });
        };
        let mut controls = [Point3::ORIGIN; 16];
        for (control, id) in controls.iter_mut().zip(net) {
            *control = cage
                .points
                .get(id)
                .copied()
                .ok_or_else(|| bad("a face names a point the cage does not have"))?;
        }
        Ok(Self {
            // sixteen products of three factors, summed one by one
            error: error + gamma(24) * (largest(&controls) + error),
            shape: Shape::Patch(Box::new(regular_bezier(controls))),
        })
    }

    /// The control points whose hull encloses the cell's surface.
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        match &self.shape {
            Shape::Patch(points) => points.as_slice(),
            Shape::Ring(ring) => &ring.cage.points,
        }
    }

    /// How far the surface may be from flat, roughly, in mm: for a patch how far its points are
    /// from the bilinear surface of its corners, for a ring how far its points are from the
    /// plane through the middle of its face. Steers which of two pieces is split; proves nothing.
    #[must_use]
    pub fn bend(&self) -> f64 {
        match &self.shape {
            Shape::Patch(points) => {
                let [along_v, along_u] = patch_bends(points.as_slice(), [3, 3]);
                along_u + along_v
            }
            Shape::Ring(ring) => {
                let Some(face) = ring.cage.faces.get(ring.face) else {
                    return 0.0;
                };
                let corners: Vec<Point3> = face
                    .iter()
                    .filter_map(|&v| ring.cage.points.get(v).copied())
                    .collect();
                let Some(&origin) = corners.first() else {
                    return 0.0;
                };
                let area = corners
                    .windows(2)
                    .fold(Vec3::ZERO, |sum, pair| match *pair {
                        [p, q] => sum + (p - origin).cross(q - origin),
                        _ => sum,
                    });
                let Some(normal) = area.normalized() else {
                    return 0.0;
                };
                ring.cage
                    .points
                    .iter()
                    .map(|&p| (p - origin).dot(normal.as_vec()).abs())
                    .fold(0.0, f64::max)
            }
        }
    }

    /// The point of the surface in the middle of the cell: the patch's centre, or the limit of
    /// the centroid of the ring's face.
    ///
    /// # Errors
    ///
    /// Those of refining the ring.
    pub fn centre(&self) -> Result<Point3> {
        match &self.shape {
            Shape::Patch(points) => Ok(patch_centre(points)),
            Shape::Ring(ring) => {
                let inc = ring.cage.incidence()?;
                let refined = ring.cage.refine_with(&inc)?;
                // the face's own vertex comes after the old vertices and the edges' vertices;
                // its fan is smooth whatever creases the face has at its sides
                let middle = ring.cage.points.len() + inc.edges.len() + ring.face;
                limit_of_smooth(&refined, &refined.incidence()?, &refined.points, middle)
                    .ok_or_else(|| bad("a face's middle vertex lost its fan"))
            }
        }
    }

    /// The cells this one splits into, together its whole surface: a patch's halves across the
    /// way it bends more (or the longer way once it is flat to within `flat`), a ring's face's
    /// children.
    ///
    /// # Errors
    ///
    /// Those of refining the ring.
    pub fn split(&self, flat: f64) -> Result<Vec<(Cut, Self)>> {
        match &self.shape {
            Shape::Patch(points) => {
                let across_u = split_across_u(points, flat);
                let (low, high) = halves(points, across_u);
                // three levels of means, each of which rounds once, in its sum, and loses what
                // underflows in its halves
                let error = self.error
                    + gamma(3) * (largest(points.as_slice()) + self.error)
                    + 3.0 * HALVING_UNDERFLOW;
                let half = |points: [Point3; 16]| Self {
                    shape: Shape::Patch(Box::new(points)),
                    error,
                };
                let cut = |upper| {
                    if across_u {
                        Cut::U(upper)
                    } else {
                        Cut::V(upper)
                    }
                };
                Ok(vec![(cut(false), half(low)), (cut(true), half(high))])
            }
            Shape::Ring(ring) => {
                let (refined, error) = ring
                    .cage
                    .step_bounded(&ring.cage.incidence()?, self.error)?;
                let inc = refined.incidence()?;
                let first = first_child(&ring.cage, ring.face);
                let corners = ring.cage.faces.get(ring.face).map_or(0, Vec::len);
                let child = |corner: usize| -> Result<(Cut, Self)> {
                    let cut =
                        u8::try_from(corner).map_err(|_| bad("a face has too many corners"))?;
                    let cell = Self::of_face(&refined, error, &inc, first + corner)?;
                    Ok((Cut::Corner(cut), cell))
                };
                (0..corners).map(child).collect()
            }
        }
    }
}

/// How far the points of a tensor patch of `degrees` (the second index runs fastest) are from
/// straight along the first and along the second, across the patch, and half of how far its
/// corners are from a plane each way, in mm. What the points are off within the patch's own plane
/// keeps no two hulls from being parted.
#[must_use]
pub fn patch_bends(points: &[Point3], [slow, fast]: [usize; 2]) -> [f64; 2] {
    let at = |i: usize, j: usize| points.get(i * (fast + 1) + j).map(|p| p.to_vec());
    let corners = (at(0, 0), at(0, fast), at(slow, 0), at(slow, fast));
    let (Some(a), Some(b), Some(c), Some(d)) = corners else {
        return [0.0; 2];
    };
    let normal = (d - a).cross(c - b).normalized().map(UnitVec3::as_vec);
    let twist = normal.map_or(0.0, |n| (a + d - b - c).dot(n).abs() * 0.125);
    let bent = |count: usize, line: &dyn Fn(usize) -> Option<Vec3>| -> f64 {
        let (Some(first), Some(last)) = (line(0), line(count)) else {
            return 0.0;
        };
        let off = |i: usize| {
            #[expect(clippy::cast_precision_loss, reason = "a degree, at most a few")]
            let t = i as f64 / count as f64;
            let by = line(i)? - (first * (1.0 - t) + last * t);
            Some(normal.map_or_else(|| by.length(), |n| by.dot(n).abs()))
        };
        (1..count).filter_map(off).fold(0.0, f64::max)
    };
    let slow_lines = (0..=fast).map(|j| bent(slow, &|i| at(i, j)));
    let fast_lines = (0..=slow).map(|i| bent(fast, &|j| at(i, j)));
    [
        slow_lines.fold(0.0, f64::max) + twist,
        fast_lines.fold(0.0, f64::max) + twist,
    ]
}

/// Whether a patch is halved across U: the way it bends more, unless it is flat to within
/// `flat` or one way is much longer than the other, then the longer way.
fn split_across_u(p: &[Point3; 16], flat: f64) -> bool {
    let [bend_v, bend_u] = patch_bends(p, [3, 3]);
    let long_u = (p[3] - p[0]).length().max((p[15] - p[12]).length());
    let long_v = (p[12] - p[0]).length().max((p[15] - p[3]).length());
    if bend_u.max(bend_v) <= flat || long_u > 8.0 * long_v || long_v > 8.0 * long_u {
        long_u >= long_v
    } else {
        bend_u > bend_v
    }
}

/// The two halves of a cubic's control points by de Casteljau's algorithm at its middle (the pin
/// kernel's `eval::query::halves`): each coordinate is halved before it is added, so the means
/// of finite points are finite. The sum rounds once; a half is exact but where it underflows
/// ([`HALVING_UNDERFLOW`]).
fn halve(a: Point3, b: Point3, c: Point3, d: Point3) -> ([Point3; 4], [Point3; 4]) {
    let mean = |p: Point3, q: Point3| {
        let [p, q] = [p.to_array(), q.to_array()];
        Point3::new(
            p[0] * 0.5 + q[0] * 0.5,
            p[1] * 0.5 + q[1] * 0.5,
            p[2] * 0.5 + q[2] * 0.5,
        )
    };
    let (ab, bc, cd) = (mean(a, b), mean(b, c), mean(c, d));
    let (abc, bcd) = (mean(ab, bc), mean(bc, cd));
    let middle = mean(abc, bcd);
    ([a, ab, abc, middle], [middle, bcd, cd, d])
}

/// A patch's halves across U or V, the lower one first.
fn halves(p: &[Point3; 16], across_u: bool) -> ([Point3; 16], [Point3; 16]) {
    let turned = |q: [[Point3; 4]; 4]| {
        let [a, b, c, d] = q;
        if across_u {
            [
                a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3], c[0], c[1], c[2], c[3], d[0], d[1],
                d[2], d[3],
            ]
        } else {
            [
                a[0], b[0], c[0], d[0], a[1], b[1], c[1], d[1], a[2], b[2], c[2], d[2], a[3], b[3],
                c[3], d[3],
            ]
        }
    };
    let rows = if across_u {
        [
            halve(p[0], p[1], p[2], p[3]),
            halve(p[4], p[5], p[6], p[7]),
            halve(p[8], p[9], p[10], p[11]),
            halve(p[12], p[13], p[14], p[15]),
        ]
    } else {
        [
            halve(p[0], p[4], p[8], p[12]),
            halve(p[1], p[5], p[9], p[13]),
            halve(p[2], p[6], p[10], p[14]),
            halve(p[3], p[7], p[11], p[15]),
        ]
    };
    let [a, b, c, d] = rows;
    (turned([a.0, b.0, c.0, d.0]), turned([a.1, b.1, c.1, d.1]))
}

/// The point of a patch at the middle of both parameters.
fn patch_centre(points: &[Point3; 16]) -> Point3 {
    let weights = [0.125, 0.375, 0.375, 0.125];
    let products = weights
        .into_iter()
        .flat_map(|v| weights.into_iter().map(move |u| u * v));
    let sum = points
        .iter()
        .zip(products)
        .fold(Vec3::ZERO, |sum, (&p, w)| sum + p.to_vec() * w);
    sum.to_point()
}

/// The limit of vertex `v` of `cage`, its points at `points`, where its fan is whole, smooth and
/// of quads.
fn limit_of_smooth(cage: &Cage, inc: &Incidence, points: &[Point3], v: usize) -> Option<Point3> {
    let incident = inc.incident.get(v)?;
    let neighbours: Vec<Point3> = incident
        .iter()
        .map(|&edge| {
            let [a, b] = inc.edges.get(edge)?.vertices;
            points.get(if a == v { b } else { a }).copied()
        })
        .collect::<Option<_>>()?;
    let diagonals: Vec<Point3> = inc
        .around
        .get(v)?
        .iter()
        .map(|&face| {
            let face = cage.faces.get(face)?;
            let at = face.iter().position(|&w| w == v)?;
            let across = face.iter().copied().cycle().nth(at + 2)?;
            points.get(across).copied()
        })
        .collect::<Option<_>>()?;
    Some(smooth_limit(
        points.get(v).copied()?,
        neighbours,
        diagonals,
        incident.len(),
    ))
}

/// A place on the limit surface: the middle of the cell the cuts lead to from a face.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Place {
    /// The face of the cage.
    pub face: usize,
    /// The cuts from its cell on.
    pub cuts: Vec<Cut>,
}

/// How much each control point of a cage has of places on its limit surface. The surface is
/// linear in the control points, so the weights of a place hold however the points move.
#[derive(Debug)]
pub struct Weights<'a> {
    cage: &'a Cage,
    inc: &'a Incidence,
    /// The rings met so far, by face and corner cuts, with each of their points' weights.
    rings: BTreeMap<(usize, Vec<u8>), Weighted>,
}

/// The weights of points on a cage's own, by the cage's indices.
type Rows = Vec<BTreeMap<usize, f64>>;

/// A ring and the weights of its points on the cage's own, by the cage's indices.
#[derive(Clone, Debug)]
struct Weighted {
    cage: Cage,
    inc: Incidence,
    face: usize,
    rows: Rows,
}

/// The sum of `rows` at `picks`, each times its factor.
fn mixed(
    rows: &[BTreeMap<usize, f64>],
    picks: impl IntoIterator<Item = (usize, f64)>,
) -> BTreeMap<usize, f64> {
    let mut out = BTreeMap::new();
    for (pick, factor) in picks {
        if factor == 0.0 {
            continue;
        }
        for (&id, &weight) in rows.get(pick).into_iter().flatten() {
            *out.entry(id).or_insert(0.0) += weight * factor;
        }
    }
    out
}

/// The uniform cubic B-spline's four weights at `t` of its middle span.
fn spline_weights(t: f64) -> [f64; 4] {
    let s = 1.0 - t;
    [
        s * s * s / 6.0,
        (3.0 * t * t * t - 6.0 * t * t + 4.0) / 6.0,
        (3.0 * s * s * s - 6.0 * s * s + 4.0) / 6.0,
        t * t * t / 6.0,
    ]
}

impl<'a> Weights<'a> {
    /// The weights of places on `cage`, whose incidence is `inc`.
    #[must_use]
    pub const fn new(cage: &'a Cage, inc: &'a Incidence) -> Self {
        Self {
            cage,
            inc,
            rings: BTreeMap::new(),
        }
    }

    /// The weights of `place`: control point and share, adding up to 1.
    ///
    /// # Errors
    ///
    /// [`CageError::Invalid`] for a place the cage does not have: a face past its faces, or
    /// cuts that [`Cell::split`] does not make there (a corner the cell's face does not have, a
    /// corner of a patch, a half of a ring, a corner after a half), or for a corner of its face
    /// whose sharpness is not between 0 and 10. Those of refining its rings.
    pub fn of(&mut self, place: &Place) -> Result<Vec<(usize, f64)>> {
        self.of_watched(place, || Ok(()))
    }

    /// [`Self::of`], calling `ask` before each pass over a ring and ending with its error: a
    /// ring of many points takes a pass for every three of them, so a caller with a cancel
    /// token asks it here.
    ///
    /// # Errors
    ///
    /// Those of [`Self::of`], and `ask`'s.
    pub fn of_watched<E: From<CageError>>(
        &mut self,
        place: &Place,
        mut ask: impl FnMut() -> core::result::Result<(), E>,
    ) -> core::result::Result<Vec<(usize, f64)>, E> {
        let mut corners = Vec::new();
        let mut halved = false;
        let (mut u, mut v) = ([0.0, 1.0], [0.0, 1.0]);
        let half = |range: &mut [f64; 2], upper: bool| {
            let middle = 0.5 * (range[0] + range[1]);
            *range = if upper {
                [middle, range[1]]
            } else {
                [range[0], middle]
            };
        };
        for cut in &place.cuts {
            match *cut {
                // (only a ring has corners, and a patch's halves are patches)
                Cut::Corner(_) if halved => return Err(no_such_cut().into()),
                Cut::Corner(corner) => corners.push(corner),
                Cut::U(upper) => half(&mut u, upper),
                Cut::V(upper) => half(&mut v, upper),
            }
            halved |= !matches!(cut, Cut::Corner(_));
        }
        if let Some(net) = self.cage.net(self.inc, place.face)? {
            if !corners.is_empty() {
                return Err(no_such_cut().into());
            }
            return Ok(on_net(net, u, v).collect());
        }
        let ring = self.ring(place.face, &corners, &mut ask)?;
        if let Some(net) = ring.cage.net(&ring.inc, ring.face)? {
            return Ok(mixed(&ring.rows, on_net(net, u, v)).into_iter().collect());
        }
        if halved {
            return Err(no_such_cut().into());
        }
        // the middle of a ring's face: the limit of its vertex in the ring refined once more
        let (refined, inc, rows) = refined_rows(ring, &mut ask)?;
        let middle = ring.cage.points.len() + ring.inc.edges.len() + ring.face;
        let mut limit = BTreeMap::new();
        for axis in unit_triples(refined.points.len()) {
            ask()?;
            let x = limit_of_smooth(&refined, &inc, &axis.points, middle)
                .ok_or_else(|| bad("a face's middle vertex lost its fan"))?;
            limit.extend(axis.ids.zip(x.to_array()));
        }
        Ok(mixed(&rows, limit).into_iter().collect())
    }

    /// The ring the corner cuts lead to from `face`, made once.
    fn ring<E: From<CageError>>(
        &mut self,
        face: usize,
        corners: &[u8],
        ask: &mut impl FnMut() -> core::result::Result<(), E>,
    ) -> core::result::Result<&Weighted, E> {
        let name = |depth: usize| {
            (
                face,
                corners.iter().copied().take(depth).collect::<Vec<_>>(),
            )
        };
        for depth in 0..=corners.len() {
            if self.rings.contains_key(&name(depth)) {
                continue;
            }
            let made = if depth == 0 {
                let (ring, ids) = self.cage.ring(self.inc, face)?;
                Weighted {
                    inc: ring.cage.incidence()?,
                    cage: ring.cage,
                    face: ring.face,
                    rows: ids
                        .into_iter()
                        .map(|id| BTreeMap::from([(id, 1.0)]))
                        .collect(),
                }
            } else {
                let parent = self
                    .rings
                    .get(&name(depth - 1))
                    .ok_or_else(|| bad("a place's ring has no parent"))?;
                let corner = corners
                    .get(depth - 1)
                    .copied()
                    .ok_or_else(|| bad("a place's cut is missing"))?;
                // (the cell of a face that is one patch is halved, and a ring's face has as
                // many children as corners: one more would be the next face's first)
                let children = parent.cage.faces.get(parent.face).map_or(0, Vec::len);
                if usize::from(corner) >= children
                    || parent.cage.net(&parent.inc, parent.face)?.is_some()
                {
                    return Err(no_such_cut().into());
                }
                let (refined, inc, rows) = refined_rows(parent, ask)?;
                let child = first_child(&parent.cage, parent.face) + usize::from(corner);
                let (ring, ids) = refined.ring(&inc, child)?;
                Weighted {
                    inc: ring.cage.incidence()?,
                    cage: ring.cage,
                    face: ring.face,
                    rows: ids
                        .into_iter()
                        .map(|id| rows.get(id).cloned().unwrap_or_default())
                        .collect(),
                }
            };
            self.rings.insert(name(depth), made);
        }
        Ok(self
            .rings
            .get(&name(corners.len()))
            .ok_or_else(|| bad("a place's ring is missing"))?)
    }
}

/// The weights on a 4 x 4 net at the middle of a part of its middle span.
fn on_net(net: [usize; 16], u: [f64; 2], v: [f64; 2]) -> impl Iterator<Item = (usize, f64)> {
    let across = spline_weights(0.5 * (u[0] + u[1]));
    let along = spline_weights(0.5 * (v[0] + v[1]));
    net.into_iter().zip(
        along
            .into_iter()
            .flat_map(move |b| across.into_iter().map(move |a| a * b)),
    )
}

/// Three control points at a time set to a unit vector each, the others zero: a linear rule
/// applied to them gives the three points' weights in its result's three coordinates.
struct Triple {
    ids: std::ops::Range<usize>,
    points: Vec<Point3>,
}

fn unit_triples(count: usize) -> impl Iterator<Item = Triple> {
    (0..count).step_by(3).map(move |start| Triple {
        ids: start..count.min(start + 3),
        points: (0..count)
            .map(|i| match i.checked_sub(start) {
                Some(0) => Vec3::X.to_point(),
                Some(1) => Vec3::Y.to_point(),
                Some(2) => Vec3::Z.to_point(),
                _ => Point3::ORIGIN,
            })
            .collect(),
    })
}

/// The refusal of a cut a place's cell does not have.
const fn no_such_cut() -> CageError {
    bad("a place has a cut its cell does not have")
}

/// A ring refined once, its incidence, and its points' weights on the cage's own. Each three
/// points of the ring take a pass of [`Cage::stepped`]; `ask` is called before each.
fn refined_rows<E: From<CageError>>(
    ring: &Weighted,
    ask: &mut impl FnMut() -> core::result::Result<(), E>,
) -> core::result::Result<(Cage, Incidence, Rows), E> {
    let refined = ring.cage.refine_with(&ring.inc)?;
    let inc = refined.incidence()?;
    let mut on_ring: Vec<Vec<(usize, f64)>> = vec![Vec::new(); refined.points.len()];
    for axis in unit_triples(ring.cage.points.len()) {
        ask()?;
        let points = ring.cage.stepped(&ring.inc, &axis.points)?;
        for (row, p) in on_ring.iter_mut().zip(points) {
            row.extend(
                axis.ids
                    .clone()
                    .zip(p.to_array())
                    .filter(|&(_, weight)| weight != 0.0),
            );
        }
    }
    let rows = on_ring
        .into_iter()
        .map(|row| mixed(&ring.rows, row))
        .collect();
    Ok((refined, inc, rows))
}

#[cfg(test)]
mod tests;
