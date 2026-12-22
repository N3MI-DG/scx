// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's `cad_geom::mass` at the pin 784a872481 (PF5078, research 107 S12): its two
// functions, one closed by index and one by position, are one here, closed by position.
//! [`mesh_mass`]: the volume, centre and inertia of a closed triangle mesh, measured from the
//! triangles as they are (a display mesh), with no body made of it.

use std::collections::HashMap;

use scx_mass::{Mass, MassErrors, Sym3};
use scx_num::hash::FixedState;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriangleId, VertexId};

/// What a closed triangle mesh encloses ([`mesh_mass`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshMass {
    /// Its mass properties at unit density, as if it faced outwards: the volume is never
    /// negative. They are about the first triangle's first corner, so they are on the scale of
    /// the part however far it lies from the origin. [`Mass::error`] bounds the rounding, from
    /// the corners as stored.
    pub mass: Mass,
    /// Whether the mesh faces inwards.
    pub inside_out: bool,
}

impl MeshMass {
    /// The volume, negative for a mesh that faces inwards.
    #[must_use]
    pub fn signed_volume(&self) -> f64 {
        if self.inside_out {
            -self.mass.volume
        } else {
            self.mass.volume
        }
    }

    /// The centre of the volume. `None` where the volume is not proved more than its rounding
    /// (a flat mesh): the centre would follow the rounding.
    #[must_use]
    pub fn centre(&self) -> Option<Point3> {
        self.has_volume().then(|| self.mass.centroid())?
    }

    /// The inertia tensor about [`MeshMass::centre`] at unit density, in the mesh's axes. `None`
    /// where that is.
    #[must_use]
    pub fn inertia(&self) -> Option<Sym3> {
        self.has_volume().then(|| self.mass.inertia())?
    }

    fn has_volume(&self) -> bool {
        self.mass.volume > self.mass.error.volume
    }
}

/// The mass properties of the closed mesh of `triangles`, corners by index into `points`.
///
/// Closed is by position: corners at the same coordinates are one, so a mesh whose triangles
/// share no corner measures as the welded one. Every edge must be run as often one way as the
/// other; more than two triangles may meet there (two blocks that touch along an edge). A region
/// enclosed twice counts twice, and the triangles are not looked at for crossings.
///
/// # Errors
///
/// [`MeshRefusal::Empty`] for no triangles, [`MeshRefusal::IndexOutOfRange`],
/// [`MeshRefusal::NotFinite`] for a corner used, [`MeshRefusal::OpenEdge`] naming the first open
/// edge, [`MeshRefusal::MassOverflow`], [`MeshRefusal::TooLarge`].
pub fn mesh_mass(points: &[Point3], triangles: &[[u32; 3]]) -> Result<MeshMass, MeshError> {
    let refused = |why| Err(MeshError::Refused(why));
    if triangles.len() > u32::MAX as usize / 3 {
        return refused(MeshRefusal::TooLarge {
            triangles: triangles.len(),
        });
    }
    let mut corners = Vec::with_capacity(triangles.len());
    for (t, tri) in (0_u32..).zip(triangles) {
        let mut at = [Point3::ORIGIN; 3];
        for ((slot, &i), corner) in at.iter_mut().zip(tri).zip(0_u8..) {
            let at = Corner {
                triangle: TriangleId(t),
                corner,
            };
            match points.get(i as usize) {
                None => return refused(MeshRefusal::IndexOutOfRange { at }),
                Some(p) if !p.is_finite() => return refused(MeshRefusal::NotFinite { at }),
                Some(p) => *slot = *p,
            }
        }
        corners.push(at);
    }
    let Some([origin, ..]) = corners.first().copied() else {
        return refused(MeshRefusal::Empty);
    };
    if let Some([a, b]) = open_edge(&corners, triangles) {
        return refused(MeshRefusal::OpenEdge { a, b });
    }
    let sums = Sums::over(&corners, origin);
    match sums.mass(origin, corners.len()) {
        Some(mass) => Ok(mass),
        None => refused(MeshRefusal::MassOverflow),
    }
}

/// The first edge, by its corners' order of first use, that is not run as often one way as the
/// other, as it is run more often; each end by the first index used for its position.
fn open_edge(corners: &[[Point3; 3]], triangles: &[[u32; 3]]) -> Option<[VertexId; 2]> {
    let mut places: HashMap<[u64; 3], u32, FixedState> = HashMap::default();
    let mut names = Vec::new();
    let mut runs: Vec<(u32, u32, i32)> = Vec::with_capacity(corners.len() * 3);
    for (at, tri) in corners.iter().zip(triangles) {
        let mut place = [0_u32; 3];
        for ((slot, p), &index) in place.iter_mut().zip(at).zip(tri) {
            // `+ 0.0` makes a -0 a 0: they are one coordinate.
            let key = p.to_array().map(|x| (x + 0.0).to_bits());
            let next = u32::try_from(places.len()).unwrap_or(u32::MAX);
            *slot = *places.entry(key).or_insert_with(|| {
                names.push(index);
                next
            });
        }
        let [a, b, c] = place;
        for (from, to) in [(a, b), (b, c), (c, a)] {
            if from != to {
                let way = if from < to { 1 } else { -1 };
                runs.push((from.min(to), from.max(to), way));
            }
        }
    }
    runs.sort_unstable();
    let (lo, hi, net) = runs
        .chunk_by(|x, y| (x.0, x.1) == (y.0, y.1))
        .find_map(|edge| {
            let net: i64 = edge.iter().map(|run| i64::from(run.2)).sum();
            edge.first()
                .filter(|_| net != 0)
                .map(|run| (run.0, run.1, net))
        })?;
    let name = |place: u32| names.get(place as usize).copied().map(VertexId);
    let (a, b) = (name(lo)?, name(hi)?);
    Some(if net > 0 { [a, b] } else { [b, a] })
}

/// The running sums over the triangles, each corner from one origin: of the tetrahedra to it and
/// of the triangles, and of the sizes of the same terms (the absolute values, for the rounding).
#[derive(Default)]
struct Sums {
    six_volume: f64,
    first: Vec3,
    second: Sym3,
    twice_area: f64,
    area_first: Vec3,
    sizes: Sizes,
}

#[derive(Default)]
struct Sizes {
    six_volume: f64,
    first: Vec3,
    second: Sym3,
    twice_area: f64,
    area_first: Vec3,
}

/// `Σ p pᵀ` over the three corners and their sum: 120 / det of the tetrahedron's `∫ x xᵀ dV`.
fn squares(p: [Vec3; 4]) -> Sym3 {
    let along = |axis: fn(Vec3) -> f64| p.map(axis);
    let (x, y, z) = (along(|v| v.x), along(|v| v.y), along(|v| v.z));
    let of = |a: [f64; 4], b: [f64; 4]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    Sym3 {
        xx: of(x, x),
        yy: of(y, y),
        zz: of(z, z),
        yz: of(y, z),
        zx: of(z, x),
        xy: of(x, y),
    }
}

/// `s + m k`, entry by entry.
fn grown(s: Sym3, m: Sym3, k: f64) -> Sym3 {
    Sym3 {
        xx: s.xx + m.xx * k,
        yy: s.yy + m.yy * k,
        zz: s.zz + m.zz * k,
        yz: s.yz + m.yz * k,
        zx: s.zx + m.zx * k,
        xy: s.xy + m.xy * k,
    }
}

impl Sums {
    fn over(corners: &[[Point3; 3]], origin: Point3) -> Self {
        let mut s = Self::default();
        for at in corners {
            let [a, b, c] = at.map(|p| p - origin);
            let det = a.dot(b.cross(c));
            let sum = a + b + c;
            s.six_volume += det;
            s.first += sum * det;
            s.second = grown(s.second, squares([a, b, c, sum]), det);
            let twice = (b - a).cross(c - a).length();
            s.twice_area += twice;
            s.area_first += sum * twice;

            let [a, b, c] = [a, b, c].map(|v| v.map(f64::abs));
            let sum = a + b + c;
            // The products of `u × v` with every sign +: a permanent for a determinant.
            let crossed = |u: Vec3, v: Vec3| {
                Vec3::new(
                    u.y * v.z + u.z * v.y,
                    u.z * v.x + u.x * v.z,
                    u.x * v.y + u.y * v.x,
                )
            };
            let det = a.dot(crossed(b, c));
            let twice = crossed(a + b, a + c).length();
            let sizes = &mut s.sizes;
            sizes.six_volume += det;
            sizes.first += sum * det;
            sizes.second = grown(sizes.second, squares([a, b, c, sum]), det);
            sizes.twice_area += twice;
            sizes.area_first += sum * twice;
        }
        s
    }

    /// The mass of `count` triangles' sums. `None` where one is not finite.
    fn mass(&self, about: Point3, count: usize) -> Option<MeshMass> {
        // A term is a product of up to five differences and sums, under 24 roundings, and the
        // running sum adds one a triangle. A rounding is half an epsilon: the whole one a term
        // is given covers the rounding of the sizes too.
        let rounding = (count as f64 + 24.0) * f64::EPSILON;
        let inside_out = self.six_volume < 0.0;
        let sign = if inside_out { -1.0 } else { 1.0 };
        let none = Sym3::default();
        let mass = Mass {
            about,
            density: 1.0,
            volume: self.six_volume.abs() / 6.0,
            first: self.first * (sign / 24.0),
            second: grown(none, self.second, sign / 120.0),
            area: self.twice_area * 0.5,
            area_first: self.area_first * (1.0 / 6.0),
            error: MassErrors {
                volume: self.sizes.six_volume * (rounding / 6.0),
                first: self.sizes.first * (rounding / 24.0),
                second: grown(none, self.sizes.second, rounding / 120.0),
                area: self.sizes.twice_area * (rounding * 0.5),
                area_first: self.sizes.area_first * (rounding / 6.0),
            },
            removed: 0.0,
            owed: None,
        };
        // Each sum is within its size, up to the rounding: twice the size covers that. The other
        // second moments are within the diagonal ones.
        let (z, d) = (&self.sizes, &self.sizes.second);
        let finite = [z.six_volume, z.twice_area, d.xx, d.yy, d.zz]
            .into_iter()
            .chain(z.first.to_array())
            .chain(z.area_first.to_array())
            .all(|size| (size * 2.0).is_finite());
        finite.then_some(MeshMass { mass, inside_out })
    }
}
