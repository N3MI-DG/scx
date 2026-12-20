//! Conservative octree pruning followed by dual contouring at a common finest
//! depth. Empty regions cost no leaf storage. Active neighbors share integer
//! edge IDs, so no coarse/fine stitching or floating point welding is needed.
//!
//! A preview mesh, not a certificate. One vertex per mixed leaf cannot resolve
//! arbitrary topology. Inspect `unresolved` before accepting any result.
//! Equal-sign leaves whose bounds include zero and disconnected sign patterns
//! are reported. Additional subcell crossings can still escape detection.
#![forbid(unsafe_code)]

use scx_field::{Aabb, Error, Field, Vec3};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug)]
/// Adaptive traversal controls.
pub struct Settings {
    /// Maximum leaf diagonal in model units, not a guaranteed Hausdorff error.
    pub tolerance: f64,
    /// Counts all visited octree nodes, including pruned nodes.
    pub max_cells: usize,
}

#[derive(Default, Debug)]
/// Indexed preview and remaining uncertainty.
pub struct Mesh {
    /// Cell vertices in field coordinates.
    pub vertices: Vec<Vec3>,
    /// Outward oriented vertex indices.
    pub triangles: Vec<[u32; 3]>,
    /// Cells with potentially hidden surfaces or ambiguous topology.
    pub unresolved: Vec<Aabb>,
    /// Number of cells considered, including pruned cells.
    pub visited_cells: usize,
}

#[derive(Debug)]
/// Traversal or evaluation failure.
pub enum MeshError {
    /// Invalid box, settings, interval or sample.
    InvalidInput,
    /// Coordinate resolution or octree depth limit.
    Precision,
    /// Cell or vertex budget exhausted.
    Budget,
    /// Field provider failed.
    Field(Error),
    /// A crossing has fewer than four incident cells. Pad the query box or
    /// check whether the field provider incorrectly excluded a crossing.
    IncompleteEdge,
}

type Grid = [u32; 3];
struct Ring {
    ids: [Option<u32>; 4],
    positive: bool,
}
struct Builder<'a> {
    field: &'a dyn Field,
    settings: Settings,
    result: Mesh,
    rings: BTreeMap<(Grid, usize), Ring>,
}

fn norm(p: Vec3) -> f64 {
    let scale = p[0].abs().max(p[1].abs()).max(p[2].abs());
    if scale == 0.0 {
        return 0.0;
    }
    let [x, y, z] = p.map(|a| a / scale);
    scale * (x * x + y * y + z * z).sqrt()
}
fn sub(p: Vec3, q: Vec3) -> Vec3 {
    [p[0] - q[0], p[1] - q[1], p[2] - q[2]]
}
fn mid(p: Vec3, q: Vec3) -> Vec3 {
    [
        p[0].midpoint(q[0]),
        p[1].midpoint(q[1]),
        p[2].midpoint(q[2]),
    ]
}
fn corner(i: usize, b: Aabb) -> Vec3 {
    let mut out = b.min;
    for (k, (a, hi)) in out.iter_mut().zip(b.max).enumerate() {
        if i & (1 << k) != 0 {
            *a = hi;
        }
    }
    out
}

/// Pass bounds with positive clearance around the whole surface.
pub fn mesh(field: &dyn Field, bounds: Aabb, settings: Settings) -> Result<Mesh, MeshError> {
    let span = sub(bounds.max, bounds.min);
    if !(settings.tolerance.is_finite()
        && settings.tolerance > 0.0
        && span.iter().all(|x| *x > 0.0)
        && norm(span).is_finite())
    {
        return Err(MeshError::InvalidInput);
    }
    let mut depth = 0;
    let mut diagonal = norm(span);
    while diagonal > settings.tolerance {
        if depth == 30 {
            return Err(MeshError::Precision);
        }
        depth += 1;
        diagonal *= 0.5;
    }
    let mut builder = Builder {
        field,
        settings,
        result: Mesh::default(),
        rings: BTreeMap::new(),
    };
    builder.visit(bounds, [0; 3], depth)?;
    for ring in builder.rings.into_values() {
        let [Some(a), Some(b), Some(c), Some(d)] = ring.ids else {
            return Err(MeshError::IncompleteEdge);
        };
        builder.result.triangles.extend(if ring.positive {
            [[a, b, c], [a, c, d]]
        } else {
            [[a, c, b], [a, d, c]]
        });
    }
    Ok(builder.result)
}

impl Builder<'_> {
    fn visit(&mut self, b: Aabb, cell: Grid, depth: u32) -> Result<(), MeshError> {
        if self.result.visited_cells >= self.settings.max_cells {
            return Err(MeshError::Budget);
        }
        self.result.visited_cells += 1;
        match self.field.bounds(b) {
            Ok(range) if range.lo.is_nan() || range.hi.is_nan() || range.lo > range.hi => {
                return Err(MeshError::InvalidInput);
            }
            Ok(range) if range.lo > 0.0 || range.hi < 0.0 => return Ok(()),
            Ok(_) | Err(Error::Unknown | Error::Unsupported) => (),
            Err(e) => return Err(MeshError::Field(e)),
        }
        if depth == 0 {
            return self.leaf(b, cell);
        }
        let m = mid(b.min, b.max);
        if m.into_iter()
            .zip(b.min)
            .zip(b.max)
            .any(|((x, a), z)| x <= a || x >= z)
        {
            return Err(MeshError::Precision);
        }
        for c in 0..8 {
            let child = Aabb {
                min: corner(c, Aabb { min: b.min, max: m }),
                max: corner(c, Aabb { min: m, max: b.max }),
            };
            let mut next = cell;
            for (k, x) in next.iter_mut().enumerate() {
                *x = 2 * *x + u32::from(c & (1 << k) != 0);
            }
            self.visit(child, next, depth - 1)?;
        }
        Ok(())
    }

    fn inside(&self, p: Vec3) -> Result<bool, MeshError> {
        let d = self.field.sample(p).map_err(MeshError::Field)?;
        if !d.is_finite() {
            return Err(MeshError::InvalidInput);
        }
        Ok(d < 0.0)
    }

    fn leaf(&mut self, b: Aabb, cell: Grid) -> Result<(), MeshError> {
        let mut signs = [false; 8];
        for (i, s) in signs.iter_mut().enumerate() {
            *s = self.inside(corner(i, b))?;
        }
        if signs.iter().all(|s| *s == signs[0]) {
            self.result.unresolved.push(b);
            return Ok(());
        }
        if disconnected(signs, true) || disconnected(signs, false) {
            self.result.unresolved.push(b);
        }
        let id = u32::try_from(self.result.vertices.len()).map_err(|_| MeshError::Budget)?;
        let mut hits = Vec::with_capacity(12);
        for axis in 0..3 {
            let u = (axis + 1) % 3;
            let v = (axis + 2) % 3;
            // Cells around a primal edge ordered counterclockwise about +axis.
            for (slot, (i, j)) in [(0, 0), (1, 0), (1, 1), (0, 1)].into_iter().enumerate() {
                let low = (i << u) | (j << v);
                let high = low | (1 << axis);
                let positive = *signs.get(low).ok_or(MeshError::InvalidInput)?;
                if positive == *signs.get(high).ok_or(MeshError::InvalidInput)? {
                    continue;
                }
                let mut key = cell;
                *key.get_mut(u).ok_or(MeshError::InvalidInput)? += u32::from(i != 0);
                *key.get_mut(v).ok_or(MeshError::InvalidInput)? += u32::from(j != 0);
                let ring = self.rings.entry((key, axis)).or_insert(Ring {
                    ids: [None; 4],
                    positive,
                });
                *ring.ids.get_mut(slot).ok_or(MeshError::InvalidInput)? = Some(id);
                let (mut a, mut z) = (corner(low, b), corner(high, b));
                for _ in 0..16 {
                    let m = mid(a, z);
                    if self.inside(m)? == positive {
                        a = m;
                    } else {
                        z = m;
                    }
                }
                hits.push(mid(a, z));
            }
        }
        self.result.vertices.push(fit(self.field, b, &hits)?);
        Ok(())
    }
}

fn disconnected(s: [bool; 8], sign: bool) -> bool {
    // Bits encode corners in xyz binary order. Flood fill in all three axes.
    let mut mask = 0u8;
    for (i, v) in s.into_iter().enumerate() {
        if v == sign {
            mask |= 1 << i;
        }
    }
    let mut seen = mask.isolate_lowest_one();
    for _ in 0..7 {
        let x = ((seen & 0x55) << 1) | ((seen & 0xaa) >> 1);
        let y = ((seen & 0x33) << 2) | ((seen & 0xcc) >> 2);
        seen |= (x | y | seen.rotate_left(4)) & mask;
    }
    seen != mask
}

// Minimize mean squared distance to tangent planes by projected gradient
// descent. The average normal outer product has spectral norm <= 1.
// Regularize toward the crossing centroid in underconstrained directions.
fn fit(field: &dyn Field, b: Aabb, hits: &[Vec3]) -> Result<Vec3, MeshError> {
    let mut center = *hits.first().ok_or(MeshError::InvalidInput)?;
    for (i, p) in hits.iter().enumerate().skip(1) {
        for (c, a) in center.iter_mut().zip(p) {
            *c += (a - *c) / (i + 1) as f64;
        }
    }
    let mut planes = Vec::new();
    for &p in hits {
        match field.gradient(p) {
            Ok(g) => {
                let len = norm(g);
                if len.is_finite() && len > 0.0 {
                    planes.push((p, g.map(|v| v / len)));
                }
            }
            Err(Error::Unknown | Error::Unsupported) => (),
            Err(e) => return Err(MeshError::Field(e)),
        }
    }
    if planes.is_empty() {
        return Ok(center);
    }
    let mut x = center;
    for _ in 0..12 {
        let mut delta = sub(x, center).map(|v| v * 0.001);
        for &(p, n) in &planes {
            let d = sub(x, p);
            let e = (d[0] * n[0] + d[1] * n[1] + d[2] * n[2]) / planes.len() as f64;
            for (t, g) in delta.iter_mut().zip(n) {
                *t += e * g;
            }
        }
        for (((v, d), a), z) in x.iter_mut().zip(delta).zip(b.min).zip(b.max) {
            *v = (*v - 0.95 * d).clamp(a, z);
            if !v.is_finite() {
                return Err(MeshError::Precision);
            }
        }
    }
    Ok(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{BoxField, Interval, Sphere};

    const SPACE: Aabb = Aabb {
        min: [-1.5; 3],
        max: [1.5; 3],
    };
    const DEFAULT: Settings = Settings {
        tolerance: 0.36,
        max_cells: 100_000,
    };

    fn closed(m: &Mesh) {
        let mut edges = BTreeMap::new();
        assert!(!m.triangles.is_empty());
        for &[a, b, c] in &m.triangles {
            for (s, t) in [(a, b), (b, c), (c, a)] {
                let e = edges.entry((s.min(t), s.max(t))).or_insert((0, 0));
                e.0 += 1;
                e.1 += if s < t { 1 } else { -1 };
            }
        }
        assert!(edges.values().all(|&e| e == (2, 0)));
    }

    #[test]
    fn sphere_refines_and_faces_outward() -> Result<(), MeshError> {
        let f = Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        let mut prev = f64::INFINITY;
        for tolerance in [0.36, 0.18] {
            let m = mesh(
                &f,
                SPACE,
                Settings {
                    tolerance,
                    ..DEFAULT
                },
            )?;
            closed(&m);
            assert!(m.unresolved.is_empty());
            let max = m
                .vertices
                .iter()
                .map(|p| (norm(*p) - 1.).abs())
                .fold(0., f64::max);
            eprintln!(
                "sphere tol={tolerance} triangles={} cells={} observed_max_vertex_error={max}",
                m.triangles.len(),
                m.visited_cells
            );
            assert!(max < prev && max < tolerance);
            prev = max;
            for t in &m.triangles {
                let [Some(p), Some(q), Some(r)] = t.map(|i| m.vertices.get(i as usize).copied())
                else {
                    return Err(MeshError::InvalidInput);
                };
                let [x, y, z] = sub(q, p);
                let [u, v, w] = sub(r, p);
                assert!(
                    p[0] * (y * w - z * v) + p[1] * (z * u - x * w) + p[2] * (x * v - y * u) > 0.
                );
            }
        }
        Ok(())
    }

    #[test]
    fn box_closes_with_sparse_octree() -> Result<(), MeshError> {
        let f = BoxField {
            center: [0.; 3],
            half: [0.8, 0.6, 0.4],
        };
        let m = mesh(&f, SPACE, DEFAULT)?;
        closed(&m);
        assert!(m.visited_cells < 4096);
        assert!(m.unresolved.is_empty());
        assert!(m.vertices.iter().any(|p| norm(sub(*p, f.half)) < 0.01));
        Ok(())
    }

    #[test]
    fn thin_shell_and_budget() -> Result<(), MeshError> {
        struct Shell;
        impl Field for Shell {
            fn sample(&self, p: Vec3) -> Result<f64, Error> {
                Ok((norm(p) - 0.43).abs() - 0.004)
            }
            fn bounds(&self, _: Aabb) -> Result<Interval, Error> {
                Err(Error::Unknown)
            }
        }
        let m = mesh(
            &Shell,
            SPACE,
            Settings {
                tolerance: 3.,
                ..DEFAULT
            },
        )?;
        assert_eq!(m.unresolved.len(), 8);
        assert!(m.triangles.is_empty());
        assert!(matches!(
            mesh(
                &Shell,
                SPACE,
                Settings {
                    max_cells: 10,
                    ..DEFAULT
                }
            ),
            Err(MeshError::Budget)
        ));
        Ok(())
    }
}
