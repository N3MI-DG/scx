// Written for solidcorex.
//! Independent checks for generated or externally edited triangle data.
use super::{Aabb, Error, Field, Mesh, MeshError, Vec3, sub};
use scx_field::Metric;
use std::collections::BTreeMap;

impl Mesh {
    pub(super) fn triangle(&self, ids: [u32; 3]) -> Result<[Vec3; 3], MeshError> {
        let [Some(a), Some(b), Some(c)] = ids.map(|i| self.vertices.get(i as usize).copied())
        else {
            return Err(MeshError::InvalidInput);
        };
        if [a, b, c].into_iter().flatten().all(f64::is_finite) {
            Ok([a, b, c])
        } else {
            Err(MeshError::InvalidInput)
        }
    }

    /// Test for a nonempty closed oriented triangle manifold with no reported
    /// unresolved cells. Checks indexed connectivity and rejects numerically
    /// degenerate triangles. Does not rule out self-intersections, missed
    /// features, reversed components or coincident sheets.
    pub fn is_closed_preview(&self) -> bool {
        if !self.unresolved.is_empty() || self.triangles.is_empty() {
            return false;
        }
        // Each oriented triangle contributes one directed arc to the link
        // of each vertex. Each link must be a single simple cycle. This also
        // catches bow ties that a two-triangles-per-edge test would miss.
        let mut links = vec![BTreeMap::new(); self.vertices.len()];
        for &[a, b, c] in &self.triangles {
            let Ok([p, q, r]) = self.triangle([a, b, c]) else {
                return false;
            };
            let [x, y, z] = sub(q, p);
            let [u, v, w] = sub(r, p);
            let normal = [y * w - z * v, z * u - x * w, x * v - y * u];
            if !normal.into_iter().all(f64::is_finite) || normal == [0.; 3] {
                return false;
            }
            for (i, j, k) in [(a, b, c), (b, c, a), (c, a, b)] {
                let Some(link) = links.get_mut(i as usize) else {
                    return false;
                };
                if link.insert(j, k).is_some() {
                    return false;
                }
            }
        }
        links.into_iter().all(|mut link| {
            if link.len() < 3 {
                return false;
            }
            let Some((&start, _)) = link.first_key_value() else {
                return false;
            };
            let mut next = start;
            while let Some(v) = link.remove(&next) {
                next = v;
            }
            next == start && link.is_empty()
        })
    }

    /// Upper bound on distance from every triangle point to the field surface,
    /// conditional on exact signed-distance semantics and conservative provider
    /// intervals. Encloses whole triangles, including interiors. This one-way
    /// bound says nothing about missed surface patches or mesh topology.
    pub fn surface_distance_bound(&self, field: &dyn Field) -> Result<f64, MeshError> {
        if field.metric() != Metric::SignedDistance {
            return Err(MeshError::Field(Error::Unsupported));
        }
        if self.triangles.is_empty() {
            return Err(MeshError::Field(Error::Unknown));
        }
        let mut upper = 0.0_f64;
        for &ids in &self.triangles {
            let [a, b, c] = self.triangle(ids)?;
            let mut bounds = Aabb { min: a, max: a };
            for ((lo, hi), (x, y)) in bounds
                .min
                .iter_mut()
                .zip(&mut bounds.max)
                .zip(b.into_iter().zip(c))
            {
                *lo = lo.min(x).min(y);
                *hi = hi.max(x).max(y);
            }
            let range = field.bounds(bounds).map_err(MeshError::Field)?;
            if range.lo.is_nan() || range.hi.is_nan() || range.lo > range.hi {
                return Err(MeshError::InvalidInput);
            }
            upper = upper.max(range.lo.abs()).max(range.hi.abs());
        }
        if !upper.is_finite() {
            return Err(MeshError::Field(Error::Unknown));
        }
        Ok(upper)
    }
}
