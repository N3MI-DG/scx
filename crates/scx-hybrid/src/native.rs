// Written for solidcorex. Apache-2.0.
//! Queries on finished SCX geometry. Point samples use the kernel's floating
//! point inversions. Cell bounds use only conservative geometric enclosures.
mod primitive;
use crate::{NativeSolid, finite, point};
use primitive::Primitive;
use scx_bodyq::{
    BodyqError, PointClass, classify_point, closest_to_point, cylinder_face, face_uv, outward_plane,
};
use scx_brep::{Brep, Document, Entity, Face, FaceId, FaceSide, UvSide};
use scx_field::{Aabb, Error, Interval, Vec3};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::Point3;

/// Boundary witness in the source's local frame. Ties select one member in
/// kernel order and do not imply a unique closest point or normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Witness {
    /// Original B-rep entity, meaningful only within this snapshot.
    pub member: Entity,
    /// Boundary point in millimetres.
    pub point: Vec3,
    /// Unsigned distance in millimetres.
    pub distance: f64,
    /// Whether this is the global minimum according to the numerical query.
    /// If false, only an upper estimate is available. Neither case is a
    /// floating-point error certificate.
    pub exact: bool,
}

/// An owned, immutable solid snapshot in local millimetres.
pub struct BrepSolid {
    body: Brep,
    faces: Vec<FaceId>,
    query_budget: u64,
    bounds: Aabb,
    primitive: Option<Primitive>,
}

fn query_error(err: BodyqError) -> Error {
    match err {
        BodyqError::Exhausted { .. } | BodyqError::Cancelled => Error::Limit,
        BodyqError::Unsupported(_) => Error::Unsupported,
        _ => Error::Unknown,
    }
}

fn xyz(p: Point3) -> Vec3 {
    [p.x, p.y, p.z]
}

impl BrepSolid {
    /// Accept a validated closed solid, including one read by `scx-step`.
    /// Reject unbounded solids, sheets, wires and standalone points. Recheck
    /// orientation if it was skipped on import. The caller is still responsible
    /// for geometric validity, including absence of self-intersections.
    pub fn new(body: Brep, query_budget: u64) -> Result<Self, Error> {
        if body.faces().len() == 0
            || body
                .shells()
                .any(|s| s.wires().len() != 0 || s.lone_vertices().len() != 0)
            || body.outside().is_solid()
            || body.faces().any(|face| {
                face.shell(FaceSide::Front).region().is_solid()
                    == face.shell(FaceSide::Back).region().is_solid()
            })
        {
            return Err(Error::Unsupported);
        }
        let doc = Document::with_resolution(body.resolution());
        let (body, _) = body.into_draft().finish(&doc).map_err(|_| Error::Unknown)?;
        let bx = body.bounding_box().ok_or(Error::Unsupported)?;
        let bounds = Aabb {
            min: xyz(bx.min()),
            max: xyz(bx.max()),
        };
        bounds.validate().map_err(|_| Error::Unknown)?;
        let faces = body.faces().map(Face::id).collect();
        Ok(Self {
            primitive: Primitive::recognize(&body),
            body,
            faces,
            query_budget,
            bounds,
        })
    }

    /// Access the unchanged native geometry for topology and display.
    #[must_use]
    pub fn body(&self) -> &Brep {
        &self.body
    }

    /// Conservative local box including source accuracy and resolution.
    #[must_use]
    pub fn spatial_bounds(&self) -> Aabb {
        self.bounds
    }

    /// Find a boundary witness even if the global minimum is uncertain.
    pub fn closest(&self, p: Vec3) -> Result<Witness, Error> {
        self.closest_with(p, &mut Budget::new(self.query_budget), &Stop::new())
    }

    /// As [`Self::closest`], with caller-managed cancellation and work.
    pub fn closest_with(
        &self,
        p: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Witness, Error> {
        point(p)?;
        if stop.is_set() || budget.remaining() == 0 {
            return Err(Error::Limit);
        }
        let [x, y, z] = p;
        let p = Point3::new(x, y, z);
        let hit = closest_to_point(&self.body, &self.faces, &[], p, budget, stop)
            .map_err(query_error)?
            .ok_or(Error::Unknown)?;
        let distance = finite(hit.distance.mm())?;
        if !hit.point.is_finite() || distance < 0.0 {
            return Err(Error::Unknown);
        }
        Ok(Witness {
            member: hit.member,
            point: xyz(hit.point),
            distance,
            exact: hit.exact
                || self.primitive.as_ref().is_some_and(|shape| {
                    shape.matches_projection(xyz(p), xyz(hit.point), distance)
                })
                || self.boundary_minima_checked(p, budget, stop)?,
        })
    }

    // closest_to_point already checked every trim edge for each exterior
    // foot. To promote its upper estimate, exclude *every* competing interior
    // minimum. On a cylinder, differentiation in the axial parameter v gives
    // 2(v - v_foot) for squared distance, even on the axis. If v_foot is
    // outside the entire trim window, a minimum must be on a trim edge.
    fn boundary_minima_checked(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        for face in self.body.faces() {
            if stop.is_set() {
                return Err(Error::Limit);
            }
            let id = face.id();
            let foot = face_uv(&self.body, id, p, budget, stop).map_err(query_error)?;
            match foot.side {
                Some(UvSide::Inside) => continue,
                Some(UvSide::Outside) if face.uses().next().is_some() => (),
                _ => return Ok(false),
            }
            if outward_plane(&self.body, id).is_ok() {
                continue;
            }
            if cylinder_face(&self.body, id).is_err() {
                return Ok(false);
            }
            let uv = face.uv_box().ok_or(Error::Unknown)?;
            let zone = self.body.resolution().zone().mm();
            if !(foot.uv.y < uv.min().y - zone || foot.uv.y > uv.max().y + zone) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Signed point estimate with a shared budget. Upper estimates and the
    /// kernel's nonzero coincidence band never determine a signed result.
    pub fn query(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        // Skip global inversion only when native supports give an analytic
        // distance and the entire point interval clears the coincidence band.
        if let Some(shape) = &self.primitive {
            point(p)?;
            if stop.is_set() {
                return Err(Error::Limit);
            }
            budget.charge(1).map_err(|_| Error::Limit)?;
            let range = shape.bounds(Aabb { min: p, max: p })?;
            let zone = self.body.resolution().zone().mm();
            if range.lo > zone || range.hi < -zone {
                return shape.sample(p);
            }
        }
        let hit = self.closest_with(p, budget, stop)?;
        let d = hit.distance;
        if !hit.exact {
            return Err(Error::Unknown);
        }
        let [x, y, z] = p;
        match classify_point(&self.body, Point3::new(x, y, z), budget, stop).map_err(query_error)? {
            PointClass::On(_) if d == 0.0 => Ok(0.0),
            PointClass::In(r) if d > 0.0 => {
                let region = self.body.region(r).ok_or(Error::Unknown)?;
                Ok(if region.is_solid() { -d } else { d })
            }
            _ => Err(Error::Unknown),
        }
    }
}

impl NativeSolid for BrepSolid {
    fn as_brep(&self) -> Option<&Self> {
        Some(self)
    }
    fn signed_distance(&self, p: Vec3) -> Result<f64, Error> {
        self.query(p, &mut Budget::new(self.query_budget), &Stop::new())
    }

    fn normal(&self, p: Vec3) -> Result<Vec3, Error> {
        point(p)?;
        let shape = self.primitive.as_ref().ok_or(Error::Unsupported)?;
        self.signed_distance(p)?;
        shape.gradient(p)
    }

    fn distance_range(&self, cell: Aabb) -> Result<Interval, Error> {
        cell.validate()?;
        if let Some(shape) = &self.primitive {
            let range = shape.bounds(cell)?;
            let zone = self.body.resolution().zone().mm();
            return Ok(Interval {
                lo: finite((range.lo - zone).next_down())?,
                hi: finite((range.hi + zone).next_up())?,
            });
        }
        // The solid lies inside each box halfspace. Signed distance is
        // monotone under inclusion, so each plane provides a lower bound,
        // including for interior points. Any boundary point is in the box,
        // giving an upper bound by the farthest possible separation.
        let mut lo = f64::NEG_INFINITY;
        let mut far = [0.0; 3];
        let mut separation = 0.0;
        let axes = |b: Aabb| b.min.into_iter().zip(b.max).map(|(a, b)| Ivl::new(a, b));
        for ((query, source), span) in axes(cell).zip(axes(self.bounds)).zip(&mut far) {
            let gap = query.sub_ulp(source);
            if !gap.is_finite() {
                return Err(Error::Unknown);
            }
            lo = lo.max(gap.lo).max(-gap.hi);
            if gap.mig() > 0.0 {
                // Strict separation on several axes gives a stronger
                // Euclidean bound than the strongest single halfspace.
                separation = hypot(separation, gap.mig()).next_down();
            }
            *span = gap.mag();
        }
        Ok(Interval {
            lo: if separation > 0.0 {
                lo.max(separation)
            } else {
                lo
            },
            hi: finite(norm3_upper(far))?,
        })
    }
}

#[cfg(test)]
mod tests;
