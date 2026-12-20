// Written for SCX. Apache-2.0.
//! Point sampling against finished SCX geometry. A shortest-distance result is
//! a floating-point sample, not an interval certificate. In particular the
//! registry's proof-based keep-out check remains unsupported for this adapter.
use crate::NativeSolid;
use scx_bodyq::{BodyqError, PointClass, classify_point, closest_to_point};
use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_field::{Error, Vec3};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;

/// An owned, immutable solid snapshot in local millimetres.
pub struct BrepSolid {
    body: Brep,
    faces: Vec<FaceId>,
    query_budget: u64,
}

fn query_error(err: BodyqError) -> Error {
    match err {
        BodyqError::Exhausted { .. } | BodyqError::Cancelled => Error::Limit,
        BodyqError::Unsupported(_) => Error::Unsupported,
        _ => Error::Unknown,
    }
}

impl BrepSolid {
    /// Accept a previously validated, finished closed solid. Each face must
    /// separate material from void. Reject sheets, wires and standalone points.
    /// The caller remains responsible for geometric validity of the source.
    pub fn new(body: Brep, query_budget: u64) -> Result<Self, Error> {
        if body.faces().len() == 0
            || body
                .shells()
                .any(|s| s.wires().len() != 0 || s.lone_vertices().len() != 0)
            || body.regions().any(|r| r.is_outside() && r.is_solid())
            || body.faces().any(|face| {
                face.shell(FaceSide::Front).region().is_solid()
                    == face.shell(FaceSide::Back).region().is_solid()
            })
        {
            return Err(Error::Unsupported);
        }
        let faces = body.faces().map(Face::id).collect();
        Ok(Self {
            body,
            faces,
            query_budget,
        })
    }

    /// Query using a caller's work budget and cancellation flag shared across
    /// the nearest-point search and containment classification. A witness that
    /// is only an upper bound cannot define a signed distance. The kernel's
    /// coincidence band is ambiguous except where the computed distance is zero.
    pub fn query(&self, [x, y, z]: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        if ![x, y, z].into_iter().all(f64::is_finite) {
            return Err(Error::Invalid);
        }
        if stop.is_set() || budget.remaining() == 0 {
            return Err(Error::Limit);
        }
        let p = Point3::new(x, y, z);
        let hit = closest_to_point(&self.body, &self.faces, &[], p, budget, stop)
            .map_err(query_error)?
            .ok_or(Error::Unknown)?;
        let d = hit.distance.mm();
        if !hit.exact || !d.is_finite() || d < 0.0 {
            return Err(Error::Unknown);
        }
        match classify_point(&self.body, p, budget, stop).map_err(query_error)? {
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
    fn signed_distance(&self, p: Vec3) -> Result<f64, Error> {
        self.query(p, &mut Budget::new(self.query_budget), &Stop::new())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Registry;
    use scx_brep::{Document, op::PlainCx};
    use scx_field::Provider;
    use scx_num::{frame::Frame, units::Length};

    #[test]
    fn native_cylinder_signed_samples_and_clearance() -> Result<(), Error> {
        let made = scx_make::cylinder(
            &Frame::WORLD,
            Length::from_mm(3.0),
            Length::from_mm(7.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .map_err(|_| Error::Invalid)?;
        let src = BrepSolid::new(made.body, 100_000)?;
        assert_eq!(
            src.query([0., 2., 3.], &mut Budget::new(0), &Stop::new()),
            Err(Error::Limit)
        );
        assert_eq!(src.signed_distance([0., 20., 10.]), Err(Error::Unknown));
        // SCX returns an upper bound even above the cap at this point.
        assert_eq!(src.signed_distance([0., 2., 8.]), Err(Error::Unknown));
        assert_eq!(src.signed_distance([f64::NAN; 3]), Err(Error::Invalid));
        for (p, expected) in [([0., 2., 3.], -1.), ([0., 3., 3.], 0.), ([0., 4., 3.], 1.)] {
            assert!((src.signed_distance(p)? - expected).abs() < 1e-12);
        }
        let mut registry = Registry::new();
        registry.insert(1, 1, src, 0.25)?;
        assert!(registry.resolve(1, 1)?.sample([0., 3.25, 3.])?.abs() < 1e-12);
        assert_eq!(
            registry.inside_keepout(1, 1, [0., 4., 3.]),
            Err(Error::Unsupported)
        );
        Ok(())
    }
}
