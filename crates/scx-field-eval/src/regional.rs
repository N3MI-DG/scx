// Written for solidcorex.
//! Bounded snapshots of a field compiled for a specific closed region.
mod compact;
pub(super) mod ranges;
#[cfg(test)]
mod tests;

use super::{Aabb, Budget, Error, Evaluator, Field, Interval, MAX_BATCH, Stop, Vec3, completed};
use scx_field::{BatchError, SampleWork, charge};
use scx_num::vector3d::Point3;

/// A reduced CPU tape with a closed domain. Owns a snapshot of all constants.
/// Re-specialize the source after editing a study. No external bindings are captured.
pub struct Regional {
    plan: Evaluator<'static>,
    domain: Aabb,
    range: Interval,
    work: SampleWork,
}

impl Evaluator<'_> {
    /// Compile a region-specific field, charging once per source instruction.
    /// External providers return `Unsupported`. An unbounded or undefined
    /// intermediate returns `Unknown`, even on an apparently inactive branch.
    pub fn specialize(
        &self,
        cell: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Regional, Error> {
        self.compile_region(
            cell,
            completed(self.sample_work(), stop)?,
            budget,
            stop,
            false,
        )?
        .ok_or(Error::Defect)
    }

    // Depth rendering can discard empty slabs before allocating a local tape.
    pub(super) fn specialize_active(
        &self,
        cell: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Regional>, Error> {
        self.compile_region(
            cell,
            completed(self.sample_work(), stop)?,
            budget,
            stop,
            true,
        )
    }
    fn compile_region(
        &self,
        domain: Aabb,
        work: SampleWork,
        budget: &mut Budget,
        stop: &Stop,
        cull: bool,
    ) -> Result<Option<Regional>, Error> {
        domain.validate()?;
        charge(budget, stop, u64::from(work.units()))?;
        let ranges = completed(self.trace_ranges(domain, Some((budget, stop)), true), stop)?;
        let range = ranges.last().copied().ok_or(Error::Defect)?;
        if cull && range.lo > 0. {
            return completed(Ok(None), stop);
        }
        let plan = compact::reduce(self, &ranges, stop)?;
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(Some(Regional {
            plan,
            domain,
            range,
            work,
        }))
    }
}

impl Regional {
    /// Enclosure over the entire domain of this specialization.
    #[must_use]
    pub const fn range(&self) -> Interval {
        self.range
    }

    /// Remaining CPU instructions after dead branch elimination.
    #[must_use]
    pub fn instructions(&self) -> usize {
        self.plan.tape.len()
    }

    /// The cost charged per point is independent of spatial subdivision.
    #[must_use]
    pub const fn sample_work(&self) -> SampleWork {
        self.work
    }

    /// Further specialize this snapshot for a subregion.
    pub fn specialize(&self, cell: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Self, Error> {
        self.check_box(cell)?;
        self.plan
            .compile_region(cell, self.work, budget, stop, false)?
            .ok_or(Error::Defect)
    }

    fn check(&self, p: Vec3) -> Result<(), Error> {
        if self
            .domain
            .min
            .into_iter()
            .zip(p)
            .zip(self.domain.max)
            .all(|((a, x), b)| a <= x && x <= b)
        {
            Ok(())
        } else {
            Err(Error::Invalid)
        }
    }

    fn check_box(&self, b: Aabb) -> Result<(), Error> {
        b.validate()?;
        self.check(b.min)?;
        self.check(b.max)
    }

    /// Reserve the original logical work. Reject the entire job if a point
    /// escapes this closed region or cancellation is observed.
    pub fn batch_with_budget(
        &self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, BatchError> {
        if points.len() > MAX_BATCH {
            return Err(BatchError::Field(Error::Limit));
        }
        self.work.admit(points.len(), budget, stop)?;
        for p in points {
            stop.check().map_err(BatchError::Cancelled)?;
            self.check(p.to_array())?;
        }
        let result = self
            .plan
            .ordered_batch(points, Point3::to_array, &|| stop.is_set());
        stop.check().map_err(BatchError::Cancelled)?;
        result.map_err(BatchError::Field)
    }

    fn metered<T>(
        &self,
        budget: &mut Budget,
        stop: &Stop,
        run: impl FnOnce(&dyn Fn() -> bool) -> Result<T, Error>,
    ) -> Result<T, Error> {
        charge(budget, stop, u64::from(self.work.units()))?;
        completed(run(&|| stop.is_set()), stop)
    }
}

impl Field for Regional {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        self.check(p)?;
        self.plan.sample(p)
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        self.check(p)?;
        self.plan.gradient(p)
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        self.check_box(b)?;
        self.plan.bounds(b)
    }
    fn batch(&self, ps: &[Vec3]) -> Result<Vec<f64>, Error> {
        if ps.len() > MAX_BATCH {
            return Err(Error::Limit);
        }
        for &p in ps {
            self.check(p)?;
        }
        self.plan.batch(ps)
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        self.check(p)?;
        self.metered(budget, stop, |cancel| {
            self.plan
                .evaluate(p, false, &mut super::Scratch::default(), cancel, None)
                .map(|v| v.v)
        })
    }
    fn gradient_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        self.check(p)?;
        self.metered(budget, stop, |cancel| {
            let g = self
                .plan
                .evaluate(p, true, &mut super::Scratch::default(), cancel, None)?
                .grad?;
            if super::finite(g) {
                Ok(g)
            } else {
                Err(Error::Unknown)
            }
        })
    }
    fn bounds_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        self.check_box(b)?;
        charge(budget, stop, u64::from(self.work.units()))?;
        let ranges = completed(self.plan.trace_ranges(b, Some((budget, stop)), false), stop)?;
        completed(ranges.last().copied().ok_or(Error::Defect), stop)
    }
}
