// Written for solidcorex.
//! Enclose the volume of negative material in a closed query box.
//! Subdivision planes have zero volume. Sum disjoint interiors with
//! outward rounding. Unclassified cells contribute [0, their full volume].
use super::{Aabb, Error, Field, Interval, Ivl};
use std::collections::VecDeque;

/// Conditional on the provider enclosing the whole real field in each cell.
#[derive(Clone, Copy, Debug)]
pub struct VolumeReport {
    /// Lower and upper volume bounds within the supplied box, in cubic mm.
    pub volume: Interval,
    /// Number of calls to `Field::bounds`.
    pub queries: usize,
    /// Remaining boxes including possible boundary, undefined and budget cases.
    pub unresolved: usize,
}

fn size(cell: Aabb) -> Result<Ivl, Error> {
    let mut volume = Ivl::from(1.);
    for (lo, hi) in cell.min.into_iter().zip(cell.max) {
        let width = Ivl::from(hi).sub_ulp(Ivl::from(lo));
        volume = volume.mul_ulp(width);
    }
    if !volume.is_finite() {
        return Err(Error::Unknown);
    }
    Ok(Ivl::new(volume.lo.max(0.), volume.hi))
}

/// Measure a stable field without a mesh. Never interpret a sampled sign as
/// coverage. The box need not contain the entire shape. Tolerance is the
/// requested maximum coordinate width for boundary cells in millimetres.
/// The hard query limit bounds memory and work. At exhaustion, count every
/// pending box against the upper bound. Unsupported or unknown ranges remain
/// unresolved. Other provider errors, including stale references, abort.
pub fn volume_enclosure(
    field: &dyn Field,
    domain: Aabb,
    tolerance: f64,
    budget: usize,
) -> Result<VolumeReport, Error> {
    domain.validate()?;
    if !tolerance.is_finite() || tolerance <= 0. || budget == 0 {
        return Err(Error::Invalid);
    }
    let mut cells = VecDeque::from([domain]);
    let mut sum = Ivl::from(0.);
    let mut queries = 0;
    let mut unresolved = 0;
    while let Some(cell) = cells.pop_front() {
        if queries < budget {
            queries += 1;
            match field.bounds(cell) {
                Ok(r)
                    if r.lo.is_nan()
                        || r.hi.is_nan()
                        || r.lo > r.hi
                        || r.lo == f64::INFINITY
                        || r.hi == f64::NEG_INFINITY =>
                {
                    return Err(Error::Invalid);
                }
                Ok(r) if r.lo >= 0. => continue,
                Ok(r) if r.hi < 0. => {
                    sum = sum.add_ulp(size(cell)?);
                    continue;
                }
                Err(Error::Unsupported) => (),
                Ok(_) | Err(Error::Unknown) => {
                    let mut longest = tolerance;
                    let mut split = None;
                    for (axis, (lo, hi)) in cell.min.into_iter().zip(cell.max).enumerate() {
                        let mid = lo.midpoint(hi);
                        if hi - lo > longest && lo < mid && mid < hi {
                            longest = hi - lo;
                            split = Some((axis, mid));
                        }
                    }
                    if let Some((axis, mid)) = split {
                        let mut left = cell;
                        let mut right = cell;
                        *left.max.get_mut(axis).ok_or(Error::Invalid)? = mid;
                        *right.min.get_mut(axis).ok_or(Error::Invalid)? = mid;
                        cells.push_back(left);
                        cells.push_back(right);
                        continue;
                    }
                }
                Err(e) => return Err(e),
            }
        }
        unresolved += 1;
        sum = sum.add_ulp(Ivl::new(0., size(cell)?.hi));
    }
    if !sum.is_finite() {
        return Err(Error::Unknown);
    }
    Ok(VolumeReport {
        volume: Interval {
            lo: sum.lo.max(0.),
            hi: sum.hi,
        },
        queries,
        unresolved,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{BoxField, Sphere, Vec3};
    #[test]
    fn enclose_and_refine() -> Result<(), Error> {
        let cube = Aabb {
            min: [-1.5; 3],
            max: [1.5; 3],
        };
        let ball = Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        let exact = 4. * std::f64::consts::PI / 3.;
        let mut width = f64::INFINITY;
        for budget in [1, 1000, 100_000] {
            let report = volume_enclosure(&ball, cube, 0.05, budget)?;
            assert!(report.queries <= budget);
            let r = report.volume;
            assert!(r.lo <= exact && r.hi >= exact && r.hi - r.lo < width);
            width = r.hi - r.lo;
        }
        let block = BoxField {
            center: [0.; 3],
            half: [2.; 3],
        };
        let r = volume_enclosure(&block, cube, 0.1, 10)?;
        assert_eq!(r.unresolved, 0);
        assert!(r.volume.lo <= 27. && r.volume.hi >= 27. && r.volume.hi - r.volume.lo < 1e-12);
        Ok(())
    }
    #[test]
    fn unavailable_bounds_are_not_empty() -> Result<(), Error> {
        struct NoBounds;
        impl Field for NoBounds {
            fn sample(&self, _: Vec3) -> Result<f64, Error> {
                Ok(1.)
            }
        }
        let r = volume_enclosure(
            &NoBounds,
            Aabb {
                min: [0.; 3],
                max: [2.; 3],
            },
            0.1,
            10,
        )?;
        assert_eq!(r.unresolved, 1);
        assert!(r.volume.lo == 0. && r.volume.hi >= 8.);
        Ok(())
    }
}
