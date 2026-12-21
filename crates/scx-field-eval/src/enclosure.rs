// Written for solidcorex.
//! Conservative field bounds with shared accounting.
use super::{
    Aabb, Error, Evaluator, Field, Frame, Instruction, Interval, Ivl, Meter, Op, at, transpose,
};

// Enclose the pullback R^T (p-t) in local coordinates. Each subtraction,
// multiplication and addition widens by one ULP under ordinary binary64
// rounding. Reject overflow instead of pruning from nonfinite bounds.
fn pullback(f: &Frame, b: Aabb) -> Result<Aabb, Error> {
    let mut out = Aabb {
        min: [0.; 3],
        max: [0.; 3],
    };
    for ((min, max), col) in out
        .min
        .iter_mut()
        .zip(&mut out.max)
        .zip(transpose(f.rotation))
    {
        let mut sum = Ivl::from(0.);
        for (((a, b), offset), c) in b.min.into_iter().zip(b.max).zip(f.translation).zip(col) {
            let shifted = Ivl::new(a, b).sub_ulp(Ivl::from(offset));
            sum = sum.add_ulp(shifted.mul_ulp(Ivl::from(c)));
        }
        *min = sum.lo;
        *max = sum.hi;
    }
    out.validate().map_err(|_| Error::Unknown)?;
    Ok(out)
}

impl Evaluator<'_> {
    // Bind once per reachable occurrence before a fallible frame pullback.
    // A soft resolution failure must not mask another asset's missing revision.
    pub(super) fn bindings(&self, meter: &Meter) -> Result<Vec<(usize, &dyn Field)>, Error> {
        let mut bindings = Vec::new();
        if self.packed {
            return Ok(bindings);
        }
        let mut uncertain = None;
        for (frame, ins, _) in &self.tape {
            if let Some((_, stop)) = meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            if matches!(ins, Instruction::External(..)) {
                match self.leaf(ins) {
                    Ok(field) => bindings.push((*frame, field)),
                    Err(e @ (Error::Unknown | Error::Unsupported)) => {
                        uncertain.get_or_insert(e);
                    }
                    Err(e) => return Err(e),
                }
            }
        }
        if let Some(e) = uncertain {
            return Err(e);
        }
        Ok(bindings)
    }

    // Check every provider before any soft failure can short-circuit a Boolean.
    fn external_ranges(
        bindings: Vec<(usize, &dyn Field)>,
        boxes: &[Aabb],
        meter: &mut Meter,
    ) -> Result<Vec<Interval>, Error> {
        let mut results = Vec::with_capacity(bindings.len());
        let mut uncertain = None;
        for (frame, field) in bindings {
            if let Some((_, stop)) = meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            let cell = at(boxes, frame)?;
            let range = match meter {
                Some((budget, stop)) => field.bounds_with(cell, budget, stop),
                None => field.bounds(cell),
            };
            match range {
                Ok(interval) => results.push(interval),
                Err(e @ (Error::Unknown | Error::Unsupported)) => {
                    uncertain.get_or_insert(e);
                }
                Err(e) => return Err(e),
            }
        }
        if let Some(e) = uncertain {
            return Err(e);
        }
        Ok(results)
    }

    pub(super) fn enclose(&self, b: Aabb, mut meter: Meter) -> Result<Interval, Error> {
        b.validate()?;
        if let Some((budget, stop)) = &mut meter {
            scx_field::charge(budget, stop, self.tape.len() as u64)?;
        }
        self.trace_ranges(b, meter, false)?
            .last()
            .copied()
            .ok_or(Error::Invalid)
    }

    // The caller validates the domain and reserves instruction work. When
    // specializing, also cover the CPU's scaled primitive calculations.
    pub(super) fn trace_ranges(
        &self,
        b: Aabb,
        mut meter: Meter,
        execution: bool,
    ) -> Result<Vec<Interval>, Error> {
        let bindings = self.bindings(&meter)?;
        let mut boxes = Vec::with_capacity(self.frames.len() + 1);
        boxes.push(b);
        for f in &self.frames {
            if let Some((_, stop)) = &meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            boxes.push(pullback(f, at(&boxes, f.parent)?)?);
        }
        let mut external = Self::external_ranges(bindings, &boxes, &mut meter)?.into_iter();
        let mut ranges = Vec::<Interval>::with_capacity(self.tape.len());
        for (frame, ins, _) in &self.tape {
            if let Some((_, stop)) = &meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            let range = match *ins {
                Instruction::Scalar(op, i, j) => op.range(at(&boxes, *frame)?, &ranges, i, j)?,
                Instruction::Boolean(op, i, j) => {
                    let a = at(&ranges, i)?;
                    let b = at(&ranges, j)?;
                    match op {
                        Op::Union => Interval {
                            lo: a.lo.min(b.lo),
                            hi: a.hi.min(b.hi),
                        },
                        Op::Intersection => Interval {
                            lo: a.lo.max(b.lo),
                            hi: a.hi.max(b.hi),
                        },
                        Op::Difference => Interval {
                            lo: a.lo.max(-b.hi),
                            hi: a.hi.max(-b.lo),
                        },
                    }
                }
                Instruction::Rotate(i, _) => at(&ranges, i)?,
                Instruction::External(..) => external.next().ok_or(Error::Defect)?,
                _ if execution => super::regional::ranges::primitive(ins, at(&boxes, *frame)?)?,
                _ => self.leaf(ins)?.bounds(at(&boxes, *frame)?)?,
            };
            if !range.lo.is_finite() || !range.hi.is_finite() || range.lo > range.hi {
                return Err(Error::Unknown);
            }
            ranges.push(range);
        }
        Ok(ranges)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Budget, Graph, Node, Provider, Stop, Vec3};
    use std::sync::atomic::{AtomicUsize, Ordering};

    struct Asset(AtomicUsize);
    impl Provider for Asset {
        fn resolve(&self, _: u64, revision: u64) -> Result<&dyn Field, Error> {
            self.0.fetch_add(1, Ordering::Relaxed);
            match revision {
                1 => Ok(self),
                2 => Err(Error::Unknown),
                _ => Err(Error::Missing),
            }
        }
    }
    impl Field for Asset {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn bounds(&self, _: Aabb) -> Result<Interval, Error> {
            Err(Error::Defect)
        }
    }

    #[test]
    fn uncertain_resolution_cannot_hide_stale_revision() -> Result<(), Error> {
        let graph = Graph {
            nodes: vec![
                Node::External { id: 7, revision: 2 },
                Node::External { id: 8, revision: 3 },
                Node::Union(0, 1),
            ],
            root: 2,
        };
        let asset = Asset(AtomicUsize::new(0));
        let plan = Evaluator::new(&graph, Some(&asset))?;
        let cell = Aabb {
            min: [0.; 3],
            max: [1.; 3],
        };
        assert_eq!(plan.candidate_cells(&[], 0.), Err(Error::Missing));
        assert_eq!(plan.candidate_cells(&[cell], 0.), Err(Error::Missing));
        Ok(())
    }

    #[test]
    fn overflow_cannot_hide_unresolved_bindings() -> Result<(), Error> {
        let graph = Graph {
            nodes: vec![
                Node::External { id: 7, revision: 1 },
                Node::Rigid {
                    child: 0,
                    rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
                    translation: [-f64::MAX / 2., 0., 0.],
                },
            ],
            root: 1,
        };
        let cell = Aabb {
            min: [f64::MAX, 0., 0.],
            max: [f64::MAX, 0., 0.],
        };
        let unbound = Evaluator::new(&graph, None)?;
        assert_eq!(unbound.candidate_cells(&[], 0.), Err(Error::Missing));
        assert_eq!(unbound.candidate_cells(&[cell], 0.), Err(Error::Missing));
        let stop = Stop::new();
        let mut budget = Budget::new(2);
        assert_eq!(
            unbound.bounds_with(cell, &mut budget, &stop),
            Err(Error::Missing)
        );
        assert_eq!(budget.used(), 2);

        let asset = Asset(AtomicUsize::new(0));
        let bound = Evaluator::new(&graph, Some(&asset))?;
        assert_eq!(bound.bounds(cell), Err(Error::Unknown));
        assert_eq!(bound.candidate_cells(&[cell], 0.), Ok(vec![0]));
        let mut budget = Budget::new(2);
        assert_eq!(
            bound.candidate_cells_with_budget(&[cell], 0., &mut budget, &stop),
            Ok(vec![0])
        );
        assert_eq!(budget.used(), 2);
        assert_eq!(
            bound.bounds_with(cell, &mut budget, &stop),
            Err(Error::Limit)
        );
        assert_eq!(budget.used(), 4);
        stop.set();
        assert_eq!(
            bound.bounds_with(cell, &mut budget, &stop),
            Err(Error::Cancelled)
        );
        assert_eq!(budget.used(), 4);
        assert_eq!(asset.0.load(Ordering::Relaxed), 3);
        Ok(())
    }
}
