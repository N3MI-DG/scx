// Written for solidcorex.
//! Caller-controlled admission for scalar and packed field samples.
use super::{Evaluator, MAX_BATCH};
use scx_field::{BatchError, Error, SampleWork};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};

impl Evaluator<'_> {
    /// Cost of one point on the compiled tape. External searches have
    /// data-dependent cost and cannot yet share the caller's budget.
    pub fn sample_work(&self) -> Result<SampleWork, Error> {
        if !self.packed {
            return Err(Error::Unsupported);
        }
        SampleWork::new(u32::try_from(self.tape.len()).map_err(|_| Error::Limit)?)
    }

    /// Evaluate a self-contained plan in binary64. Reserve all points once
    /// before sampling, poll inside the tape and discard interrupted results.
    /// A one-point slice uses the scalar path. See [`SampleWork::admit`].
    pub fn batch_with_budget(
        &self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, BatchError> {
        if points.len() > MAX_BATCH {
            return Err(BatchError::Field(Error::Limit));
        }
        self.sample_work()
            .map_err(BatchError::Field)?
            .admit(points.len(), budget, stop)?;
        let values = self.ordered_batch(points, |p| [p.x, p.y, p.z], &|| stop.is_set());
        stop.check().map_err(BatchError::Cancelled)?;
        values.map_err(BatchError::Field)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{Field, Graph, Node};

    #[test]
    fn scalar_packets_and_tails_charge_the_same_tape() -> Result<(), Error> {
        let graph = Graph {
            nodes: vec![Node::Y, Node::X, Node::Mul(1, 1), Node::Add(2, 1)],
            root: 3,
        };
        let eval = Evaluator::new(&graph, None)?;
        let stop = Stop::new();
        let mut budget = Budget::new(3 * 18);
        let points: Vec<_> = (0..17).map(|i| Point3::new(f64::from(i), 0., 0.)).collect();
        let expected = (0..17)
            .map(|i| eval.sample([f64::from(i), 0., 0.]))
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(
            eval.batch_with_budget(&points[..1], &mut budget, &stop),
            Ok(vec![0.])
        );
        assert_eq!(
            eval.batch_with_budget(&points, &mut budget, &stop),
            Ok(expected)
        );
        assert_eq!(budget.used(), 54);
        assert!(matches!(
            eval.batch_with_budget(&points, &mut budget, &stop),
            Err(BatchError::Exhausted(_))
        ));
        assert_eq!(budget.used(), 57);
        stop.set();
        assert!(matches!(
            eval.batch_with_budget(&points, &mut budget, &stop),
            Err(BatchError::Cancelled(_))
        ));
        assert_eq!(budget.used(), 57);
        Ok(())
    }

    #[test]
    fn admitted_errors_keep_the_reservation() -> Result<(), Error> {
        let eval = Evaluator::new(
            &Graph {
                nodes: vec![Node::X],
                root: 0,
            },
            None,
        )?;
        let mut budget = Budget::new(9);
        let points = [Point3::new(f64::NAN, 0., 0.); 9];
        assert_eq!(
            eval.batch_with_budget(&points, &mut budget, &Stop::new()),
            Err(BatchError::Field(Error::Invalid))
        );
        assert_eq!(budget.used(), 9);
        let external = Evaluator::new(
            &Graph {
                nodes: vec![Node::External { id: 1, revision: 1 }],
                root: 0,
            },
            None,
        )?;
        assert_eq!(external.sample_work(), Err(Error::Unsupported));
        Ok(())
    }
}
