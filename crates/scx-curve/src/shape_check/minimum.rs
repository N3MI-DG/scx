// Written for solidcorex. Apache-2.0.
//! The plain types the Sample arm of tests 12 and 14 hands the global solve
//! ([`super::sampled`]): the curve named in a solution, and an objective with no value.

use scx_algo::error::EvalError;
use scx_algo::solution::SolutionObject;
use scx_num::extent1d::Extent1d;

/// The curve in a solution: its parameter's interval is the curve's domain (the pin's
/// solutions name the curve, whose natural interval `IdenticalSolutions` reads).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Named(pub(crate) Extent1d);

impl SolutionObject for Named {
    fn parameter_count(&self) -> Option<usize> {
        Some(1)
    }

    fn parameter_interval(&self, axis: usize) -> Option<Extent1d> {
        (axis == 0).then_some(self.0)
    }

    /// Read only by a ray's trim, which a minimisation never asks.
    fn tolerance(&self) -> f64 {
        0.0
    }
}

/// An objective the curve has no value of at a parameter.
#[derive(Clone, Copy, Debug)]
pub(super) struct NoValue;

impl core::fmt::Display for NoValue {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("no value of the objective here")
    }
}

impl EvalError for NoValue {
    fn ends_solve(&self) -> bool {
        false
    }

    fn passes_through(&self) -> bool {
        false
    }

    fn never_ignored(&self) -> bool {
        false
    }
}
