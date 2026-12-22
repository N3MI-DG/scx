// Written for solidcorex.
//! Reverse-mode differentiation of a scalar field with respect to study constants.
use super::Study;
use crate::{
    Answer, Error, Evaluator, Id, Instruction, Op, QueryError, Scalar, Scratch, Value, at,
};
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    vector3d::Point3,
};

#[derive(Clone, Copy)]
pub(super) enum Activity {
    Fixed,
    Parameter(usize),
    Derived,
}

// Activity is structural and therefore survives Study::set. A spatial kink
// such as abs(y) at the root of a wing can be constant in parameter space.
pub(super) fn dependencies(
    plan: &Evaluator<'_>,
    parameters: &[(Id, Vec<usize>)],
) -> Result<Vec<Activity>, Error> {
    let mut active = vec![Activity::Fixed; plan.tape.len()];
    for (param, (_, slots)) in parameters.iter().enumerate() {
        for &slot in slots {
            *active.get_mut(slot).ok_or(Error::Defect)? = Activity::Parameter(param);
        }
    }
    for (i, (_, op, _)) in plan.tape.iter().enumerate() {
        let varies = |slot| !matches!(active.get(slot), Some(Activity::Fixed));
        let depends = match *op {
            Instruction::Scalar(_, a, b) => a.is_some_and(varies) || b.is_some_and(varies),
            Instruction::Rotate(a, _) => varies(a),
            Instruction::Boolean(_, a, b) => varies(a) || varies(b),
            Instruction::Sphere(_) | Instruction::Block(_) | Instruction::External(..) => false,
        };
        if depends {
            *active.get_mut(i).ok_or(Error::Defect)? = Activity::Derived;
        }
    }
    Ok(active)
}

impl Study<'_> {
    /// Evaluate the field and its partial derivatives in parameter declaration
    /// order, holding the world point and provider snapshots fixed. The first
    /// component is the field value. These are numerical sensitivities.
    ///
    /// One primal traversal and one reverse traversal each cost one unit per
    /// tape slot. The reverse pass skips provider calls. Parameter-dependent
    /// active kinks, ambiguous branches and nonfinite results are undecided.
    /// So is a product or quotient of nonzero values that rounds to zero
    /// below the root, whether or not it depends on a parameter.
    pub fn parameter_gradient_at(
        &self,
        point: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Answer<(f64, Vec<f64>)>, QueryError> {
        let mut scratch = Scratch::default();
        let result = self
            .plan
            .metered(point.to_array(), false, &mut scratch, budget, stop)
            .and_then(|v| {
                scratch.node = None;
                scx_field::charge(budget, stop, self.plan.tape.len() as u64)?;
                let partials = self.reverse(&mut scratch, stop)?;
                Ok((v.v, partials))
            });
        match crate::completed(result, stop) {
            Ok(v) => Ok(Answer::Value(v)),
            Err(Error::Unknown) => Ok(Answer::Undecided { node: scratch.node }),
            Err(cause) => Err(QueryError {
                cause,
                node: scratch.node,
            }),
        }
    }

    // A stored zero reads as a true zero from here on: as a fixed factor it
    // erases a slope, and in a Boolean it can pick the branch. So look at the
    // whole tape, fixed slots included, and name the first loss. Nothing on
    // the tape uses the root, and its adjoints read only its operands.
    fn refuse_lost_values(&self, scratch: &mut Scratch, stop: &Stop) -> Result<(), Error> {
        let (_, below_root) = self.plan.tape.split_last().ok_or(Error::Defect)?;
        for (slot, (_, op, id)) in below_root.iter().enumerate() {
            if slot % 32 == 0 {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            if at(&scratch.values, slot)?.v == 0. && rounded_to_zero(op, &scratch.values)? {
                scratch.node = Some(*id);
                return Err(Error::Unknown);
            }
        }
        Ok(())
    }

    fn reverse(&self, scratch: &mut Scratch, stop: &Stop) -> Result<Vec<f64>, Error> {
        self.refuse_lost_values(scratch, stop)?;
        let mut derivatives = vec![0.; self.parameters.len()];
        // None means the current CSG branch did not contribute. A computed
        // zero is distinct, since a singular child might need investigation.
        let mut weights = vec![None; self.plan.tape.len()];
        *weights.last_mut().ok_or(Error::Defect)? = Some(1.);
        for (slot, (_, op, id)) in self.plan.tape.iter().enumerate().rev() {
            scratch.node = Some(*id);
            if slot % 32 == 0 {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            let activity = at(&self.activity, slot)?;
            if matches!(activity, Activity::Fixed) {
                continue;
            }
            let value = at(&scratch.values, slot)?.v;
            // sqrt(p) can be outside its domain after an arbitrarily small
            // parameter edit, even on a discarded side of a Boolean.
            if value == 0. && matches!(op, Instruction::Scalar(Scalar::Sqrt, ..)) {
                return Err(Error::Unknown);
            }
            let Some(w) = at(&weights, slot)? else {
                continue;
            };
            if let Activity::Parameter(k) = activity {
                accumulate(derivatives.get_mut(k).ok_or(Error::Defect)?, w)?;
                continue;
            }
            let push = |k, delta: Result<f64, Error>| {
                if !matches!(at(&self.activity, k)?, Activity::Fixed) {
                    accumulate(
                        weights.get_mut(k).ok_or(Error::Defect)?.get_or_insert(0.),
                        delta?,
                    )?;
                }
                Ok(())
            };
            propagate(op, value, w, &scratch.values, push)?;
        }
        Ok(derivatives)
    }
}

// Whether an instruction whose stored value is zero has a nonzero exact value.
fn rounded_to_zero(instruction: &Instruction, values: &[Value]) -> Result<bool, Error> {
    let Instruction::Scalar(op, Some(a), Some(b)) = *instruction else {
        return Ok(false);
    };
    Ok(match op {
        Scalar::Mul => at(values, a)?.v != 0. && at(values, b)?.v != 0.,
        Scalar::Div => at(values, a)?.v != 0.,
        _ => false,
    })
}

fn accumulate(dest: &mut f64, delta: f64) -> Result<(), Error> {
    *dest += delta;
    if dest.is_finite() {
        Ok(())
    } else {
        Err(Error::Unknown)
    }
}

fn propagate(
    instruction: &Instruction,
    value: f64,
    w: f64,
    values: &[Value],
    mut push: impl FnMut(usize, Result<f64, Error>) -> Result<(), Error>,
) -> Result<(), Error> {
    // An adjoint that underflows here can grow back into range farther
    // down the tape. Discard only errors on structurally fixed operands.
    let scaled_weight = |result: f64, factor: f64| {
        if result == 0. && w != 0. && factor != 0. {
            Err(Error::Unknown)
        } else {
            Ok(result)
        }
    };
    match *instruction {
        Instruction::Rotate(child, _) => push(child, Ok(w)),
        Instruction::Boolean(op, a, b) => {
            let sign = if matches!(op, Op::Difference) {
                -1.
            } else {
                1.
            };
            let lhs = at(values, a)?.v;
            let rhs = sign * at(values, b)?.v;
            if lhs == rhs {
                if a == b && sign == 1. {
                    return push(a, Ok(w));
                }
                return Err(Error::Unknown);
            }
            if (lhs < rhs) == matches!(op, Op::Union) {
                push(a, Ok(w))
            } else {
                push(b, Ok(sign * w))
            }
        }
        Instruction::Scalar(op, Some(a), Some(b)) => {
            let u = at(values, a)?.v;
            let v = at(values, b)?.v;
            let (da, db) = match op {
                Scalar::Add => (Ok(w), Ok(w)),
                Scalar::Sub => (Ok(w), Ok(-w)),
                Scalar::Mul => (scaled_weight(w * v, v), scaled_weight(w * u, u)),
                Scalar::Div => {
                    // Form -w * (u/v) / v without squaring the divisor.
                    // Prefer the shared scaled weight unless scaling loses
                    // precision before the second multiplication.
                    let scaled = w / v;
                    let db = if scaled.is_normal() {
                        -scaled * value
                    } else if (value / v).is_normal() {
                        -w * (value / v)
                    } else {
                        -w * value / v
                    };
                    (scaled_weight(scaled, 1.), scaled_weight(db, u))
                }
                _ => return Err(Error::Defect),
            };
            push(a, da)?;
            push(b, db)
        }
        Instruction::Scalar(op, Some(a), None) => {
            let u = at(values, a)?.v;
            let da = match op {
                Scalar::Neg => Ok(-w),
                Scalar::Abs if u == 0. => return Err(Error::Unknown),
                Scalar::Abs => Ok(w * u.signum()),
                Scalar::Sqrt => scaled_weight(w / (2. * value), 1.),
                Scalar::Sin => {
                    let c = fmath::cos(u);
                    scaled_weight(w * c, c)
                }
                Scalar::Cos => {
                    let s = fmath::sin(u);
                    scaled_weight(-w * s, s)
                }
                _ => return Err(Error::Defect),
            };
            push(a, da)
        }
        _ => Err(Error::Defect),
    }
}

#[cfg(test)]
mod tests;
