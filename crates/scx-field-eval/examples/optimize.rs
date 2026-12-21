// Written for solidcorex.
//! Fit a wing to surface probes with a damped Gauss-Newton iteration.
//! Run with cargo run --release -p scx-field-eval --example optimize.
#[path = "wing/geometry.rs"]
mod geometry;
use geometry::{Design, HALF_SPAN, ROOT, THICKNESS};
use scx_field::{Error, Field};
use scx_field_eval::{Answer, Study};
use scx_num::{
    budget::{Budget, Stop},
    dense::least_squares,
    fmath::sin_cos,
    matrix::Matrix,
    vector3d::Point3,
};

const TARGET: Design = Design {
    sweep_mm: 64.,
    tip_mm: 21.,
    twist_rad: 0.05,
};
const INITIAL: Design = Design {
    sweep_mm: 51.,
    tip_mm: 14.,
    twist_rad: -0.03,
};
const MAX_STEPS: usize = 12;
const MAX_BACKTRACKS: usize = 8;
const RMS_GOAL: f64 = 1e-8;

// Generate observations by forward placement of local surfaces, independently
// of the field graph's inverse coordinate map. Only these points enter the fit.
fn observations(d: Design) -> Vec<Point3> {
    let mut points = Vec::new();
    for eta in [0.25, 0.5, 0.9] {
        let half = 0.5 * (ROOT + (d.tip_mm - ROOT) * eta);
        let pivot = d.sweep_mm * eta + half;
        let (s, c) = sin_cos(d.twist_rad * eta);
        for u in [-0.6, 0., 0.6] {
            for side in [-1., 1.] {
                let x = half * u;
                let z = side * THICKNESS * half * (1. - u * u);
                points.push(Point3::new(
                    pivot + x * c - z * s,
                    HALF_SPAN * eta,
                    x * s + z * c,
                ));
            }
        }
    }
    points
}

fn set(study: &mut Study<'_>, d: Design) -> Result<(), Error> {
    study.set(&[d.sweep_mm, d.tip_mm - ROOT, d.twist_rad])
}

fn fit(points: &[Point3], budget: &mut Budget, stop: &Stop) -> Result<(Design, usize, f64), Error> {
    let mut design = INITIAL;
    let (g, ids) = design.graph()?;
    let mut study = Study::new(g, None, &ids)?;
    for iteration in 0..=MAX_STEPS {
        let mut jacobian = Vec::new();
        let mut rhs = Vec::new();
        for &p in points {
            let Answer::Value((v, partials)) = study
                .parameter_gradient_at(p, budget, stop)
                .map_err(|e| e.cause)?
            else {
                return Err(Error::Unknown);
            };
            jacobian.extend(partials);
            rhs.push(-v);
        }
        let loss = rhs.iter().map(|x| x * x).sum::<f64>();
        let rms = (loss / points.len() as f64).sqrt();
        println!("iteration {iteration}, RMS field residual {rms:.6e} mm, {design:?}");
        if rms <= RMS_GOAL {
            return Ok((design, iteration, rms));
        }
        if iteration == MAX_STEPS {
            return Err(Error::Limit);
        }
        let matrix =
            Matrix::from_row_major(points.len(), 3, jacobian).map_err(|_| Error::Invalid)?;
        let delta = least_squares(&matrix, &rhs, 1e-12).ok_or(Error::Unknown)?;
        let &[ds, dt, da] = delta.as_slice() else {
            return Err(Error::Defect);
        };
        let mut step = 1.;
        let mut next = None;
        for _ in 0..MAX_BACKTRACKS {
            let trial = Design {
                sweep_mm: design.sweep_mm + step * ds,
                tip_mm: design.tip_mm + step * dt,
                twist_rad: design.twist_rad + step * da,
            };
            step *= 0.5;
            if !(trial.tip_mm > 0.
                && trial.tip_mm <= ROOT
                && trial.twist_rad.abs() <= 0.2
                && (0. ..=ROOT).contains(&trial.sweep_mm))
            {
                continue;
            }
            set(&mut study, trial)?;
            let mut score = 0.;
            for p in points {
                let v = study.evaluator().sample_with(p.to_array(), budget, stop)?;
                score += v * v;
            }
            if score < loss {
                next = Some(trial);
                break;
            }
        }
        design = next.ok_or(Error::Unknown)?;
    }
    Err(Error::Limit)
}

fn main() -> Result<(), Error> {
    let mut budget = Budget::new(100_000);
    let (d, _, _) = fit(&observations(TARGET), &mut budget, &Stop::new())?;
    println!(
        "Wing volume {:.3} mm³, {} work units",
        d.volume(),
        budget.used()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn recover_wing_and_reject_short_budget() -> Result<(), Error> {
        let points = observations(TARGET);
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let (d, steps, rms) = fit(&points, &mut budget, &stop)?;
        assert!(steps > 0 && rms <= RMS_GOAL);
        assert!((d.sweep_mm - TARGET.sweep_mm).abs() < 1e-6);
        assert!((d.tip_mm - TARGET.tip_mm).abs() < 1e-6);
        assert!((d.twist_rad - TARGET.twist_rad).abs() < 1e-7);
        assert!(matches!(
            fit(&points, &mut Budget::new(budget.used() - 1), &stop),
            Err(Error::Limit)
        ));
        Ok(())
    }
}
