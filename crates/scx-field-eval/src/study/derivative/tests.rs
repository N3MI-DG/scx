// Written for solidcorex.
use super::*;
use scx_field::{Field, Graph, Node, Provider, Vec3};

const P: Point3 = Point3::new(1.5, 0., -0.25);

fn query(s: &Study<'_>) -> Result<(f64, Vec<f64>), Error> {
    match s
        .parameter_gradient_at(P, &mut Budget::unlimited(), &Stop::new())
        .map_err(|e| e.cause)?
    {
        Answer::Value(value) => Ok(value),
        Answer::Undecided { .. } => Err(Error::Unknown),
    }
}

#[test]
fn derivatives_match_central_differences_in_declaration_order() -> Result<(), Error> {
    use Node::{Abs, Add, Constant, Cos, Div, Mul, Neg, Sin, Sqrt, Sub, X, Y};
    // |y| is nonsmooth in space at P but independent of the two parameters.
    let graph = Graph {
        nodes: vec![
            Constant(1.25),
            Constant(-0.4),
            X,
            Y,
            Abs(3),
            Mul(0, 0),
            Add(2, 5),
            Sqrt(6),
            Div(7, 0),
            Cos(1),
            Sin(0),
            Mul(9, 10),
            Neg(1),
            Abs(12),
            Add(13, 11),
            Sub(8, 14),
            Add(15, 4),
        ],
        root: 16,
    };
    let mut study = Study::new(graph, None, &[1, 0])?;
    for design in [[-0.4, 1.25], [0.5, -1.875]] {
        study.set(&design)?;
        let (base, grad) = query(&study)?;
        assert_eq!(base, study.evaluator().sample(P.to_array())?);
        assert_eq!(grad.len(), 2);
        for (k, partial) in grad.into_iter().enumerate() {
            let mut shifted = |step| {
                let mut next = design;
                *next.get_mut(k).ok_or(Error::Invalid)? += step;
                study.set(&next)?;
                study.evaluator().sample(P.to_array())
            };
            let h = 1e-5;
            let numerical = (shifted(h)? - shifted(-h)?) / (2. * h);
            assert!((partial - numerical).abs() < 2e-9);
        }
    }
    Ok(())
}

#[test]
fn repeated_instance_and_shared_nodes_sum_all_paths() -> Result<(), Error> {
    let graph = Graph {
        nodes: vec![
            Node::Constant(2.),
            Node::X,
            Node::Mul(0, 1),
            Node::Rigid {
                child: 2,
                translation: [1., 0., 0.],
                rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
            },
            Node::Add(2, 3),
            Node::Add(4, 4),
        ],
        root: 5,
    };
    let mut study = Study::new(graph, None, &[0])?;
    for k in [2., -3.] {
        study.set(&[k])?;
        let result = study.parameter_gradient_at(
            Point3::new(3., 2., 1.),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        // 2 * k * (world X + local X), with local X = world Y.
        assert_eq!(result, Ok(Answer::Value((k * 10., vec![10.]))));
    }
    Ok(())
}

#[test]
fn csg_signs_and_ties() -> Result<(), Error> {
    for (op, expected) in [
        (Node::Union(0, 1), (-3., vec![0., 1.])),
        (Node::Intersection(0, 1), (2., vec![1., 0.])),
        (Node::Difference(0, 1), (3., vec![0., -1.])),
        (Node::Union(0, 0), (2., vec![1.])),
    ] {
        let graph = Graph {
            nodes: vec![Node::Constant(2.), Node::Constant(-3.), op],
            root: 2,
        };
        let mut s = Study::new(
            graph,
            None,
            if op == Node::Union(0, 0) {
                &[0]
            } else {
                &[0, 1]
            },
        )?;
        assert_eq!(query(&s)?, expected);
        if op != Node::Union(0, 0) {
            s.set(&[0., 0.])?;
            assert_eq!(
                s.parameter_gradient_at(P, &mut Budget::unlimited(), &Stop::new()),
                Ok(Answer::Undecided { node: Some(2) })
            );
        }
    }
    Ok(())
}

#[test]
fn active_kink_and_inactive_domain_boundary() -> Result<(), Error> {
    for (op, offset, answer) in [
        (Node::Abs(0), 1., Err(Error::Unknown)),
        (Node::Abs(0), -1., Ok((-1., vec![0.]))),
        (Node::Sqrt(0), -1., Err(Error::Unknown)),
    ] {
        let graph = Graph {
            nodes: vec![
                Node::Constant(0.),
                op,
                Node::Constant(offset),
                Node::Union(1, 2),
            ],
            root: 3,
        };
        let s = Study::new(graph, None, &[0])?;
        assert_eq!(query(&s), answer);
    }
    Ok(())
}

#[test]
fn hard_failures_and_shared_budget() -> Result<(), Error> {
    struct Asset;
    impl Provider for Asset {
        fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
            Ok(self)
        }
    }
    impl Field for Asset {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn sample_with(&self, _: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 5)?;
            Ok(2.)
        }
    }
    let g = Graph {
        nodes: vec![
            Node::External { id: 1, revision: 1 },
            Node::Constant(2.),
            Node::Mul(0, 1),
        ],
        root: 2,
    };
    let stop = Stop::new();
    let s = Study::new(g.clone(), None, &[1])?;
    assert_eq!(
        s.parameter_gradient_at(P, &mut Budget::unlimited(), &stop),
        Err(QueryError {
            node: Some(0),
            cause: Error::Missing
        })
    );
    let s = Study::new(g, Some(&Asset), &[1])?;
    let mut exact = Budget::new(11);
    assert_eq!(
        s.parameter_gradient_at(P, &mut exact, &stop),
        Ok(Answer::Value((4., vec![2.])))
    );
    assert_eq!(exact.used(), 11);
    let mut short = Budget::new(10);
    assert_eq!(
        s.parameter_gradient_at(P, &mut short, &stop),
        Err(QueryError {
            node: None,
            cause: Error::Limit
        })
    );
    assert_eq!(short.used(), 11);
    stop.set();
    assert_eq!(
        s.parameter_gradient_at(P, &mut exact, &stop),
        Err(QueryError {
            node: None,
            cause: Error::Cancelled
        })
    );
    assert_eq!(exact.used(), 11);
    Ok(())
}

#[test]
fn tiny_quotient_preserves_representable_denominator_partial() -> Result<(), Error> {
    // The numerator and final product of the expression are tiny. Forming
    // the product before division in the reverse pass would erase d/db.
    let graph = Graph {
        nodes: vec![
            Node::Constant(1e-300),
            Node::Constant(1e-150),
            Node::Div(0, 1),
            Node::Constant(1e-200),
            Node::Mul(2, 3),
        ],
        root: 4,
    };
    let s = Study::new(graph, None, &[1])?;
    let (_, partials) = query(&s)?;
    let &[db] = partials.as_slice() else {
        return Err(Error::Defect);
    };
    assert!((db / 1e-200 + 1.).abs() < 1e-14);
    Ok(())
}

#[test]
fn underflowed_adjoint_is_not_a_zero_derivative() -> Result<(), Error> {
    use Node::{Constant, Div, Mul};
    // The primal stays normal and the exact derivative is 1e-100.
    // An intermediate weight in the reverse traversal is only 1e-400.
    for (scale, step) in [(1e-200, Mul(2, 3)), (1e200, Div(2, 3))] {
        let graph = Graph {
            nodes: vec![
                Constant(1.),
                Constant(1e300),
                Mul(0, 1),
                Constant(scale),
                step,
                Constant(1e-200),
                Mul(4, 5),
            ],
            root: 6,
        };
        let s = Study::new(graph, None, &[0])?;
        assert_eq!(
            s.parameter_gradient_at(P, &mut Budget::unlimited(), &Stop::new()),
            Ok(Answer::Undecided { node: Some(4) })
        );
    }
    Ok(())
}

#[test]
fn underflowed_primal_quotient_can_hide_denominator_sensitivity() -> Result<(), Error> {
    use Node::{Constant, Div, Mul};
    // At p=1e100, (1e-250/p)*1e300 has derivative -1e-150.
    // The rounded intermediate quotient is zero, so refuse its slope.
    let graph = Graph {
        nodes: vec![
            Constant(1e-250),
            Constant(1e100),
            Div(0, 1),
            Constant(1e300),
            Mul(2, 3),
        ],
        root: 4,
    };
    let s = Study::new(graph, None, &[1])?;
    assert_eq!(
        s.parameter_gradient_at(P, &mut Budget::unlimited(), &Stop::new()),
        Ok(Answer::Undecided { node: Some(2) })
    );
    Ok(())
}
