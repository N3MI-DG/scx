// Written for solidcorex.
use super::*;
use crate::Study;
use scx_field::{Graph, Node};

fn evaluator(nodes: Vec<Node>) -> Result<Evaluator<'static>, Error> {
    Evaluator::new(
        &Graph {
            root: nodes.len() as u32 - 1,
            nodes,
        },
        None,
    )
}
const DOMAIN: Aabb = Aabb {
    min: [-1.; 3],
    max: [1.; 3],
};

fn compare(source: &Evaluator<'_>, tile: &Regional, ps: &[Vec3]) -> Result<(), Error> {
    let expected = source.batch(ps)?;
    let actual = tile.batch(ps)?;
    assert_eq!(expected.len(), actual.len());
    for ((p, a), b) in ps.iter().zip(expected).zip(actual) {
        assert_eq!(a.to_bits(), b.to_bits());
        assert_eq!(a.to_bits(), tile.sample(*p)?.to_bits());
        assert_eq!(source.gradient(*p), tile.gradient(*p));
        assert!(tile.range().lo <= a && a <= tile.range().hi);
    }
    Ok(())
}

#[test]
fn shared_aliases_and_difference_keep_negated_signs() -> Result<(), Error> {
    let e = evaluator(vec![
        Node::Constant(-3.),
        Node::X,
        Node::Difference(0, 1),
        Node::Intersection(2, 0),
        Node::Add(3, 2),
    ])?;
    let t = e.specialize(DOMAIN, &mut Budget::unlimited(), &Stop::new())?;
    assert_eq!(t.instructions(), 3);
    let mut points = vec![[0.; 3]; 17];
    points.extend([[-0.; 3], DOMAIN.min, DOMAIN.max]);
    compare(&e, &t, &points)?;
    assert_eq!(t.sample([0.; 3])?.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(t.gradient([0.; 3])?, [-2., 0., 0.]);
    Ok(())
}

#[test]
fn touching_ranges_keep_the_boolean_and_ambiguous_gradient() -> Result<(), Error> {
    let e = evaluator(vec![Node::X, Node::Constant(-0.), Node::Union(0, 1)])?;
    let b = Aabb {
        min: [0.; 3],
        max: [1.; 3],
    };
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let t = e.specialize(b, &mut budget, &stop)?;
    assert_eq!(t.instructions(), 3);
    assert_eq!(t.gradient(b.min), Err(Error::Unknown));
    assert_eq!(t.sample(b.min)?.to_bits(), 0);
    let child = t.specialize(
        Aabb {
            min: [0.5; 3],
            max: b.max,
        },
        &mut budget,
        &stop,
    )?;
    assert_eq!(child.instructions(), 1);
    assert_eq!(child.sample(b.max)?.to_bits(), (-0.0_f64).to_bits());
    assert_eq!(child.sample(b.min), Err(Error::Invalid));
    assert_eq!(child.bounds(b), Err(Error::Invalid));
    assert!(matches!(
        child.specialize(b, &mut budget, &stop),
        Err(Error::Invalid)
    ));
    Ok(())
}

#[test]
fn prune_instances_and_reindex_nested_frames() -> Result<(), Error> {
    let place = |child, x| Node::Rigid {
        child,
        translation: [x, 0., 0.],
        rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
    };
    let e = evaluator(vec![
        Node::Sphere {
            center: [0.; 3],
            radius: 1.,
        },
        place(0, 90.),
        place(0, 0.5),
        place(2, 0.25),
        Node::Union(1, 3),
    ])?;
    let t = e.specialize(DOMAIN, &mut Budget::unlimited(), &Stop::new())?;
    assert_eq!(t.instructions(), 3);
    assert_eq!(t.plan.frames.len(), 2);
    compare(&e, &t, &[[0.; 3], DOMAIN.min, DOMAIN.max, [0.25, 0.5, 0.]])
}

#[test]
fn admission_is_independent_of_reduction_and_rejects_escape() -> Result<(), Error> {
    let e = evaluator(vec![Node::X, Node::Constant(2.), Node::Union(0, 1)])?;
    let stop = Stop::new();
    let mut budget = Budget::new(3);
    let t = e.specialize(DOMAIN, &mut budget, &stop)?;
    assert_eq!(budget.used(), 3);
    assert_eq!(t.instructions(), 1);
    let ps = [Point3::new(0., 0., 0.); 9];
    for limit in [0, 1, 26, 27] {
        let mut full = Budget::new(limit);
        let mut fast = full;
        assert_eq!(
            e.batch_with_budget(&ps, &mut full, &stop),
            t.batch_with_budget(&ps, &mut fast, &stop)
        );
        assert_eq!(full, fast);
    }
    assert_eq!(
        t.sample_with([0.; 3], &mut budget, &stop),
        Err(Error::Limit)
    );
    assert_eq!(budget.used(), 6);
    assert_eq!(
        t.batch(&[[0.; 3], [1.0_f64.next_up(); 3]]),
        Err(Error::Invalid)
    );
    assert_eq!(t.gradient([f64::NAN; 3]), Err(Error::Invalid));
    stop.set();
    assert!(matches!(
        e.specialize(DOMAIN, &mut budget, &stop),
        Err(Error::Cancelled)
    ));
    assert_eq!(budget.used(), 6);
    Ok(())
}

#[test]
fn undefined_and_provider_branches_cannot_disappear() -> Result<(), Error> {
    for (node, err) in [
        (Node::Div(0, 0), Error::Unknown),
        (Node::Sqrt(0), Error::Unknown),
        (Node::External { id: 4, revision: 2 }, Error::Unsupported),
    ] {
        let e = evaluator(vec![
            Node::X,
            node,
            Node::Constant(-100.),
            Node::Union(1, 2),
        ])?;
        assert_eq!(
            e.specialize(DOMAIN, &mut Budget::unlimited(), &Stop::new())
                .err(),
            Some(err)
        );
    }
    Ok(())
}

#[test]
fn snapshots_keep_original_constants() -> Result<(), Error> {
    let mut study = Study::new(
        Graph {
            nodes: vec![Node::X, Node::Constant(3.), Node::Union(0, 1)],
            root: 2,
        },
        None,
        &[1],
    )?;
    let old = study
        .evaluator()
        .specialize(DOMAIN, &mut Budget::unlimited(), &Stop::new())?;
    study.set(&[-3.])?;
    assert_eq!(old.sample(DOMAIN.min)?, -1.);
    assert_eq!(study.evaluator().sample(DOMAIN.min)?, -3.);
    Ok(())
}

#[test]
fn rounded_norm_bounds_cover_tails_boxes_and_spheres() -> Result<(), Error> {
    for scale in [f64::from_bits(9), 1e-250, 1., 1e250] {
        let e = evaluator(vec![
            Node::Box {
                center: [scale; 3],
                half: [scale; 3],
            },
            Node::Sphere {
                center: [-scale; 3],
                radius: scale,
            },
            Node::Union(0, 1),
        ])?;
        for i in -3..3 {
            let a = f64::from(i) * scale;
            let b = f64::from(i + 1) * scale;
            let cell = Aabb {
                min: [a; 3],
                max: [b; 3],
            };
            let t = e.specialize(cell, &mut Budget::unlimited(), &Stop::new())?;
            let mut points = vec![[a; 3], [b; 3]];
            for mask in 0..8 {
                points.push([1, 2, 4].map(|bit| if mask & bit == 0 { a } else { b }));
            }
            compare(&e, &t, &points)?;
        }
    }
    Ok(())
}
