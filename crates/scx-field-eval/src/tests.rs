use super::*;
fn sphere() -> Node {
    Node::Sphere {
        center: [0.; 3],
        radius: 2.,
    }
}
fn graph(nodes: Vec<Node>) -> Graph {
    Graph {
        root: (nodes.len() - 1) as Id,
        nodes,
    }
}

#[test]
fn subtraction_order_and_nonsmooth_gradients() -> Result<(), Error> {
    let g = graph(vec![
        sphere(),
        Node::Box {
            center: [0.; 3],
            half: [1.; 3],
        },
        Node::Difference(0, 1),
    ]);
    let e = Evaluator::new(&g, None)?;
    let ps = [[1.25, 0., 0.], [0.; 3], [1.5, 0., 0.], [1.75, 0., 0.]];
    let batch = e.batch(&ps)?;
    assert_eq!(batch, [-0.25, 1., -0.5, -0.25]);
    for (&p, v) in ps.iter().zip(batch) {
        assert_eq!(e.sample(p), Ok(v));
    }
    assert_eq!(e.gradient(ps[0]), Ok([-1., 0., 0.]));
    assert_eq!(e.gradient(ps[2]), Err(Error::Unknown));
    assert_eq!(e.gradient(ps[3]), Ok([1., 0., 0.]));
    assert_eq!(e.batch_cancellable(&ps, || true), Err(Error::Limit));
    assert_eq!(e.sample([f64::NAN; 3]), Err(Error::Invalid));
    Ok(())
}

#[test]
fn shared_node_in_multiple_coordinate_frames() -> Result<(), Error> {
    let g = graph(vec![
        Node::Box {
            center: [0.; 3],
            half: [1., 2., 3.],
        },
        Node::Rigid {
            child: 0,
            rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
            translation: [10., 0., 0.],
        },
        Node::Union(0, 1),
    ]);
    let e = Evaluator::new(&g, None)?;
    assert_eq!(e.sample([10., 1., 0.]), Ok(0.));
    assert_eq!(e.sample([0.; 3]), Ok(-1.));
    assert_eq!(e.gradient([12., 0., 0.]), Ok([1., 0., 0.]));
    let r = e.bounds(Aabb {
        min: [7., -2., -1.],
        max: [13., 2., 1.],
    })?;
    assert!(r.lo <= -1. && r.hi >= 2f64.sqrt());
    Ok(())
}

#[test]
fn sphere_interior_extremum_and_shared_subexpression() -> Result<(), Error> {
    let g = graph(vec![sphere(), Node::Intersection(0, 0)]);
    let e = Evaluator::new(&g, None)?;
    assert_eq!(e.tape.len(), 2);
    let r = e.bounds(Aabb {
        min: [-3.; 3],
        max: [3.; 3],
    })?;
    assert!(r.lo <= -2. && r.hi >= 27f64.sqrt() - 2.);
    Ok(())
}

#[test]
fn check_external_revision_per_call() -> Result<(), Error> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct Asset(Sphere, AtomicUsize);
    impl Provider for Asset {
        fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
            if id == 7 && revision == self.1.load(Ordering::Relaxed) as u64 {
                Ok(&self.0)
            } else {
                Err(Error::Missing)
            }
        }
    }
    let g = graph(vec![Node::External { id: 7, revision: 5 }]);
    let e = Evaluator::new(&g, None)?;
    assert_eq!(e.sample([0.; 3]), Err(Error::Missing));
    let asset = Asset(
        Sphere {
            center: [0.; 3],
            radius: 2.,
        },
        AtomicUsize::new(5),
    );
    let e = Evaluator::new(&g, Some(&asset))?;
    assert_eq!(e.sample([0.; 3]), Ok(-2.));
    asset.1.store(6, Ordering::Relaxed);
    assert_eq!(e.sample([0.; 3]), Err(Error::Missing));
    Ok(())
}

#[test]
fn bound_difference_across_rigid_motion() -> Result<(), Error> {
    let g = graph(vec![
        sphere(),
        Node::Box {
            center: [0.; 3],
            half: [1., 2., 3.],
        },
        Node::Rigid {
            child: 1,
            rotation: [[0.6, -0.8, 0.], [0.8, 0.6, 0.], [0., 0., 1.]],
            translation: [2., -1., 0.],
        },
        Node::Difference(0, 2),
    ]);
    let e = Evaluator::new(&g, None)?;
    for k in -8..=8 {
        let x = f64::from(k) / 4.;
        let range = e.bounds(Aabb {
            min: [x, -0.25, -0.125],
            max: [x + 0.5, 0.25, 0.125],
        })?;
        for i in 0..=16 {
            let p = [x + f64::from(i) / 32., 0., 0.];
            let v = e.sample(p)?;
            assert!(range.lo <= v && v <= range.hi);
        }
    }
    Ok(())
}
