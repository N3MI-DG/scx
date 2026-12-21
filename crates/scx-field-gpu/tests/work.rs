// Written for solidcorex.
//! Compare independently compiled plans on a DAG with repeated placements.
use scx_field::{Error, Graph, Node};
use scx_field_eval::Evaluator;
use scx_field_gpu::compile_with_work;

#[test]
fn identical_cost_for_shared_and_instanced_expressions() -> Result<(), Error> {
    let mut graph = Graph {
        nodes: vec![
            Node::X,
            Node::Mul(0, 0),
            translated(1, 1.),
            translated(1, 2.),
            Node::Union(2, 3),
            Node::Add(4, 4),
            translated(5, 3.),
            Node::Sub(6, 5),
            Node::Z,
        ],
        root: 0,
    };
    for (root, units) in (0..).zip([1, 2, 3, 3, 7, 8, 9, 18, 1]) {
        graph.root = root;
        let cpu = Evaluator::new(&graph, None)?.sample_work()?;
        let (shader, gpu) = compile_with_work(&graph)?;
        assert_eq!(cpu.units(), units);
        assert_eq!(cpu, gpu);
        assert!(shader.starts_with(&format!("// scx-work-per-point: {units}\n")));
    }
    Ok(())
}

fn translated(child: u32, x: f64) -> Node {
    Node::Rigid {
        child,
        translation: [x, 0., 0.],
        rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    }
}

#[test]
fn reuse_equal_frames_without_aliasing_different_coordinates() -> Result<(), Error> {
    let g = Graph {
        nodes: vec![
            Node::X,
            Node::Constant(0.25),
            Node::Cos(1),
            Node::Add(0, 2),
            translated(3, 1.),
            translated(3, 1.),
            translated(3, 2.),
            Node::Union(4, 5),
            Node::Difference(7, 6),
            Node::Y,
            Node::Sqrt(9),
        ],
        root: 8,
    };
    let (s, work) = compile_with_work(&g)?;
    assert_eq!(work, Evaluator::new(&g, None)?.sample_work()?);
    assert_eq!(work.units(), 17);
    assert_eq!(s.matches(" = mat3x3").count(), 2);
    assert_eq!(s.matches(" = cos(trig_argument(").count(), 1);
    assert_eq!(s.matches(" = checked_add(").count(), 2);
    assert!(!s.contains(" = checked_sqrt("));
    Ok(())
}

#[test]
fn reject_dead_unsupported_nodes() {
    for unused in [
        Node::Constant(1e-100),
        Node::External { id: 7, revision: 2 },
    ] {
        let g = Graph {
            nodes: vec![Node::X, unused],
            root: 0,
        };
        assert_eq!(compile_with_work(&g), Err(Error::Unsupported));
    }
}

#[test]
fn cap_logical_instructions_even_when_the_device_can_share_values() -> Result<(), Error> {
    let mut nodes = vec![Node::X];
    let mut root = 0;
    for _ in 0..10 {
        nodes.extend([
            translated(root, 1.),
            translated(root, 1.),
            Node::Union(root + 1, root + 2),
        ]);
        root += 3;
    }
    // 4 * 2^9 - 3 logical instructions fit. One more level exceeds the cap.
    let mut graph = Graph {
        nodes,
        root: root - 3,
    };
    assert_eq!(compile_with_work(&graph)?.1.units(), 2045);
    graph.root = root;
    assert_eq!(compile_with_work(&graph), Err(Error::Limit));
    Ok(())
}
