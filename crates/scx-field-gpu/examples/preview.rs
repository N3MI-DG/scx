//! Emit a test shader covering every supported node kind.
use scx_field::{
    Graph,
    Node::{Box, Difference, Intersection, Rigid, Sphere, Union},
};
fn main() -> Result<(), scx_field::Error> {
    let g = Graph {
        nodes: vec![
            Sphere {
                center: [0.; 3],
                radius: 1.0,
            },
            Box {
                center: [0.; 3],
                half: [2., 1., 1.],
            },
            Rigid {
                child: 1,
                rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
                translation: [2., 0., 0.],
            },
            Union(0, 2),
            Sphere {
                center: [2., 0., 0.],
                radius: 0.5,
            },
            Difference(3, 4),
            Sphere {
                center: [0.; 3],
                radius: 3.,
            },
            Intersection(5, 6),
        ],
        root: 7,
    };
    print!("{}", scx_field_gpu::compile(&g)?);
    Ok(())
}
