// Written for solidcorex.
//! WGSL point sampling for preview. Results are estimates, never certificates.
//! Host applications own device selection and dispatch. See README.md.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]
use scx_field::{Error, Graph, Node, SampleWork, Vec3};
mod specialize;
use std::fmt::Write;

/// Number of sample lanes per compute workgroup along X.
pub const WORKGROUP_SIZE: u32 = 64;

fn checked_scalar(x: f64) -> Result<f32, Error> {
    let y = x as f32;
    if x == 0.0 {
        return Ok(0.);
    }
    if !y.is_normal() {
        return Err(Error::Unsupported);
    }
    Ok(y)
}

fn scalar(x: f64) -> Result<String, Error> {
    let y = checked_scalar(x)?;
    if y == 0. {
        return Ok("0.0f".into());
    }
    Ok(format!("{y:.9e}f"))
}
fn vec3([x, y, z]: Vec3) -> Result<String, Error> {
    Ok(format!(
        "vec3<f32>({}, {}, {})",
        scalar(x)?,
        scalar(y)?,
        scalar(z)?
    ))
}

/// Produces a standalone shader with direct and queued compute entry points.
/// Returns an error before dispatch for unsupported graphs.
pub fn compile(graph: &Graph) -> Result<String, Error> {
    compile_with_work(graph).map(|(source, _)| source)
}

/// Return WGSL and the logical work per point for host-side batch admission.
/// Raw shader invocations have no access to the caller's budget.
pub fn compile_with_work(graph: &Graph) -> Result<(String, SampleWork), Error> {
    let (body, work) = specialize::lower(graph)?;
    let mut out = String::from(include_str!("preview.wgsl"));
    writeln!(out, "fn field(r0: vec3<f32>) -> f32 {{\n{body}}}").map_err(|_| Error::Limit)?;
    writeln!(
        out,
        "@group(0) @binding(0) var<storage, read> points: array<vec4<f32>>;
@group(0) @binding(1) var<storage, read_write> samples: array<u32>;
fn evaluate_point(i: u32) {{
    if (i >= arrayLength(&points) || i >= arrayLength(&samples)) {{ return; }}
    let value = field(points[i].xyz);
    samples[i] = select(bitcast<u32>(value), 0x7fc00000u, invalid_sample);
}}
@compute @workgroup_size({WORKGROUP_SIZE})
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {{
    evaluate_point(gid.x);
}}"
    )
    .map_err(|_| Error::Limit)?;
    out.insert_str(0, &format!("// scx-work-per-point: {}\n", work.units()));
    writeln!(out, "const work_per_point: u32 = {}u;", work.units()).map_err(|_| Error::Limit)?;
    out.push_str(include_str!("queue.wgsl"));
    Ok((out, work))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sphere(radius: f64) -> Node {
        Node::Sphere {
            center: [0.; 3],
            radius,
        }
    }
    #[test]
    fn source_is_repeatable_and_checks_the_dispatch_tail() -> Result<(), Error> {
        let g = Graph {
            nodes: vec![sphere(1.0), sphere(0.5), Node::Difference(0, 1)],
            root: 2,
        };
        let s = compile(&g)?;
        assert_eq!(s, compile(&g)?);
        assert!(s.contains("max(r1, -r2)"));
        assert!(s.contains("arrayLength(&points)"));
        assert!(s.contains("arrayLength(&samples)"));
        assert!(s.contains("const work_per_point: u32 = 3u;"));
        assert!(s.contains("fn reserve()"));
        assert!(s.contains("fn queued("));
        Ok(())
    }
    #[test]
    fn charge_reachable_nodes_once_per_frame() -> Result<(), Error> {
        let instance = |x| Node::Rigid {
            child: 1,
            rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            translation: [x, 0., 0.],
        };
        let (shader, work) = compile_with_work(&Graph {
            nodes: vec![
                Node::X,
                Node::Mul(0, 0),
                instance(0.),
                instance(2.),
                Node::Add(2, 2),
                Node::Add(4, 3),
                Node::Y,
            ],
            root: 5,
        })?;
        // Two adds, two placements, two copies each of X and Mul.
        assert_eq!(work.units(), 8);
        assert!(shader.starts_with("// scx-work-per-point: 8\n"));
        Ok(())
    }

    #[test]
    fn extreme_normal_radii_use_scaled_norms() -> Result<(), Error> {
        for radius in [1e-30, 1e25] {
            let shader = compile(&Graph {
                nodes: vec![sphere(radius)],
                root: 0,
            })?;
            assert!(shader.contains("scaled_length(r0 -"));
            assert!(shader.contains("length(v / scale)"));
        }
        Ok(())
    }
    #[test]
    fn scalar_guards_survive_boolean_composition() -> Result<(), Error> {
        use Node::{Constant, Div, Sqrt, Union, X, Y};
        let shader = compile(&Graph {
            nodes: vec![X, Y, Div(0, 1), Sqrt(2), Constant(-1.), Union(3, 4)],
            root: 5,
        })?;
        assert!(shader.contains("checked_div(r1, r2)"));
        assert!(shader.contains("checked_sqrt(r3)"));
        assert!(shader.contains("0x7fc00000u, invalid_sample"));
        Ok(())
    }
    #[test]
    fn unsupported_inputs_fail_before_dispatch() {
        for n in [
            Node::Constant(1e80),
            sphere(1e80),
            sphere(1e-80),
            Node::External {
                id: 42,
                revision: 1,
            },
        ] {
            assert!(matches!(
                compile(&Graph {
                    nodes: vec![n],
                    root: 0
                }),
                Err(Error::Unsupported)
            ));
        }
        assert!(
            compile(&Graph {
                nodes: vec![Node::Union(0, 0)],
                root: 0
            })
            .is_err()
        );
    }
    #[test]
    fn repeated_shared_subtrees_are_linear() -> Result<(), Error> {
        let mut nodes = vec![sphere(1.)];
        for k in 0..128 {
            nodes.push(Node::Union(k, k));
        }
        let (shader, work) = compile_with_work(&Graph { nodes, root: 128 })?;
        assert_eq!(work.units(), 129);
        assert_eq!(shader.matches(" = min(r").count(), 128);
        Ok(())
    }
}
