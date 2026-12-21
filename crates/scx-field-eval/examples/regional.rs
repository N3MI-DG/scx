// Written for solidcorex.
//! Time complete tiled sampling of a 32 x 32 x 64 grid in release mode.
use scx_field::{Aabb, Error, Field, Graph, Node, Vec3};
use scx_field_eval::Evaluator;
use scx_num::budget::{Budget, Stop};
use std::{hint::black_box, time::Instant};

fn scene() -> Graph {
    let mut nodes = vec![
        Node::Box {
            center: [0.; 3],
            half: [12.; 3],
        },
        Node::Sphere {
            center: [10.; 3],
            radius: 8.,
        },
        Node::Difference(0, 1),
    ];
    for i in 0..128 {
        let center = [
            f64::from((i % 8) * 4 - 14),
            f64::from(((i / 8) % 4) * 8 - 12),
            f64::from((i / 32) * 12 - 18),
        ];
        let id = nodes.len() as u32;
        nodes.push(Node::Sphere {
            center,
            radius: 2.375,
        });
        nodes.push(Node::Union(id - 1, id));
    }
    Graph {
        root: nodes.len() as u32 - 1,
        nodes,
    }
}

fn tiles(edge: i32) -> Vec<(Aabb, Vec<Vec3>)> {
    let mut out = Vec::new();
    for z in (-32..32).step_by(edge as usize) {
        for y in (-16..16).step_by(edge as usize) {
            for x in (-16..16).step_by(edge as usize) {
                let min = [x, y, z].map(f64::from);
                let max = min.map(|a| a + f64::from(edge - 1));
                let points = (0..edge.pow(3))
                    .map(|i| {
                        [x + i % edge, y + i / edge % edge, z + i / (edge * edge)].map(f64::from)
                    })
                    .collect();
                out.push((Aabb { min, max }, points));
            }
        }
    }
    out
}

#[allow(
    clippy::disallowed_types,
    reason = "Wall time only measures the example."
)]
fn main() -> Result<(), Error> {
    let source = Evaluator::new(&scene(), None)?;
    let stop = Stop::new();
    for edge in [4, 8, 16] {
        let tiles = tiles(edge);
        let mut budget = Budget::unlimited();
        let regional = tiles
            .iter()
            .map(|(cell, _)| source.specialize(*cell, &mut budget, &stop))
            .collect::<Result<Vec<_>, _>>()?;
        let mut total = 0;
        for ((_, ps), tile) in tiles.iter().zip(&regional) {
            total += tile.instructions();
            assert!(
                source
                    .batch(ps)?
                    .into_iter()
                    .zip(tile.batch(ps)?)
                    .all(|(a, b)| a.to_bits() == b.to_bits())
            );
        }
        let mut times: [Vec<u128>; 3] = Default::default();
        for round in 0..10 {
            for mode in 0..3 {
                let k = (mode + round) % 3;
                let start = Instant::now();
                for ((b, ps), tile) in tiles.iter().zip(&regional) {
                    black_box(match k {
                        0 => source.batch(ps)?,
                        1 => source.specialize(*b, &mut budget, &stop)?.batch(ps)?,
                        _ => tile.batch(ps)?,
                    });
                }
                if round != 0 {
                    times
                        .get_mut(k)
                        .ok_or(Error::Defect)?
                        .push(start.elapsed().as_micros());
                }
            }
        }
        let [full, fresh, reused] = times.map(|mut t| {
            t.sort_unstable();
            t.get(4).copied().unwrap_or_default()
        });
        println!(
            "edge={edge} tiles={} original={} mean_reduced={:.1} full_us={full} specialize_and_sample_us={fresh} reuse_us={reused}",
            tiles.len(),
            source.sample_work()?.units(),
            total as f64 / tiles.len() as f64
        );
    }
    Ok(())
}
