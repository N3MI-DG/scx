// Written for solidcorex. Apache-2.0.
//! Combine Cut with a clearance on a faceted tool (#87).

#![allow(clippy::unwrap_used, clippy::cast_precision_loss)]

use scx_brep::Brep;
use scx_num::fmath::sincosd;
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{block, cut, mm, p3, rel, sound, vol, with_cx};

/// A radius 20 sphere in n bands, each of 2n planar faces, triangles at the poles.
fn faceted(n: usize) -> Brep {
    let width = 2 * n;
    let step = 180.0 / n as f64;
    let mut points = vec![p3([0.0, 0.0, 20.0])];
    for i in 1..n {
        let (r, z) = sincosd(i as f64 * step);
        for j in 0..width {
            let (y, x) = sincosd(j as f64 * step);
            points.push(p3([20.0 * r * x, 20.0 * r * y, 20.0 * z]));
        }
    }
    let south = points.len();
    points.push(p3([0.0, 0.0, -20.0]));
    let ring = |i: usize, j: usize| 1 + (i - 1) * width + j % width;
    let mut faces = Vec::new();
    for j in 0..width {
        faces.push(vec![0, ring(1, j), ring(1, j + 1)]);
        for i in 1..n - 1 {
            faces.push(vec![
                ring(i, j),
                ring(i + 1, j),
                ring(i + 1, j + 1),
                ring(i, j + 1),
            ]);
        }
        faces.push(vec![ring(n - 1, j), south, ring(n - 1, j + 1)]);
    }
    with_cx(|cx| scx_make::polyhedron(&points, &faces, cx))
        .unwrap()
        .body
}

/// The block loses half the tool. To get the volumes below, section each band through
/// the axis and the middle of a facet, translate its line along the normal by the
/// clearance and intersect adjacent lines for the new heights and apothems. A band
/// of height h and apothems a, b has volume 2n tan(pi/(2n)) h (a² + ab + b²) / 3.
#[test]
fn cut_with_clearance_on_every_facet() {
    let stock = block([-30.0; 3], [60.0, 60.0, 30.0]);
    for (n, plain, cleared) in [
        (8, 92_293.614_443_555, 91_801.903_361_771),
        (16, 91_512.233_036_857, 91_008.561_855_742),
    ] {
        let tool = faceted(n);
        let asks: Vec<_> = tool.faces().map(|f| (f.id(), mm(0.2))).collect();
        assert_eq!(asks.len(), 2 * n * n);
        let grown = with_cx(|cx| offset_faces(&tool, &asks, Join::Extend, cx))
            .unwrap()
            .body;
        assert_eq!(grown.faces().len(), asks.len());
        sound("grown tool", &grown);
        for (cutter, want) in [(&tool, plain), (&grown, cleared)] {
            let result = cut(&stock, cutter);
            sound("cut", &result);
            let got = vol(&result);
            assert!(rel(got, want) < 1e-10, "{n} bands: {got} vs {want}");
        }
    }
}
