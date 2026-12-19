// Written for solidcorex. Apache-2.0.
//! A region's display fill by slabs (PF5068, research 107 slice S1): SolidCraft's
//! `triangulation_sweep_matches_every_edge_against_every_slab` and `triangulated_area` at
//! 22d4cd3e4c, as geometry checks.

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Loop2, Place, Region, Region2, SlabFillError};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap_or(Resolution::DEFAULT)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(outer: Loop2, holes: Vec<Loop2>) -> Region {
    Region::from_loose(&Region2::new(outer, holes), res())
        .unwrap_or_else(|e| unreachable!("a valid region: {e}"))
}

fn area(t: &[Point2; 3]) -> f64 {
    let [a, b, c] = *t;
    (b - a).cross(c - a).abs() * 0.5
}

/// Every edge tried against every slab gives the same triangles as the sweep: a comb with a
/// round hole, and a thin ring (hundreds of slabs, four edges in each).
#[test]
fn triangulation_sweep_matches_every_edge_against_every_slab() {
    fn every_edge(r: &Region, tol: f64) -> Vec<[Point2; 3]> {
        let mut edges = Vec::new();
        for l in core::iter::once(r.outer()).chain(r.holes()) {
            let pl = l.polyline(tol).expect("a polyline");
            for i in 0..pl.len() {
                let (a, b) = (pl[i], pl[(i + 1) % pl.len()]);
                if (a.y - b.y).abs() > 1e-12 {
                    edges.push(if a.y < b.y { (a, b) } else { (b, a) });
                }
            }
        }
        let mut ys: Vec<f64> = edges
            .iter()
            .flat_map(|(a, b): &(Point2, Point2)| [a.y, b.y])
            .collect();
        ys.sort_by(f64::total_cmp);
        ys.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let x_at =
            |e: &(Point2, Point2), y: f64| e.0.x + (y - e.0.y) / (e.1.y - e.0.y) * (e.1.x - e.0.x);
        let mut out = Vec::new();
        for w in ys.windows(2) {
            let ym = (w[0] + w[1]) * 0.5;
            let mut span: Vec<_> = edges
                .iter()
                .filter(|e| e.0.y <= ym && e.1.y >= ym)
                .collect();
            span.sort_by(|a, b| x_at(a, ym).total_cmp(&x_at(b, ym)));
            for pair in span.chunks(2) {
                let [l, r] = pair else { continue };
                let (a, b) = (p(x_at(l, w[0]), w[0]), p(x_at(r, w[0]), w[0]));
                let (c, d) = (p(x_at(r, w[1]), w[1]), p(x_at(l, w[1]), w[1]));
                out.extend([[a, b, c], [a, c, d]]);
            }
        }
        out
    }
    let comb = Loop2::polygon(&[
        p(0.0, 0.0),
        p(9.0, 0.0),
        p(9.0, 6.0),
        p(7.0, 2.0),
        p(5.0, 7.0),
        p(3.0, 2.5),
        p(1.0, 6.0),
    ]);
    let regions = [
        region(comb, vec![Loop2::circle(p(4.5, 1.2), 0.6).reversed()]),
        region(
            Loop2::circle(Point2::ORIGIN, 45.0),
            vec![Loop2::circle(Point2::ORIGIN, 40.0).reversed()],
        ),
    ];
    for (r, tol) in regions.iter().zip([1e-3, 1e-4]) {
        let tris = r
            .triangulate(tol)
            .unwrap_or_else(|e| unreachable!("triangles: {e}"));
        assert!(tris.len() > 100, "{}", tris.len());
        assert_eq!(tris, every_edge(r, tol));
    }
}

/// A notched plate with a round hole: the triangles' area is the region's to the polyline's
/// tolerance, and each triangle with area has its centre proved inside.
#[test]
fn triangulated_area() {
    let notched = Loop2::polygon(&[
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 8.0),
        p(5.0, 3.0),
        p(0.0, 8.0),
    ]);
    let r = region(notched, vec![Loop2::circle(p(3.0, 1.5), 1.0).reversed()]);
    let tris = r
        .triangulate(1e-3)
        .unwrap_or_else(|e| unreachable!("triangles: {e}"));
    let a: f64 = tris.iter().map(area).sum();
    assert!(
        (a - r.area()).abs() < 1e-3 * r.area(),
        "{a} vs {}",
        r.area()
    );
    for t in &tris {
        let [a, b, c] = *t;
        let m = p((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0);
        assert!(
            area(t) < 1e-12 || r.classify(m) == Ok(Place::Inside),
            "{m:?}"
        );
    }
    assert!(r.triangulate(0.0).is_err());
}

/// t2 1218zzDF: tolerances not finite and above 0 are refused at once (0, NaN and both
/// infinities alike; the pin filled a square at an infinite one), and a 31 by 10 plate with
/// ten unit holes at 1e-9 (each circle 2 222 chords at its floor, a millionth of its radius)
/// has 22 202 edges that are not level, past the limit.
#[test]
fn triangulation_refuses_bad_tolerances_and_too_many_edges() {
    let sq = region(
        Loop2::polygon(&[p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)]),
        Vec::new(),
    );
    for tol in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
        assert_eq!(sq.triangulate(tol), Err(SlabFillError::Polyline), "{tol}");
    }
    assert_eq!(sq.triangulate(1e-3).map(|t| t.len()), Ok(2));
    let holes: Vec<Loop2> = (0..10_u32)
        .map(|k| Loop2::circle(p(2.0 + 3.0 * f64::from(k), 5.0), 1.0).reversed())
        .collect();
    let plate = region(
        Loop2::polygon(&[p(0.0, 0.0), p(31.0, 0.0), p(31.0, 10.0), p(0.0, 10.0)]),
        holes,
    );
    assert_eq!(
        plate.triangulate(1e-9),
        Err(SlabFillError::TooManyEdges { edges: 22_202 })
    );
    assert!(plate.triangulate(1e-3).is_ok());
}
