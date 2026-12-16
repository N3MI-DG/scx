// Written for solidcorex. Apache-2.0.
//! The outline on the edges of a revolved fit spline (PF4680; SolidCraft's
//! `a_revolved_fit_spline_projects_its_outline_as_one_lean_spline_per_side` and
//! `a_projected_spline_shows_its_ends_but_not_its_control_points`): the natural cubic through
//! six points, turned a whole turn about the x axis, one face of no closed form per piece. Its
//! edges are decided by the pin's sampled route (`scx_hlr::outline::sampled`,
//! `Owed::OutlineSampled`), where they were all left undecided and SolidCraft fell back to the
//! mesh. Truth: the pin's `eval::outline::stretches` on the same body (a pin probe, numbers
//! below), and the closed form of which way each face leans.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_hlr::{Outline, View, outline};
use scx_make::{Turn, revolve};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

type Q = [f64; 2];

/// The natural cubic through `pts` on even parameters, as its Bézier pieces (what a fit
/// point spline reaches the kernel as).
fn natural(pts: &[Q]) -> Vec<[Q; 4]> {
    let n = pts.len();
    let mut d = vec![[0.0; 2]; n];
    for k in 0..2 {
        let (mut b, c) = (vec![4.0; n], vec![1.0; n]);
        let mut r = vec![0.0; n];
        b[0] = 2.0;
        b[n - 1] = 2.0;
        r[0] = 3.0 * (pts[1][k] - pts[0][k]);
        r[n - 1] = 3.0 * (pts[n - 1][k] - pts[n - 2][k]);
        for i in 1..n - 1 {
            r[i] = 3.0 * (pts[i + 1][k] - pts[i - 1][k]);
        }
        for i in 1..n {
            let m = 1.0 / b[i - 1];
            b[i] -= m * c[i - 1];
            r[i] -= m * r[i - 1];
        }
        let mut x = vec![0.0; n];
        x[n - 1] = r[n - 1] / b[n - 1];
        for i in (0..n - 1).rev() {
            x[i] = (r[i] - c[i] * x[i + 1]) / b[i];
        }
        for i in 0..n {
            d[i][k] = x[i];
        }
    }
    (0..n - 1)
        .map(|i| {
            let (p, q) = (pts[i], pts[i + 1]);
            [
                p,
                [p[0] + d[i][0] / 3.0, p[1] + d[i][1] / 3.0],
                [q[0] - d[i + 1][0] / 3.0, q[1] - d[i + 1][1] / 3.0],
                q,
            ]
        })
        .collect()
}

/// The fit through `fit` closed by lines through `closing`, in the world's xz plane (x along
/// the axis, z the radius), turned a whole turn about the x axis.
fn turned(fit: &[Q], closing: &[Q]) -> Brep {
    // The region's x is the radius (world z), its y the axis (world x).
    let p = |q: Q| Point2::new(q[1], q[0]);
    let mut segs: Vec<Segment> = natural(fit)
        .into_iter()
        .map(|b| Segment::cubic(p(b[0]), p(b[1]), p(b[2]), p(b[3])))
        .collect();
    let mut prev = fit[fit.len() - 1];
    for &q in closing {
        segs.push(Segment::line(p(prev), p(q)));
        prev = q;
    }
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The views the pin probe was run in, toward the viewer as the pin takes them.
fn toward() -> [Vec3; 4] {
    [
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.4, 1.0, 0.3),
        Vec3::new(-0.2, 0.5, -1.0),
    ]
}

fn seen(body: &Brep, toward: Vec3) -> Outline {
    let d = -toward.normalized().unwrap().as_vec();
    let up = if d.z.abs() < 0.9 {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let view = View::new(d, up).unwrap();
    outline(body, &view, &mut PlainCx::new().cx(&Document::default())).unwrap()
}

const FIT: [Q; 6] = [
    [0.0, 0.0],
    [10.0, 6.0],
    [25.0, 9.0],
    [40.0, 8.0],
    [52.0, 4.0],
    [60.0, 0.0],
];

/// The test's pod: the fit spline closed on the axis. Its faces meet each other smoothly at
/// the joints' circles, so no edge is on the outline from any side (the pin gives none in
/// each view); the outline is the faces' silhouettes alone. Every edge is decided, sampled.
#[test]
fn a_revolved_fit_spline_has_every_edge_decided_and_none_on_its_outline() {
    let body = turned(&FIT, &[[0.0, 0.0]]);
    for t in toward() {
        let o = seen(&body, t);
        assert!(o.undecided.is_empty(), "{t:?}: {:?}", o.undecided);
        assert!(o.stretches.is_empty(), "{t:?}: {:?}", o.stretches);
        assert_eq!(o.owed, vec![Owed::OutlineSampled], "{t:?}");
    }
}

/// One arc of the outline: its two ends and points inside it.
struct Arc3 {
    ends: [[f64; 3]; 2],
    inside: Vec<[f64; 3]>,
}

fn arc(a: [f64; 3], b: [f64; 3], inside: &[[f64; 3]]) -> Arc3 {
    Arc3 {
        ends: [a, b],
        inside: inside.to_vec(),
    }
}

/// The pin's stretches on the capped pod, merged across its circles' seams (pin probe on
/// 1d20f9686b: `solidcore_ops::query::Query::outline_stretches`, size 65), in the order of
/// [`toward`].
fn pin_arcs() -> [Vec<Arc3>; 4] {
    [
        vec![
            arc([60.0, 0.0, 3.0], [60.0, 0.0, -3.0], &[[60.0, -3.0, 0.0]]),
            arc([0.0, 0.0, 4.0], [0.0, 0.0, -4.0], &[[0.0, -4.0, 0.0]]),
        ],
        vec![
            arc([60.0, 0.0, -3.0], [60.0, 0.0, 3.0], &[[60.0, 3.0, 0.0]]),
            arc([0.0, 0.0, -4.0], [0.0, 0.0, 4.0], &[[0.0, 4.0, 0.0]]),
        ],
        vec![
            arc(
                [60.0, -0.871_657_058_267_248_9, 2.870_577_289_113_269_3],
                [60.0, 0.852_420_596_738_314_6, -2.876_348_227_571_95],
                &[[60.0, -2.873_480_073_189_272, -0.862_039_598_269_230_8]],
            ),
            arc(
                [0.0, -0.890_871_617_510_621_5, 3.899_531_736_133_713],
                [0.0, 1.402_776_027_289_505_1, -3.745_960_413_200_048],
                &[
                    [0.0, -0.439_471_027_946_023_9, 3.975_784_855_295_375],
                    [0.0, 3.939_524_576_658_802_5, 0.692_925_760_743_014_2],
                ],
            ),
        ],
        vec![
            arc(
                [60.0, -2.681_181_520_507_636, -1.345_832_699_145_165],
                [60.0, 2.685_375_071_620_714_3, 1.337_445_596_919_007_8],
                &[[60.0, 1.341_640_254_726_083_3, -2.683_281_838_886_577]],
            ),
            arc(
                [0.0, -3.631_765_491_950_565_3, -1.676_388_800_808_770_4],
                [0.0, 3.520_170_335_817_356_4, 1.899_579_113_075_189],
                &[
                    [0.0, -3.408_846_997_772_700_5, 2.092_788_127_301_959_3],
                    [0.0, 1.984_317_599_334_638, 3.473_108_645_719_396],
                ],
            ),
        ],
    ]
}

/// The pod with flat ends (radius 4 at x = 0, 3 at x = 60): each cap's rim lies between a
/// plane (closed form) and a wall with none, so it is sampled. Seen from any side the rim is
/// outline where the wall faces the other way to the cap: the same arcs as the pin's, ends
/// within 1e-6 mm (the pin bisects its rational circle's parameter to about 2e-10), and the
/// pin's inner points on them.
#[test]
fn a_capped_revolved_fit_spline_has_the_pins_arcs_on_its_cap_rims() {
    let fit = [
        [0.0, 4.0],
        [10.0, 6.0],
        [25.0, 9.0],
        [40.0, 8.0],
        [52.0, 4.0],
        [60.0, 3.0],
    ];
    let body = turned(&fit, &[[60.0, 0.0], [0.0, 0.0], [0.0, 4.0]]);
    let near = |a: Point3, b: [f64; 3]| a.distance(Point3::from_array(b)) <= 1e-6;
    for (t, want) in toward().into_iter().zip(pin_arcs()) {
        let o = seen(&body, t);
        assert!(o.undecided.is_empty(), "{t:?}: {:?}", o.undecided);
        assert_eq!(o.owed, vec![Owed::OutlineSampled], "{t:?}");
        // The stretches merged where one ends where another starts (a circle's seam).
        let mut arcs: Vec<(Point3, Point3, Vec<Point3>)> = Vec::new();
        for s in &o.stretches {
            let scx_brep::EdgeShape::Curve { curve, .. } = body.edge(s.edge).unwrap().shape()
            else {
                panic!("a collapsed edge on the outline");
            };
            let pts: Vec<Point3> = (0..=400)
                .map(|k| {
                    let u = f64::from(k) / 400.0;
                    curve.point(s.range.min() + u * (s.range.max() - s.range.min()))
                })
                .collect();
            arcs.push((s.ends[0], s.ends[1], pts));
        }
        while let Some((i, j)) = (0..arcs.len())
            .flat_map(|i| (0..arcs.len()).map(move |j| (i, j)))
            .find(|&(i, j)| i != j && arcs[i].1.distance(arcs[j].0) <= 1e-9)
        {
            let later = arcs.remove(j);
            let i = if j < i { i - 1 } else { i };
            arcs[i].1 = later.1;
            arcs[i].2.extend(later.2);
        }
        assert_eq!(arcs.len(), want.len(), "{t:?}: {:?}", o.stretches);
        for w in &want {
            let got = arcs
                .iter()
                .find(|a| {
                    (near(a.0, w.ends[0]) && near(a.1, w.ends[1]))
                        || (near(a.0, w.ends[1]) && near(a.1, w.ends[0]))
                })
                .unwrap_or_else(|| panic!("{t:?}: no arc {:?} in {:?}", w.ends, o.stretches));
            for &q in &w.inside {
                let gap = got
                    .2
                    .iter()
                    .map(|p| p.distance(Point3::from_array(q)))
                    .fold(f64::INFINITY, f64::min);
                assert!(gap < 0.05, "{t:?}: {q:?} is {gap} off the arc");
            }
        }
    }
}
