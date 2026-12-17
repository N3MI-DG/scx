// Written for solidcorex. Apache-2.0.
//! The tight box of an offset face (PF5291): SolidCraft's emboss on a lofted side and its
//! exact offset of a lofted sheet box an offset of a spline face (`Body::exact_bounds`, scx-bodyq's
//! `tight_body_boxes`). The offset's range over a cell was its net's, padded by the net's
//! bound, with no partials, so the interior search could never prove a cell monotone nor
//! narrow one below the bound: it halved every cell near each side to the depth cap (millions
//! of cells, past five minutes a side). With the partials from the definition
//! (`Offset::slopes_over`) the search proves the cells monotone and ends in a few dozen.
//!
//! The minimal case: a sheet lofted between two open cubic splines (the SolidCraft test's
//! fit points), offset by 2, boxed under a small work budget; the box is checked against
//! the surface's own points on a grid (independent of the search).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Section, loft_open};
use scx_num::budget::Stop;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::fit::{End, interpolate};
use scx_planar::Segment;

/// Cells the search may enclose: the fixed search takes about a hundred over the whole body;
/// the old one took millions.
const BUDGET: u64 = 20_000;

fn with_cx<R>(budget: Option<u64>, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = budget.map_or_else(Settings::new, |b| Settings::new().with_budget(b));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The cubic through `points` at chord-length parameters, as its Bezier spans.
fn spline(points: &[[f64; 2]]) -> Vec<Segment> {
    let mut t = vec![0.0];
    for w in points.windows(2) {
        let [a, b] = [w[0], w[1]];
        t.push(t[t.len() - 1] + hypot(b[0] - a[0], b[1] - a[1]));
    }
    let c = interpolate(points, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    bezier_spans(&c)
        .unwrap()
        .iter()
        .map(|s| {
            let p = |i: usize| Point2::new(s[i].0[0] / s[i].1, s[i].0[1] / s[i].1);
            Segment::Cubic {
                start: p(0),
                c1: p(1),
                c2: p(2),
                end: p(3),
            }
        })
        .collect()
}

/// SolidCraft's skin: two open splines 30 apart, lofted into one sheet, offset by 2.
fn offset_skin() -> Brep {
    let level = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let a = spline(&[[0.0, 0.0], [10.0, 6.0], [20.0, -4.0], [30.0, 3.0]]);
    let b = spline(&[[0.0, 5.0], [12.0, -3.0], [22.0, 7.0], [30.0, 0.0]]);
    let (na, nb) = (a.len(), b.len());
    let sections = [
        Section::new(level(0.0), a).with_joins(vec![true; na]),
        Section::new(level(30.0), b).with_joins(vec![true; nb]),
    ];
    let sheet = with_cx(None, |cx| loft_open(&sections, &[], cx))
        .unwrap()
        .body;
    let face = sheet.faces().next().unwrap().id();
    with_cx(None, |cx| {
        scx_offset::offset_sheets(&sheet, &[(face, Length::from_mm(2.0))], 1e-4, cx)
    })
    .unwrap()
    .done
    .body
}

#[test]
fn an_offset_spline_face_is_boxed_within_a_small_budget() {
    let body = offset_skin();
    assert_eq!(body.faces().len(), 1);
    let got = with_cx(Some(BUDGET), |cx| scx_bodyq::tight_body_boxes(&body, cx))
        .expect("the box within the budget");
    // The surface's own points over its face (an untrimmed sheet: the whole uv box), on a
    // 401 x 401 grid: each lies in the certified box, and the box passes the grid's by no
    // more than the grid can miss plus the box's growth (the zone and the accuracy, about
    // 1e-5). A side's largest is on the boundary or at an interior peak, a grid point at most
    // h = 0.1 away (the sheet's sides are under 40 long); there the coordinate's slope along
    // the surface is 0, so the grid misses it by at most k h^2 / 2 with k the surface's
    // curvature along that way, under 1/3 (the splines bend no tighter than a radius of
    // about 5, less the offset of 2): under 2e-3.
    let face = body.faces().next().unwrap();
    let uv = face.uv_box().unwrap();
    let (lo, hi) = (uv.min(), uv.max());
    let n = 400;
    let (mut smin, mut smax) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..=n {
        for j in 0..=n {
            let (s, t) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            let p = face.surface().point(Point2::new(
                lo.x + s * (hi.x - lo.x),
                lo.y + t * (hi.y - lo.y),
            ));
            for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                smin[k] = smin[k].min(c);
                smax[k] = smax[k].max(c);
            }
        }
    }
    let (omin, omax) = (got.outer.min(), got.outer.max());
    let (bmin, bmax) = ([omin.x, omin.y, omin.z], [omax.x, omax.y, omax.z]);
    for k in 0..3 {
        assert!(
            bmin[k] <= smin[k] && smax[k] <= bmax[k],
            "axis {k}: {got:?} {smin:?} {smax:?}"
        );
        assert!(
            smin[k] - bmin[k] < 2e-3 && bmax[k] - smax[k] < 2e-3,
            "axis {k}: {got:?} {smin:?} {smax:?}"
        );
    }
}
