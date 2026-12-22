// Written for solidcorex. Apache-2.0.
//! Sheets that meet along one edge (row PF6623): a T, a cross, three sheets at angles. They
//! are one body whose shared edge has every sheet's face in radial order about it, the same
//! for every order the sheets are given in, and the full check passes. For `k` sheets the
//! counts are closed: `k` faces, one shared edge and three open ones for each sheet, the shared
//! edge's two vertices and two more for each sheet.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Left, Stitched, Want, stitch};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

/// The shared line's start, its direction and the two directions square to it.
#[derive(Clone, Copy)]
struct Place {
    at: Point3,
    along: Vec3,
    side: Vec3,
    up: Vec3,
}

impl Place {
    /// Item 15's own place: along `x` at `y = 0`, `z = 2`.
    const FLAT: Self = Self {
        at: Point3::new(0.0, 0.0, 2.0),
        along: Vec3::new(1.0, 0.0, 0.0),
        side: Vec3::new(0.0, 1.0, 0.0),
        up: Vec3::new(0.0, 0.0, 1.0),
    };

    /// Turned and tilted, square to no axis.
    fn tilted() -> Self {
        let along = Vec3::new(2.0, 3.0, 6.0) * (1.0 / 7.0);
        let side = Vec3::new(3.0, -6.0, 2.0) * (1.0 / 7.0);
        Self {
            at: Point3::new(-31.0, 17.0, 5.5),
            along,
            side,
            up: along.cross(side),
        }
    }

    /// The point `x` along the line and `r` out from it at `deg` degrees from `side`.
    fn point(&self, x: f64, r: f64, deg: f64) -> Point3 {
        let (s, c) = match deg {
            0.0 => (0.0, 1.0),
            90.0 => (1.0, 0.0),
            180.0 => (0.0, -1.0),
            270.0 => (-1.0, 0.0),
            d => fmath::sin_cos(d.to_radians()),
        };
        self.at + self.along * x + (self.side * c + self.up * s) * r
    }
}

/// One sheet of a case: `x` in `span` along the line, `size` out from it at `deg` degrees.
#[derive(Clone, Copy)]
struct Fin {
    deg: f64,
    size: f64,
    span: [f64; 2],
}

const fn fin(deg: f64, size: f64) -> Fin {
    Fin {
        deg,
        size,
        span: [0.0, 100.0],
    }
}

const TEE: [Fin; 3] = [fin(0.0, 40.0), fin(180.0, 40.0), fin(90.0, 22.0)];
const ANGLED: [Fin; 3] = [fin(10.0, 40.0), fin(130.0, 40.0), fin(250.0, 22.0)];
const CROSS: [Fin; 4] = [
    fin(0.0, 40.0),
    fin(90.0, 22.0),
    fin(180.0, 40.0),
    fin(270.0, 22.0),
];

impl Fin {
    fn corners(&self, on: &Place) -> [Point3; 4] {
        let [a, b] = self.span;
        [
            on.point(a, 0.0, self.deg),
            on.point(b, 0.0, self.deg),
            on.point(b, self.size, self.deg),
            on.point(a, self.size, self.deg),
        ]
    }

    /// The sheet on its plane.
    fn plane(&self, on: &Place) -> Brep {
        let doc = Document::default();
        let p = self.corners(on);
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs = p.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let uses = (0..4)
            .map(|i| {
                let j = (i + 1) % 4;
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(p[i], p[j] - p[i]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap();
                EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN))
            })
            .collect();
        let (x, y) = (p[1] - p[0], p[3] - p[0]);
        let frame = Frame::new(p[0], x.cross(y), x).unwrap();
        let f = d
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(frame)),
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        d.write_pcurves(f, &doc).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The same sheet as a NURBS surface of degree 1 each way.
    fn nurbs(&self, on: &Place) -> Brep {
        let [a, b, c, d] = self.corners(on).map(|p| [p.x, p.y, p.z]);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, vec![a, d, b, c]).unwrap();
        let n = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let surface = Surface::Nurbs(Arc::new(n.clone()));
        let loops = box_loops(&n.domain()).unwrap();
        let mut budget = Budget::unlimited();
        iso_sheet(&surface, &n, loops, true, &mut budget, Document::default())
            .unwrap()
            .0
    }
}

fn sew(sheets: &[&Brep]) -> Stitched {
    let doc = Document::default();
    stitch(sheets, Want::Sheets, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    orders(n - 1)
        .into_iter()
        .flat_map(|o| {
            (0..n).map(move |at| {
                let mut o = o.clone();
                o.insert(at, n - 1);
                o
            })
        })
        .collect()
}

/// The area of a body of flat faces, by its faces' corners.
fn flat_area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            for u in f.record().loops.iter().flat_map(|l| &l.uses) {
                let [a, z] = b
                    .edge(u.edge)
                    .unwrap()
                    .ends()
                    .map(|v| b.vertex(v).unwrap().point() - Point3::ORIGIN);
                let turn = a.cross(z);
                sum = if u.sense == Sense::Forward {
                    sum + turn
                } else {
                    sum - turn
                };
            }
            0.5 * sum.length()
        })
        .sum()
}

/// `got` is `fins` joined at their one line: one shell, the closed counts, the fins in turn
/// about the shared edge, the sheets' area, nothing left and nothing found by the full check.
fn assert_joined(got: &Stitched, fins: &[Fin], case: &str) {
    let (b, k) = (&got.done.body, fins.len());
    assert!(got.report.left.is_empty(), "{case}: {:?}", got.report.left);
    let counts = [
        b.shells().count(),
        b.faces().count(),
        b.edges().count(),
        b.vertices().count(),
    ];
    assert_eq!(counts, [1, k, 3 * k + 1, 2 * k + 2], "{case}");
    let shared: Vec<_> = b.edges().filter(|e| e.fins().len() > 1).collect();
    assert_eq!(shared.len(), 1, "{case}");
    assert_eq!(shared[0].fins().len(), k, "{case}");
    assert_eq!(got.report.joined.len(), 1, "{case}");
    assert_eq!(got.report.joined[0].edge, shared[0].id(), "{case}");
    let want: f64 = fins.iter().map(|f| f.size * (f.span[1] - f.span[0])).sum();
    let area = flat_area(b);
    assert!((area - want).abs() < 1e-8 * want, "{case}: {area} {want}");
    assert_clean(b, case);
}

fn assert_clean(b: &Brep, case: &str) {
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{case}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

/// `fins` joined in every order, on planes, as NURBS, and with the first of them NURBS.
fn joins_in_every_order(fins: &[Fin], on: &Place, name: &str) {
    for form in ["planes", "nurbs", "mixed"] {
        let sheets: Vec<Brep> = fins
            .iter()
            .enumerate()
            .map(|(i, f)| {
                if form == "nurbs" || form == "mixed" && i == 0 {
                    f.nurbs(on)
                } else {
                    f.plane(on)
                }
            })
            .collect();
        for order in orders(fins.len()) {
            let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
            assert_joined(&sew(&given), fins, &format!("{name} {form} {order:?}"));
        }
    }
}

/// SolidCraft's c25 item 15: 100 x 40 sheets either side of `y = 0` at `z = 2`, and a
/// 100 x 22 sheet standing on `y = 0`.
#[test]
fn a_tee_of_three_sheets_is_one_body_in_every_order() {
    joins_in_every_order(&TEE, &Place::FLAT, "tee");
}

#[test]
fn a_tee_turned_and_tilted_is_one_body_in_every_order() {
    joins_in_every_order(&TEE, &Place::tilted(), "tilted tee");
}

/// No two of the sheets lie in one plane: there is no flat pair to prefer.
#[test]
fn three_sheets_at_angles_are_one_body_in_every_order() {
    joins_in_every_order(&ANGLED, &Place::FLAT, "angled");
    joins_in_every_order(&ANGLED, &Place::tilted(), "tilted angled");
}

#[test]
fn a_cross_of_four_sheets_is_one_body_in_every_order() {
    joins_in_every_order(&CROSS, &Place::FLAT, "cross");
}

/// The flat pair joined first and the upright sheet then gives the same body as one stitch.
#[test]
fn a_tee_joined_in_two_steps_is_the_tee_joined_in_one() {
    let [a, b, c] = TEE.map(|f| f.plane(&Place::FLAT));
    for [x, y, z] in [[&a, &b, &c], [&a, &c, &b], [&c, &b, &a]] {
        let pair = sew(&[x, y]).done.body;
        assert_eq!(pair.edges().count(), 7);
        assert_joined(&sew(&[&pair, z]), &TEE, "two steps");
        assert_joined(&sew(&[z, &pair]), &TEE, "two steps, the pair last");
    }
}

/// An upright sheet shorter than the flat pair: the pair's edges are cut at its two corners,
/// the middle piece has three faces and the outer two have the pair's.
#[test]
fn a_short_upright_sheet_joins_the_middle_of_the_flat_pair() {
    let short = Fin {
        span: [20.0, 80.0],
        ..TEE[2]
    };
    let sheets = [TEE[0], TEE[1], short].map(|f| f.plane(&Place::FLAT));
    for order in orders(3) {
        let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
        let got = sew(&given);
        let b = &got.done.body;
        assert!(got.report.left.is_empty(), "{:?}", got.report.left);
        let mut fins: Vec<usize> = b.edges().map(|e| e.fins().len()).collect();
        fins.sort_unstable();
        assert_eq!(fins, [1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 3], "{order:?}");
        assert_eq!(b.vertices().count(), 10);
        assert_eq!(b.shells().count(), 1);
        assert_clean(b, "short upright");
    }
}

/// Two of three sheets lie on each other: they leave the line alike, no order is proved, and
/// the line is left open as before.
#[test]
fn sheets_lying_on_each_other_are_still_left_open() {
    let on = Place::FLAT;
    let sheets = [fin(0.0, 40.0), fin(180.0, 40.0), fin(0.0, 22.0)].map(|f| f.plane(&on));
    let got = sew(&[&sheets[0], &sheets[1], &sheets[2]]);
    let open = got
        .report
        .left
        .iter()
        .filter(|l| matches!(l, Left::Ambiguous { partners, .. } if partners.len() == 2));
    assert_eq!(open.count(), 3, "{:?}", got.report.left);
}

/// Two blocks that meet along one edge, and a sheet from it between them: a solid's edge is
/// no sheet's, and the three are left as they were.
#[test]
fn a_sheet_on_the_edge_two_blocks_share_is_still_left_open() {
    let size = [100.0, 10.0, 10.0].map(Length::from_mm);
    let block = |y: f64, z: f64| {
        let frame = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
        made::block(&frame, size, &Document::default())
            .unwrap()
            .body
    };
    let (a, b) = (block(0.0, 2.0), block(-10.0, -8.0));
    let s = fin(135.0, 5.0).plane(&Place::FLAT);
    let got = sew(&[&a, &b, &s]);
    let ambiguous = |l: &Left| matches!(l, Left::Ambiguous { .. });
    assert!(
        got.report.left.iter().any(ambiguous),
        "{:?}",
        got.report.left
    );
}
