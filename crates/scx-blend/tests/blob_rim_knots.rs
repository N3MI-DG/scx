// Written for solidcorex. Apache-2.0.
//! A round on the top rim of an extruded closed blob, its wall one B-spline of cubic pieces
//! (row PF4559): the wall's knot lines stand at the rim's own knots, so at each knot of the
//! spine a foot stands on a knot line of its support. Each side of the net's knot there is
//! the station's series on that side's piece (the pin's `solve_before` with
//! `sm_FeetOnKnots`' sides), in every mode, so the rails' pieces meet with one derivative
//! across every knot: the blob's profile is `C2`, so the round is too. The knots were
//! differenced before (one-sided, row PF4398), and the rail on the wall met at its knots
//! with derivatives `1e-10` to `2e-9` apart, so an app joining a rail's pieces where they
//! meet `C1` within `1e-12 (1 + size)` kept them three times.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The blob's closed uniform cubic B-spline's control points: seven about a circle of 20.
const BLOB: [[f64; 2]; 7] = [
    [20.0, 0.0],
    [13.0, 17.0],
    [-5.0, 21.0],
    [-19.0, 9.0],
    [-17.0, -9.0],
    [-4.0, -18.0],
    [14.0, -14.0],
];
const H: f64 = 10.0;
const R: f64 = 2.0;

/// The blob extruded to `H`: its seven Bézier pieces (the `C2` spline's, exactly) joined
/// into one wall.
fn blob(doc: Document) -> Brep {
    let p = |i: usize| {
        let [x, y] = BLOB[i % 7];
        Point2::new(x, y)
    };
    let mix = |a: Point2, b: Point2, wa: f64, wb: f64| {
        Point2::new(
            (wa * a.x + wb * b.x) / (wa + wb),
            (wa * a.y + wb * b.y) / (wa + wb),
        )
    };
    // a piece's end: `(p[i - 1] + 4 p[i] + p[i + 1]) / 6`
    let end = |i: usize| {
        let (a, b, c) = (p(i + 6), p(i), p(i + 1));
        Point2::new((a.x + 4.0 * b.x + c.x) / 6.0, (a.y + 4.0 * b.y + c.y) / 6.0)
    };
    let segs = (0..7)
        .map(|i| Segment::Cubic {
            start: end(i),
            c1: mix(p(i), p(i + 1), 2.0, 1.0),
            c2: mix(p(i), p(i + 1), 1.0, 2.0),
            end: end(i + 1),
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude_joined(
        &region,
        &[vec![true; 7]],
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(H)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The blob's top rim rounded by `R` under `proofs`.
fn rounded(proofs: Proofs) -> Brep {
    let doc = Document::default();
    let part = blob(doc);
    let rim = part
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Nurbs(n), .. }
                if n.points().iter().all(|q| q[2] == H))
        })
        .unwrap()
        .id();
    let asks = [BlendAsk {
        edges: vec![rim],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    }];
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(&part, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body
}

/// Over every NURBS edge of `body`, at each interior knot held `degree` times (where the
/// curve's pieces meet), the two pieces' derivatives' difference over `1 + |d|`: the largest,
/// and how many knots were read.
fn worst_c1(body: &Brep) -> (f64, usize) {
    let (mut worst, mut read) = (0.0_f64, 0);
    for e in body.edges() {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = e.shape()
        else {
            continue;
        };
        let (k, pts) = (n.knots(), n.points());
        let p = k.len() - pts.len() - 1;
        let mut i = p + 1;
        while i < k.len() - p - 1 {
            let mut m = 1;
            while i + m < k.len() - p - 1 && k[i + m] == k[i] {
                m += 1;
            }
            if m == p {
                let j = i - 1;
                let (l0, l1, r1) = (pts[j - 1], pts[j], pts[j + 1]);
                let (hl, hr) = (k[i] - k[i - 1], k[i + m] - k[i]);
                let dl: Vec<f64> = (0..3).map(|c| p as f64 * (l1[c] - l0[c]) / hl).collect();
                let dr: Vec<f64> = (0..3).map(|c| p as f64 * (r1[c] - l1[c]) / hr).collect();
                let size = dl.iter().map(|x| x * x).sum::<f64>().sqrt();
                let gap = (0..3)
                    .map(|c| (dl[c] - dr[c]) * (dl[c] - dr[c]))
                    .sum::<f64>()
                    .sqrt();
                worst = worst.max(gap / (1.0 + size));
                read += 1;
            }
            i += m;
        }
    }
    (worst, read)
}

/// The round's rails meet with one derivative at every knot of the rim, within
/// `1e-12 (1 + size)`, where a foot stands on the wall's knot line: the net's knot there
/// reads each side's series on its own piece.
#[test]
fn a_blob_rims_round_meets_c1_at_the_walls_knot_lines() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (worst, read) = worst_c1(&rounded(proofs));
        assert!(read >= 7, "{proofs:?}: {read} knots read");
        assert!(
            worst <= 1.0e-12,
            "{proofs:?}: worst {worst:e} over {read} knots"
        );
    }
}
