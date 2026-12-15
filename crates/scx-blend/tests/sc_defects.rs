// Written for solidcorex. Apache-2.0.
//! SolidCraft calls scx once answered with a defect (row `PF4403`), each on the cause's
//! smallest body, at the pin's answer on the same operands:
//!
//! - a 62.17 x 21 x 10 block less a quarter of a radius-21 cylinder about its far bottom
//!   corner's vertical edge: where the arc meets the long side tangentially, the vertical
//!   edge is a knife edge (the faces' outward normals turn by pi). A round of 1e-5 on it is
//!   too small: refused naming 8 zones across a chord of 2, `4e-5 (1 + 1e-6)`, as the pin's
//!   `RoundTooSmall` names (row `PF4419`, `knife_edge_sizes_never_panic`). The turn is read
//!   from the faces' outward normals, as the pin's `face_normal`; read from the surfaces'
//!   natural normals it was 0 (tangent), the edge was left to the blend and it ended in
//!   `Defect(Rib)`.
//! - the same body's corner where the side, the top and the arc meet, its three edges rounded
//!   0.001 (`rounds_ending_in_a_sphere_of_any_size_never_panic`): the corner's ball is solved
//!   for its feet's directions over the radius, so the system is of unit size; at 0.001 mm it
//!   was of size 1e-6, its determinant under the solver's floor, refused as feet spanning a
//!   hemisphere. The pin builds 10 faces, 21 edges, 13 vertices, volume 9591.394081377.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, TurnChoice};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The cylinder's radius, and the block's length past its axis's foot.
const R: f64 = 21.0;
/// The block's length: the cylinder's axis is at its far end.
const L: f64 = 62.166_666_666_666_664;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The block 0..L by -R..0 by 0..10 less the cylinder of radius R about (L, -R): the arc
/// from (L - R, -R) to (L, 0) meets the side y = 0 tangentially at (L, 0).
fn knifed() -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(p(0.0, -R), p(L - R, -R)),
        Segment::arc(p(L, -R), p(L - R, -R), p(L, 0.0), Sense::Reversed),
        Segment::line(p(L, 0.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(0.0, -R)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
}

fn mitre() -> BlendOptions {
    BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    }
}

#[test]
fn a_round_on_a_knife_edge_under_the_narrowest_is_refused_naming_it() {
    let b = knifed();
    let e = edge_at(&b, [L, 0.0, 5.0]);
    let err = run(&b, &[round(&[e], 1e-5)], &mitre()).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused, "{err}");
    let InsertError::TooSmall { edge, fits } = err else {
        panic!("{err}");
    };
    assert_eq!(edge, e);
    // the pin's smallest_radius: 8 zones across the chord 2 sin(pi / 2), raised by 1e-6
    let zone = Document::default().resolution().zone().mm();
    let least = 8.0 * zone / 2.0 * (1.0 + 1e-6);
    assert!((fits - least).abs() <= 1e-12 * least, "{fits} != {least}");
}

#[test]
fn three_rounds_of_a_thousandth_close_their_corner_with_a_ball() {
    let b = knifed();
    let es = [
        edge_at(&b, [0.5 * (L - R), -R, 10.0]),
        edge_at(&b, [L - R, -R, 5.0]),
    ];
    // the top arc, by its middle
    let half = core::f64::consts::FRAC_PI_4;
    let arc = edge_at(
        &b,
        [
            L - R * scx_num::fmath::cos(half),
            -R + R * scx_num::fmath::sin(half),
            10.0,
        ],
    );
    let built = run(&b, &[round(&[es[0], arc, es[1]], 0.001)], &mitre()).unwrap();
    full_clean(&built);
    assert_eq!(
        [
            built.faces().count(),
            built.edges().count(),
            built.vertices().count()
        ],
        [10, 21, 13]
    );
    // the pin's volume on the same operands
    let v = vol(&built);
    assert!((v - 9_591.394_081_377).abs() < 1e-6, "{v}");
}
