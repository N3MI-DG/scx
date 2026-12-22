// Written for solidcorex. Apache-2.0.
//! The pin's `a_top_round_rolling_onto_an_earlier_foot_round_before_its_end_builds`
//! (`solidcore-ops/tests/tangent_rollover.rs`, #29742; batch D10, row PF5057).
//!
//! A block x -20 to 20, y 0 to 40, z 0 to 20 with a pocket cut in from its face x = 20: the
//! pocket's end wall x = 5, its side walls y = 10 and y = 26 and its floor
//! `z = 4 + 0.75 (y - 10)`. The end wall's foot is rounded 2.3 first (a concave round whose
//! axis runs 2.3 from the end wall and the floor). Then the end wall's top edge (x = 5, z = 20)
//! is rounded `r`. Past `r = 1.125` the ball rolls off the end wall onto the foot round from
//! `y = 26 - (r - 1.125) / 0.75` on, before the round ends at the side wall y = 26.
//!
//! Built and sound for every `r`. The volume taken is 16 lengths of the round's section
//! `r^2 (1 - pi/4)` (both ends cut square by the side walls), less what the rolled piece leaves:
//! at most its length times the ball's shift there times the section's boundary
//! (`pi r / 2 + r`). At r 1, which does not roll over, it is exactly that volume.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The foot round's radius.
const FOOT: f64 = 2.3;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pocket's floor height at `y`.
fn floor(y: f64) -> f64 {
    4.0 + 0.75 * (y - 10.0)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?}: {}", best.0);
    best.1.unwrap()
}

fn round(b: &Brep, e: EdgeId, r: f64) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The block less the pocket, its end wall's foot rounded [`FOOT`]. The pocket is the prism of
/// its section in the plane x = 5 (y 10 to 26, from the floor up to z = 24) run to x = 25.
fn sloped_pocket() -> Brep {
    let section = [
        (10.0, 24.0),
        (10.0, floor(10.0)),
        (26.0, floor(26.0)),
        (26.0, 24.0),
    ];
    let corners: Vec<Point3> = [5.0, 25.0]
        .iter()
        .flat_map(|&x| section.iter().map(move |&(y, z)| p3(x, y, z)))
        .collect();
    // the section runs counter-clockwise about +x
    let rings: [&[usize]; 6] = [
        &[3, 2, 1, 0],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    let pocket = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    let f = Frame::new(p3(-20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = with_cx(|cx| scx_make::block(&f, [40.0, 40.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let b =
        with_cx(|cx| scx_boolean::boolean(&block, &pocket, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    let foot = edge_at(&b, p3(5.0, 18.0, floor(18.0)));
    round(&b, foot, FOOT).unwrap()
}

/// The centre of the top round `r`'s ball at `y` and its contact on the end wall or, once it
/// has rolled over (`h < 0`, `h` its centre's height over the foot round's axis along the end
/// wall's normal in y, z), on the foot round: `FOOT + r` from that axis, the contact `r` back
/// toward it.
fn ball(r: f64, y: f64) -> (Point3, Point3) {
    let h = -0.6 * (y - 10.0) + 0.8 * (20.0 - r - floor(10.0) - 1.25 * FOOT);
    if h >= 0.0 {
        return (p3(5.0 - r, y, 20.0 - r), p3(5.0, y, 20.0 - r));
    }
    let reach = FOOT + r;
    let dx = -(reach * reach - h * h).sqrt();
    let c = p3(5.0 + FOOT + dx, y, 20.0 - r);
    let back = Vec3::new(dx, -0.6 * h, 0.8 * h) * (r / reach);
    (c, c - back)
}

/// How far `p` lies from the nearest edge of `b`: each curve's nearest of 256 samples, then
/// narrowed between its neighbours.
fn off_edges(b: &Brep, p: Point3) -> f64 {
    let mut best = f64::INFINITY;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |k: f64| interval.min() + interval.length() * k.clamp(0.0, 1.0);
        let far = |k: f64| (curve.point(at(k)) - p).length();
        let near = (0..=256)
            .map(|i| f64::from(i) / 256.0)
            .min_by(|x, y| far(*x).total_cmp(&far(*y)))
            .unwrap();
        let (mut lo, mut hi) = (near - 1.0 / 256.0, near + 1.0 / 256.0);
        for _ in 0..80 {
            let (x, y) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if far(x) < far(y) {
                hi = y;
            } else {
                lo = x;
            }
        }
        best = best.min(far(f64::midpoint(lo, hi)));
    }
    best
}

/// The top round `r` of each of `radii` builds sound, taking the volume above.
fn top_rounds(radii: &[f64]) {
    let before_body = sloped_pocket();
    let before = vol(&before_body);
    for &r in radii {
        let top = edge_at(&before_body, p3(5.0, 18.0, 20.0));
        let b = round(&before_body, top, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Import)).unwrap();
        assert!(report.list.is_empty(), "r {r}: {:?}", report.list);
        assert_eq!(report.class, Class::Solid, "r {r}");
        let section = r * r * (1.0 - PI / 4.0);
        let removed = before - vol(&b);
        let rolls_at = 26.0 - (r - 1.125) / 0.75;
        // both rails are the ball's contacts, up to the round's end on the top face at y = 26
        let rolled = (26.0 - rolls_at).max(0.0);
        let on_both = [12.0, 18.0, rolls_at.min(26.0) - 0.5]
            .into_iter()
            .chain([0.25, 0.5, 0.75].map(|f| 26.0 - rolled * (1.0 - f)));
        for y in on_both {
            let (c, wall) = ball(r, y);
            for q in [p3(c.x, y, 20.0), wall] {
                let off = off_edges(&b, q);
                assert!(off < 1e-5, "r {r}: {q:?} off by {off}");
            }
        }
        let (end, _) = ball(r, 26.0);
        let off = off_edges(&b, p3(end.x, 26.0, 20.0));
        assert!(off < 1e-5, "r {r}: the round's end on the top off by {off}");
        let bound = if rolls_at < 26.0 {
            let shift = end.x - (5.0 - r);
            (26.0 - rolls_at) * shift * (PI * r / 2.0 + r)
        } else {
            1e-6
        };
        assert!(
            (removed - 16.0 * section).abs() <= bound,
            "r {r}: removed {removed}, 16 sections {} (bound {bound})",
            16.0 * section
        );
    }
}

/// r 1: the ball stays on the end wall to the round's end.
#[test]
fn a_top_round_short_of_the_earlier_foot_round_takes_its_sections() {
    top_rounds(&[1.0]);
}

/// r 1.2 to 2: the ball rolls onto the foot round before the end, whose face cuts both rails
/// (#29742, the pin's four radii).
#[test]
fn a_top_round_rolling_onto_an_earlier_foot_round_before_its_end_builds() {
    top_rounds(&[1.2, 1.4, 1.6, 2.0]);
}
