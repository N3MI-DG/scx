// Written for solidcorex. Apache-2.0.
//! The top edge of an extruded cubic rounded (row `PF1126`): a plane meeting a wall swept
//! square to it along a cubic, the round's closed form read before the march
//! ([`scx_surface::blend::Blend::extrusion_round`]). The rail on the wall is the cubic itself,
//! moved down by the radius: its degree, its one span and its control points, each the
//! profile's at `z = H - r`, bit for bit. The round's net is laid with the closed form's
//! series, so it needs a few tens of spans, not the hundreds the general series laid; and the
//! rounded part's volume is the closed form's.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

const H: f64 = 10.0;
const R: f64 = 2.0;
const CUBIC: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 4.0], [20.0, -4.0], [30.0, 0.0]];
/// A cubic whose ends run square to the walls at `x = 0` and `x = 30`.
const SQUARE_ENDS: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [20.0, 6.0], [30.0, 6.0]];

/// The profile closed by three lines above the cubic, extruded to `H`.
fn part(doc: Document, cubic: [[f64; 2]; 4]) -> Brep {
    let p = |a: [f64; 2]| Point2::new(a[0], a[1]);
    let [a, b, c, d] = cubic;
    let segs = vec![
        Segment::cubic(p(a), p(b), p(c), p(d)),
        Segment::line(p(d), p([d[0], 20.0])),
        Segment::line(p([d[0], 20.0]), p([a[0], 20.0])),
        Segment::line(p([a[0], 20.0]), p(a)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(H));
    let mut cx = scx_brep::op::PlainCx::new();
    scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The edges' NURBS curves whose control points all stand at height `z`.
fn nurbs_at(body: &Brep, z: f64) -> Vec<Vec<[f64; 3]>> {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            } if n.points().iter().all(|q| q[2] == z) => Some(n.points().to_vec()),
            _ => None,
        })
        .collect()
}

/// `part`'s top cubic edge rounded by `R` under `proofs`, checked solid.
fn rounded(doc: Document, part: &Brep, proofs: Proofs) -> Brep {
    let top = nurbs_at(part, H);
    assert_eq!(top.len(), 1, "{top:?}");
    let edge = part
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Nurbs(n), .. }
                if n.points().iter().all(|q| q[2] == H))
        })
        .unwrap()
        .id();
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    }];
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend_with(part, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    body
}

#[test]
fn the_wall_rail_of_a_rounded_extruded_cubic_is_the_cubic_moved() {
    let doc = Document::default();
    let body = rounded(doc, &part(doc, CUBIC), Proofs::Prove);
    // the profile's control points, in either direction along the rail
    let want: Vec<[f64; 3]> = CUBIC.iter().map(|&[x, y]| [x, y, H - R]).collect();
    let back: Vec<[f64; 3]> = want.iter().rev().copied().collect();
    let rails = nurbs_at(&body, H - R);
    assert!(rails.iter().any(|r| *r == want || *r == back), "{rails:?}");
}

/// The round's net is laid with the closed form's series: the fourth coefficient the
/// certificate reads is within a few times the true one (about 20 here, so spans of about
/// 0.04 in the spine's parameter meet the 5e-6 allowance), where the general series
/// overestimated it a hundred times and more and laid several times the spans. Over the
/// cubic's own parameters `[0, 1]` the net took 28 spans when written: at most 40.
///
/// The net also covers the run-on past both ends (row `PF1008`, to about `-0.19` and `1.19`).
/// There the wall is its own surface continued by the ruled tangent extension (row `PF1955`,
/// the pin's G1R), no longer the profile's cubic carried on, while the spine is still the
/// cubic carried on: the wall foot is no copy of the spine, the closed form disagrees with
/// the solved sections, and those spans take the general series (49 when written, 16 when
/// the wall was carried on as its cubic). All told 77 when written: at most 96.
#[test]
fn the_round_of_an_extruded_cubic_needs_few_spans() {
    let doc = Document::default();
    let body = rounded(doc, &part(doc, CUBIC), Proofs::Prove);
    // per blend face: its spans over the cubic's own parameters, and all of them
    let spans: Vec<(usize, usize)> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
                let mut k = p.net().knots(ParamAxis::U).to_vec();
                k.dedup();
                let own = (k.windows(2))
                    .filter(|w| matches!(w, [a, b] if *a >= 0.0 && *b <= 1.0))
                    .count();
                Some((own, k.len() - 1))
            }
            _ => None,
        })
        .collect();
    assert_eq!(spans.len(), 1, "{spans:?}");
    assert!(
        spans.iter().all(|&(own, all)| own <= 40 && all <= 96),
        "{spans:?}"
    );
}

/// Gauss-Legendre nodes and weights on `[0, 1]`, five points: exact for degree 9.
const GAUSS5: [(f64, f64); 5] = [
    (0.046_910_077_030_668, 0.118_463_442_528_095),
    (0.230_765_344_947_158, 0.239_314_335_249_683),
    (0.5, 0.284_444_444_444_444),
    (0.769_234_655_052_842, 0.239_314_335_249_683),
    (0.953_089_922_969_332, 0.118_463_442_528_095),
];

/// The cubic's point and derivative at `t`.
fn bezier(c: [[f64; 2]; 4], t: f64) -> ([f64; 2], [f64; 2]) {
    let s = 1.0 - t;
    let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let d = [
        -3.0 * s * s,
        3.0 * s * (s - 2.0 * t),
        3.0 * t * (2.0 * s - t),
        3.0 * t * t,
    ];
    let sum = |w: [f64; 4]| -> [f64; 2] {
        c.iter()
            .zip(w)
            .fold([0.0; 2], |[x, y], ([qx, qy], w)| [w * qx + x, w * qy + y])
    };
    (sum(b), sum(d))
}

/// The rounded part's volume in closed form: the prism less the round's cut, the corner's
/// spandrel `r^2 (1 - pi/4)` swept along the cubic. Swept along a plane curve, a section's
/// volume is `L A - M (theta1 - theta0)` (`M` its first moment about the edge across the
/// curve, `theta` the tangent's direction); the cubic's ends run the same way, so it is
/// `L A`. The profile's area (Green, `x dy` round the boundary: a quintic on the cubic, exact
/// with five Gauss points) and the cubic's length (Gauss over 256 pieces, to rounding).
#[test]
fn a_rounded_extruded_cubic_has_the_closed_form_volume() {
    cubic_round_has_the_closed_form_volume(Proofs::Prove);
}

/// PF5132: the same under `Proofs::Sample`, the mode SolidCraft runs by default. Before the
/// sampled fit took the walled net (PF4609), a sampled round between a plane and an extruded
/// spline wall kept the Hermite net; SolidCraft's `fillets_on_fillets` sketches its next
/// layers on those rounds' spring lines, which then strayed up to about 0.02 mm from the
/// pin's, and the part read 2.13 mm3 above the pin after its three r6 rounds.
#[test]
fn a_sampled_rounded_extruded_cubic_has_the_closed_form_volume() {
    cubic_round_has_the_closed_form_volume(Proofs::Sample);
}

fn cubic_round_has_the_closed_form_volume(proofs: Proofs) {
    let doc = Document::default();
    let cubic = SQUARE_ENDS;
    let body = rounded(doc, &part(doc, cubic), proofs);
    let [[ax, ay], _, _, [dx, dy]] = cubic;
    // x dy along the cubic, then the three lines (only the two upright ones carry dy)
    let on_cubic: f64 = GAUSS5
        .iter()
        .map(|&(t, w)| {
            let ([x, _], [_, vy]) = bezier(cubic, t);
            w * x * vy
        })
        .sum();
    let area = on_cubic + dx * (20.0 - dy) + ax * (ay - 20.0);
    let pieces = 256;
    let length: f64 = (0..pieces)
        .map(|i| {
            GAUSS5
                .iter()
                .map(|&(t, w)| {
                    let (_, [vx, vy]) = bezier(cubic, (f64::from(i) + t) / f64::from(pieces));
                    w * scx_num::fmath::hypot(vx, vy)
                })
                .sum::<f64>()
                / f64::from(pieces)
        })
        .sum();
    let truth = area * H - length * R * R * (1.0 - core::f64::consts::FRAC_PI_4);
    let got = volume(
        &body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the round's net is within the 5e-6 fit allowance of the true round, over about
    // `length * pi * R / 2` of area
    let within = 5e-6 * length * core::f64::consts::PI * R;
    assert!((got - truth).abs() <= within, "{proofs:?}: {got} {truth}");
}

/// PF1474: a line meets a round's procedural face (through its net within the zone, as the
/// ray pick reads it), where the line used to be refused as a NURBS meeting. At the cubic's
/// middle, `(15, 0)`, the round's section lies in the plane normal to the edge: a quarter
/// circle of radius `R` about `c`, `R` in from the edge along the profile's inward normal
/// and `R` down. The line from `c` out along the bisector of the inward normal's reverse and
/// `+z` meets the round once, at `R` along it; behind `c` it runs into the solid, off the face.
#[test]
fn a_line_meets_the_round_of_an_extruded_cubic_at_the_closed_form() {
    use scx_bodyq::face_line_hits;
    use scx_num::vector3d::{Point3, Vec3};
    let doc = Document::default();
    let body = rounded(doc, &part(doc, CUBIC), Proofs::Prove);
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_))))
        .unwrap()
        .id();
    // the cubic's tangent at its middle is 3 (10, -2); the solid lies to its left
    let (tx, ty) = (10.0_f64, -2.0_f64);
    let len = (tx * tx + ty * ty).sqrt();
    let n = (-ty / len, tx / len);
    let c = Point3::new(15.0 + R * n.0, R * n.1, H - R);
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let d = Vec3::new(-n.0 * s, -n.1 * s, s);
    let hits = face_line_hits(&body, face, c, d, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    let zone = doc.resolution().zone().mm();
    let want = c + d * R;
    assert!((hits[0].t - R).abs() <= zone, "{hits:?}");
    assert!((hits[0].point - want).length() <= zone, "{hits:?}");
}

/// The controls of a closed quintic Bezier blob, tangent-continuous at its seam `(10, 0)`
/// (it leaves and arrives going up).
const BLOB: [[f64; 2]; 6] = [
    [10.0, 0.0],
    [10.0, 12.0],
    [-12.0, 10.0],
    [-12.0, -10.0],
    [10.0, -12.0],
    [10.0, 0.0],
];

type V2 = [f64; 2];

/// The midpoints of consecutive controls.
fn mids(p: &[V2]) -> Vec<V2> {
    p.windows(2)
        .map(|w| {
            let (a, b) = (w.first().unwrap(), w.last().unwrap());
            [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
        })
        .collect()
}

/// A Bezier's controls split at its middle.
fn halves(c: &[V2]) -> [Vec<V2>; 2] {
    let (mut left, mut right) = (Vec::new(), Vec::new());
    let mut p = c.to_vec();
    while let (Some(&a), Some(&z)) = (p.first(), p.last()) {
        left.push(a);
        right.push(z);
        p = mids(&p);
    }
    right.reverse();
    [left, right]
}

/// The quintic's point and derivative at `t` (de Casteljau on the point and on its hodograph).
fn blob_at(t: f64) -> (V2, V2) {
    fn casteljau(c: &[V2], t: f64) -> V2 {
        let mut p = c.to_vec();
        while p.len() > 1 {
            p = p
                .windows(2)
                .map(|w| {
                    let (a, b) = (w.first().unwrap(), w.last().unwrap());
                    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
                })
                .collect();
        }
        *p.first().unwrap()
    }
    let hodo: Vec<V2> = BLOB
        .windows(2)
        .map(|w| {
            let (a, b) = (w.first().unwrap(), w.last().unwrap());
            [5.0 * (b[0] - a[0]), 5.0 * (b[1] - a[1])]
        })
        .collect();
    (casteljau(&BLOB, t), casteljau(&hodo, t))
}

/// PF2283 (1): the top edge of a prism extruded from a closed spline profile (a quintic blob
/// cut into four tangent-continuous pieces, one wall each: one segment cannot turn through
/// `2 pi`), rounded by `R = 1` inside. Each round between the plane and its extruded wall,
/// over a polynomial spine of degree 5 and a run inside the spine's domain, takes the walled
/// net (`Blend::walled`, up front): its net is quintic along the rim, not the Hermite net's
/// cubic. The volume is the closed
/// form's: the prism less the spandrel swept along the rim, `A_s (L - 2 pi d)`, `d` the
/// spandrel's centroid inward of the edge, since the profile is convex (its rim turns
/// through `2 pi`).
#[test]
fn the_round_of_an_extruded_closed_spline_takes_the_walled_net() {
    closed_spline_round_takes_the_walled_net(Proofs::Prove);
}

/// PF5132: the same under `Proofs::Sample` (see
/// [`a_sampled_rounded_extruded_cubic_has_the_closed_form_volume`]): the closed profile has
/// no end walls, so the spandrel's closed form holds with nothing cut at the ends.
#[test]
fn a_sampled_round_of_an_extruded_closed_spline_takes_the_walled_net() {
    closed_spline_round_takes_the_walled_net(Proofs::Sample);
}

fn closed_spline_round_takes_the_walled_net(proofs: Proofs) {
    let doc = Document::default();
    let p = |a: [f64; 2]| Point2::new(a[0], a[1]);
    // one quintic turns through too much for a segment: four pieces, joined tangent-continuously
    let mut pieces_of = vec![BLOB.to_vec()];
    for _ in 0..2 {
        pieces_of = pieces_of.iter().flat_map(|c| halves(c)).collect();
    }
    let segs: Vec<Segment> = pieces_of
        .iter()
        .map(|c| {
            let controls: Vec<Point2> = c.iter().map(|&a| p(a)).collect();
            Segment::bezier(&controls).unwrap()
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(H));
    let mut cx = scx_brep::op::PlainCx::new();
    let part = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let r = 1.0;
    let edges: Vec<_> = part
        .edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Nurbs(n), .. }
                if n.points().iter().all(|q| q[2] == H))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 4);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend_with(&part, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
    let degrees: Vec<usize> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
                Some(p.net().knot_vector(ParamAxis::U).degree())
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        degrees, [5; 4],
        "the Hermite net is cubic, the walled net quintic along the rim"
    );
    // the closed form's volume
    let pieces = 256;
    let gauss = |f: &dyn Fn(f64) -> f64| -> f64 {
        (0..pieces)
            .map(|i| {
                GAUSS5
                    .iter()
                    .map(|&(t, w)| w * f((f64::from(i) + t) / f64::from(pieces)))
                    .sum::<f64>()
                    / f64::from(pieces)
            })
            .sum()
    };
    let area = gauss(&|t| {
        let ([x, _], [_, vy]) = blob_at(t);
        x * vy
    });
    let length = gauss(&|t| {
        let (_, [vx, vy]) = blob_at(t);
        scx_num::fmath::hypot(vx, vy)
    });
    assert!(area > 0.0, "counter-clockwise");
    let pi = core::f64::consts::PI;
    let a_s = r * r * (1.0 - pi / 4.0);
    let d = r * (5.0 / 6.0 - pi / 4.0) / (1.0 - pi / 4.0);
    let truth = area * H - a_s * (length - 2.0 * pi * d);
    let got = volume(
        &body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let within = 5e-6 * length * pi * r;
    assert!((got - truth).abs() <= within, "{proofs:?}: {got} {truth}");
}

/// PF4609 (SolidCraft's `filleted_spline_blob`): a closed spline fitted through seven points,
/// kept as one edge in Bézier form (its pieces joined with a tangent and a curvature, each
/// joint a knot three times), extruded 10 and its top rim rounded by 2. The round is the
/// walled net under the certified fit and the sampled fit alike (the pin builds it whatever
/// "Certify geometry" says): the spine read on the plane foot's knots by its pieces'
/// blossoms, its rim on the top face the foot as the fit gave it, one compact quintic (the
/// pin's 111 control points, against the traced rail's 346, each inner joint a knot three
/// times), no inner knot held five times, and the profile's offset by the radius to within
/// the fit's share of the tolerance.
#[test]
fn a_rounded_fitted_closed_spline_has_its_rim_as_one_compact_spline() {
    use scx_planar::spline::{Closure, fit_beziers};
    let doc = Document::default();
    let blob = [
        [30., 0.],
        [20., 18.],
        [0., 22.],
        [-22., 12.],
        [-28., -6.],
        [-10., -20.],
        [12., -16.],
        [30., 0.],
    ];
    let pts: Vec<Point2> = blob.iter().map(|a| Point2::new(a[0], a[1])).collect();
    let segs: Vec<Segment> = fit_beziers(&pts, Closure::Closed)
        .unwrap()
        .iter()
        .map(|[a, b, c, d]| Segment::cubic(*a, *b, *c, *d))
        .collect();
    let joins = vec![vec![true; segs.len()]];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(H));
    let mut pcx = scx_brep::op::PlainCx::new();
    let part = scx_make::extrude_joined(&region, &joins, &Frame::WORLD, span, &mut pcx.cx(&doc))
        .unwrap()
        .body;
    let at_height = |body: &Brep, z: f64| {
        body.edges()
            .find_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Nurbs(n),
                    interval,
                } if n.points().iter().all(|q| q[2] == z) => Some((n.clone(), *interval, e.id())),
                _ => None,
            })
            .unwrap()
    };
    let (base, base_on, _) = at_height(&part, 0.0);
    let (_, _, top) = at_height(&part, H);
    // the profile drawn as fine chords
    let chords = 100_000;
    let line: Vec<[f64; 2]> = (0..=chords)
        .map(|i| {
            let t = base_on.min() + base_on.length() * f64::from(i) / f64::from(chords);
            let p = Curve::Nurbs(base.clone()).point(t);
            [p.x, p.y]
        })
        .collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let asks = [BlendAsk {
            edges: vec![top],
            size: Size::Radius(Length::from_mm(R)),
            section: Section::Circle,
        }];
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = blend_with(&part, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body;
        let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
        let (rim, rim_on, _) = at_height(&body, H);
        let p = rim.degree();
        assert_eq!(p, 5, "{proofs:?}: the walled net's quintic foot");
        assert!(
            rim.points().len() < 536 / 3,
            "{proofs:?}: the rim holds {} control points",
            rim.points().len()
        );
        let inner = rim.knots().get(p + 1..rim.knots().len() - p - 1).unwrap();
        assert!(
            inner
                .windows(p)
                .all(|w| w.iter().any(|k| Some(k) != w.first())),
            "{proofs:?}: an inner knot {p} times: {:?}",
            rim.knots()
        );
        let mut worst = 0.0_f64;
        for i in 0..=400 {
            let t = rim_on.min() + rim_on.length() * f64::from(i) / 400.0;
            let q = Curve::Nurbs(rim.clone()).point(t);
            let d = line
                .windows(2)
                .map(|w| {
                    let ([ax, ay], [bx, by]) = (*w.first().unwrap(), *w.last().unwrap());
                    let (ux, uy) = (bx - ax, by - ay);
                    let s =
                        (((q.x - ax) * ux + (q.y - ay) * uy) / (ux * ux + uy * uy)).clamp(0.0, 1.0);
                    scx_num::fmath::hypot(q.x - ax - s * ux, q.y - ay - s * uy)
                })
                .fold(f64::INFINITY, f64::min);
            worst = worst.max((d - R).abs());
        }
        // SolidCraft's bar: a tenth of the round's tolerance, plus the chords' bulge
        assert!(
            worst <= 4e-6,
            "{proofs:?}: the rim is {worst} off the offset"
        );
    }
}
