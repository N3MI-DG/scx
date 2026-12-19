// Written for solidcorex. Apache-2.0.
//! Row PF5338's minimal case: a block whose top is one degree-1 NURBS face folded down by
//! 0.36 degrees along `x = XK` (two planes, a `C0` knot line between them), its front edge
//! rounded 6.1. Under the top the ball meets the far plane before its contact reaches the
//! fold: at the change-over it touches the front wall and both planes at once, the two top
//! feet `2 r sin(theta / 2)` apart (a valley's lune, [`scx_surface::blend::ValleyLune`]).

#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendFace, FaceEnd, Size, blend, faces_under, plan_under};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::{NetFit, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The block's length along `x`, its depth along `y` and its height at the front-left.
const L: f64 = 40.0;
const W: f64 = 20.0;
const H: f64 = 20.0;
/// Where the top folds.
const XK: f64 = 20.0;
/// The round's radius.
const R: f64 = 6.1;

/// The block whose top falls by `deg` degrees past `x = XK`, its top one degree-1 NURBS
/// surface over both planes (`u = x`, `v = y`), merged into one face. With `one_edge`, the
/// top's front edge is one edge too: one degree-1 NURBS curve through the fold's vertex, a
/// `C0` knot there (as E136 crosses its support's knot lines inside one edge).
fn folded(deg: f64, one_edge: bool) -> Brep {
    let doc = Document::default();
    let drop = (L - XK) * fmath::tan(deg.to_radians());
    let profile = [[0.0, 0.0], [L, 0.0], [L, H - drop], [XK, H], [0.0, H]];
    let p: Vec<Point2> = profile.iter().map(|&[x, z]| Point2::new(x, z)).collect();
    let next = p.iter().cycle().skip(1);
    let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    // the profile on the plane y = 0 (its y the body's z), swept toward +y
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-W), Length::ZERO);
    let body = made::extrude(&region, &frame, span, &doc).unwrap().body;
    let u = KnotVector::new(1, vec![0.0, 0.0, XK, L, L]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, W, W]).unwrap();
    let rows = [0.0, XK, L].map(|x| {
        let z = H - (x - XK).max(0.0) * fmath::tan(deg.to_radians());
        [[x, 0.0, z], [x, W, z]]
    });
    let net = Net::new(3, 2, rows.concat()).unwrap();
    let top = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
    let tops: Vec<_> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(q) => {
                let m: Vec3 = q.frame().z().into();
                m.z.abs() > 0.5 && q.frame().origin().z > 1.0
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 2, "{tops:?}");
    let mut draft = body.edit();
    for f in &tops {
        draft.face_mut(*f).unwrap().surface = top.clone();
    }
    draft.merge_faces(&BTreeSet::new(), &doc).unwrap();
    let front: Vec<_> = body
        .edges()
        .filter(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| p.y.abs() < 1e-9 && p.z > 1.0)
        })
        .map(|e| (e.id(), e.start().point(), e.end().point()))
        .collect();
    assert_eq!(front.len(), 2, "{front:?}");
    if one_edge {
        // both run one way round the front face's loop: the chain's points in that order
        let rises = front.iter().any(|(_, a, b)| a.x < XK && b.x > a.x);
        let mut points = [0.0, XK, L].map(|x| {
            let z = H - (x - XK).max(0.0) * fmath::tan(deg.to_radians());
            [x, 0.0, z]
        });
        if !rises {
            points.reverse();
        }
        let k = (points[1][0] - points[0][0]).abs();
        let knots = KnotVector::new(1, vec![0.0, 0.0, k, L, L]).unwrap();
        let chain = Arc::new(NurbsCurve::new(knots, points.to_vec(), None).unwrap());
        for (e, a, _) in &front {
            let first = (a.x - points[0][0]).abs() < 1e-9;
            let interval = if first {
                Extent1d::new(0.0, k)
            } else {
                Extent1d::new(k, L)
            };
            draft.edge_mut(*e).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(chain.clone()),
                interval: interval.unwrap(),
            };
        }
    }
    for f in body.faces() {
        // the top face merged away is not live
        if draft.face_mut(f.id()).is_none() {
            continue;
        }
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    if one_edge {
        let v = body
            .vertices()
            .find(|v| (v.point() - Point3::new(XK, 0.0, H)).length() < 1e-9)
            .unwrap()
            .id();
        draft
            .join_edges_at_fitting(v, &doc, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

fn edge_near(b: &Brep, q: Point3) -> EdgeId {
    let d = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=400)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                (curve.point(t) - q).length()
            })
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges().min_by(|x, y| d(x).total_cmp(&d(y))).unwrap().id()
}

/// The front edge on side `x` of the fold alone, rounded `R` under `proofs`.
fn one(b: &Brep, x: f64, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_near(b, Point3::new(x, 0.0, H))],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|r| r.done.body)
}

/// Simpson's rule for `f` over `[a, b]` in `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// Row PF5338 s4e3b (review-pf5338-capvalley-1218-response.md): each front edge of the
/// two-edge block alone, rounded 6.1 under `Proofs::Sample`, builds Full clean through the
/// valley inside its cap at the fold's vertex. The cap (`x = 20` on the left edge E10, the
/// plane through `(20, 0, 20)` square to `d = (cos theta, 0, -sin theta)` on the right edge
/// E7) cuts the ball's lune at `C = (XK - a, r, H - r)`, `a = r tan(theta / 2)`: its new
/// faces are the kept piece, the cap-side piece (one rail, on the wall), the lune clipped
/// (four-sided), the sliver clipped (three-sided, its corner the fold `k = (20, r, 20)` on
/// the cap) and the cap, five in all.
///
/// The removal, in polar `(rho, phi)` about the line through `C` along `y` (`phi` from the
/// left top's normal toward `+x`) and `s` along `y` from `C` (the corner, `s` in `[-r, 0]`),
/// is the mirror of itself across the fold's bisector, which holds `C`: the two edges share
/// the cap-side part `V`, and on E10 (the mirror on E7):
/// - the lune's wedge from `phi = 0` to `theta / 2`, under the left top `rho = r / cos phi`:
///   `r^3 (tan(theta / 2) / 2 - theta / 6)`;
/// - on to `phi = theta`, under the cap `rho = a / sin phi` (below the fallen top there): over
///   `s` the part outside the ball's slice `rho = sqrt(r^2 - s^2)`: `(rho^2 - r^2) r / 2 + r^3
///   / 6` where the cap stands off the ball's whole slice (`rho >= r`), else `(r - q)^2 (r + 2
///   q) / 6` with `q = sqrt(r^2 - rho^2)` (the cap cuts the section from `w`);
/// - the cap-side piece past the fallen piece's section plane (square to `d` through `C`):
///   its corner section `A` at height `h` along the fallen top's normal spans `r - sqrt(r^2 -
///   h^2)` across and reaches `(a - h sin theta) / cos theta` along `d` to the cap, for `h` up
///   to `a / sin theta`.
///
/// So E10 removes `A (XK - a) + V`, E7 `V + A (L - C.x) / cos theta - tan theta r^3 / 6` (the
/// fallen piece to the end face, as in the one-edge block's test), `A = r^2 (1 - pi / 4)`.
/// The two integrals are read by Simpson's rule (to `1e-12`). Each run is straight here, so
/// the pieces' nets are the true rounds to rounding: the removal is read to `1e-6` (the
/// volume's `1e-9` relative is 1.6e-7; measured 5.8e-11 on both), well under the clipped
/// lune's own part (`V` less the piece's, about 0.1), so a lost sector shows.
#[test]
fn a_folded_top_s_front_edge_builds_its_lune_clipped_by_the_cap() {
    let theta = 0.36_f64.to_radians();
    let b = folded(0.36, false);
    let a = R * fmath::tan(0.5 * theta);
    let area = R * R * (1.0 - core::f64::consts::FRAC_PI_4);
    let r3 = R * R * R;
    let (st, ct) = fmath::sin_cos(theta);
    let wedge = r3 * (0.5 * fmath::tan(0.5 * theta) - theta / 6.0);
    let under_cap = simpson(
        |phi| {
            let rho = a / fmath::sin(phi);
            if rho >= R {
                (rho * rho - R * R) * R / 2.0 + r3 / 6.0
            } else {
                let q = (R * R - rho * rho).sqrt();
                (R - q) * (R - q) * (R + 2.0 * q) / 6.0
            }
        },
        0.5 * theta,
        theta,
        2000,
    );
    let piece = simpson(
        |h| (a - h * st) * (R - (R * R - h * h).sqrt()),
        0.0,
        a / st,
        2000,
    ) / ct;
    let v = wedge + under_cap + piece;
    let cx_ = XK - a;
    let left = area * cx_ + v;
    let right = v + area * (L - cx_) / ct - fmath::tan(theta) * r3 / 6.0;
    let within = 1e-6;
    for (x, want) in [(10.0, left), (30.0, right)] {
        let body = one(&b, x, Proofs::Sample).unwrap_or_else(|e| panic!("x {x}: {e} {e:?}"));
        let removed = vol(&b) - vol(&body);
        assert!(
            (removed - want).abs() <= within,
            "x {x}: {removed} for {want}"
        );
        let doc = Document::default();
        let mut settings = Settings::new();
        settings.proofs = Proofs::Sample;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "x {x}: {found:?}");
        assert!(found.undecided.is_empty(), "x {x}: {found:?}");
        assert_eq!(body.faces().count(), b.faces().count() + 5, "x {x}");
        let spheres = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .count();
        assert_eq!(spheres, 1, "x {x}");
    }
}

/// Row PF5338 s4e3 (review-pf5338-capvalley-1218-response.md, construction steps 1-3): each
/// front edge of the two-edge block alone, rounded 6.1 under `Proofs::Sample`. The cap at
/// the fold's vertex cuts the lune's section of the piece between the cap and the
/// change-over (the cap-side piece, on the fallen top on the left edge E10, on the left top
/// on the right edge E7) and keeps the other piece's section whole. That piece's rail on the
/// top lies wholly past the cap, so geom builds it with one rail, on the wall
/// ([`scx_blend::CapPiece`]), carried on the other piece's valley end (insert builds it,
/// s4e3b, the test above). Closed form: the
/// ball's centre `c = (XK - a, r, H - r)`, `a = r tan(theta / 2)`, the apex `w = c - r y`.
/// The left top's section is `c + r (-cos phi y + sin phi z)`, the fallen top's `c + r
/// (-cos phi y + sin phi (sin theta, 0, cos theta))`. E10's cap `x = 20` cuts the fallen
/// one where `r sin phi sin theta = a`; E7's, the plane through `(20, 0, 20)` square to `(cos
/// theta, 0, -sin theta)`, cuts the left one where `r (1 - sin phi) sin theta = a cos
/// theta`: both at `sin phi = 1 / (1 + cos theta)`, `r phi = 3.19398729` (t2's length).
/// The piece's section runs from `w` to that cut `a`, its cap cut from its rail's end on the
/// cap's plane to `a` on that plane, and its rail on the wall from the cap to `w`.
#[test]
fn a_folded_top_s_cap_side_piece_keeps_one_rail_to_the_cap_s_cut() {
    let theta = 0.36_f64.to_radians();
    let b = folded(0.36, false);
    let a = R * fmath::tan(0.5 * theta);
    let c = Point3::new(XK - a, R, H - R);
    let w = Point3::new(XK - a, 0.0, H - R);
    let phi = fmath::asin(1.0 / (1.0 + fmath::cos(theta)));
    assert!((R * phi - 3.193_987_29).abs() <= 1e-8, "{}", R * phi);
    let (s, co) = fmath::sin_cos(phi);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let fallen = Vec3::new(fmath::sin(theta), 0.0, fmath::cos(theta));
    let d = Vec3::new(fmath::cos(theta), 0.0, -fmath::sin(theta));
    let vertex = Point3::new(XK, 0.0, H);
    let tol = Length::from_mm(5e-6);
    let within = 2.0 * tol.mm();
    let near = |p: Point3, q: Point3| p.distance(q) <= within;
    // (pick, the cap's end, where the cap cuts the piece's section, the cap's plane normal)
    let cases = [
        (
            10.0,
            0,
            c + (y * -co + fallen * s) * R,
            Vec3::new(1.0, 0.0, 0.0),
        ),
        (30.0, 1, c + (y * -co + Vec3::new(0.0, 0.0, 1.0) * s) * R, d),
    ];
    for (x, end, cut_at, n) in cases {
        let ask = BlendAsk {
            edges: vec![edge_near(&b, Point3::new(x, 0.0, H))],
            size: Size::Radius(Length::from_mm(R)),
            section: Section::Circle,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let p = plan_under(&b, &[ask], tol, &mut budget, &stop, Proofs::Sample).unwrap();
        let sample = Proofs::Sample;
        let got = faces_under(&b, &p, 0, tol, NetFit::Exact, sample, &mut budget, &stop).unwrap();
        // one face, the far piece, its valley end at the cap's side carrying the piece
        assert_eq!(got.len(), 1, "x {x}: {got:?}");
        let Some(FaceEnd::Valley {
            cap: Some(piece), ..
        }) = got[0].ends().get(end)
        else {
            panic!("x {x}: no capped valley end {:?}", got[0].ends());
        };
        assert_eq!(piece.end(), end);
        assert!(near(piece.a(), cut_at), "x {x}: {:?} {cut_at:?}", piece.a());
        let on_plane = |q: Point3| (q - vertex).dot(n).abs() <= within;
        assert!(
            on_plane(cut_at),
            "x {x}: the closed form's cut off the plane"
        );
        // the section from w to a, on the ball
        let ends = |o: Extent1d, f: &dyn Fn(f64) -> Point3| [f(o.min()), f(o.max())];
        let sec = piece.section();
        let [s0, s1] = ends(sec.over(), &|t| sec.curve().point(t));
        assert!(
            (near(s0, w) && near(s1, cut_at)) || (near(s1, w) && near(s0, cut_at)),
            "x {x}: section {s0:?}..{s1:?}"
        );
        let mid = sec.curve().point(sec.over().mid());
        assert!((mid.distance(c) - R).abs() <= within, "x {x}: {mid:?}");
        // the rail on the wall from the cap to w
        let rail = piece.rail();
        let [r0, r1] = ends(rail.over(), &|t| rail.curve().point(t));
        let [at_cap, at_w] = if end == 0 { [r0, r1] } else { [r1, r0] };
        assert!(near(at_w, w), "x {x}: rail at the station {at_w:?}");
        assert!(on_plane(at_cap), "x {x}: rail at the cap {at_cap:?}");
        assert!(
            r0.y.abs() <= within && r1.y.abs() <= within,
            "x {x}: rail off the wall"
        );
        // the cap cut from the rail's end to a, on the plane
        let cut = piece.cut();
        let [c0, c1] = ends(cut.over(), &|t| cut.curve().point(t));
        assert!(
            (near(c0, at_cap) && near(c1, cut_at)) || (near(c1, at_cap) && near(c0, cut_at)),
            "x {x}: cut {c0:?}..{c1:?}"
        );
        for i in 0..=8 {
            let t = cut.over().min() + cut.over().length() * f64::from(i) / 8.0;
            assert!(
                on_plane(cut.curve().point(t)),
                "x {x}: cut off the plane at {t}"
            );
        }
    }
}

/// Row PF5338 s4c: the one-edge block's round, planned and built alone under
/// `Proofs::Sample` (the trace at the document's tolerance, the pin's sampled nets), is split at the valley's change-over into two
/// faces, one per piece of the top, each on its own net and each ending there on its section:
/// from the ball's foot `w` on the front wall to its foot on that piece. With `a = r tan(theta
/// / 2)` the ball is centred at `(XK - a, r, H - r)`, so `w = (XK - a, 0, H - r)`, the left
/// piece's foot `pa = (XK - a, r, H)` and the fallen piece's `pb = pa + r (sin theta, 0, cos
/// theta - 1)`, `2 r sin(theta / 2)` from `pa`. The lune between the two sections is not
/// built yet (s4d), so the blend is refused over it (the test above); each section's ends and
/// each face's rails' ends there are the closed form's within the resolution (the trace's
/// tolerance, twice).
#[test]
fn the_folded_top_s_round_is_split_at_the_change_over_one_face_per_piece() {
    let theta = 0.36_f64.to_radians();
    let b = folded(0.36, true);
    let ask = BlendAsk {
        edges: vec![edge_near(&b, Point3::new(10.0, 0.0, H))],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let tol = Length::from_mm(5e-6);
    let within = 2.0 * tol.mm();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let p = plan_under(&b, &[ask], tol, &mut budget, &stop, Proofs::Sample).unwrap();
    let sample = Proofs::Sample;
    let got = faces_under(&b, &p, 0, tol, NetFit::Exact, sample, &mut budget, &stop).unwrap();
    assert_eq!(got.len(), 2, "{got:?}");
    let a = R * fmath::tan(0.5 * theta);
    let w = Point3::new(XK - a, 0.0, H - R);
    let pa = Point3::new(XK - a, R, H);
    let pb = pa + Vec3::new(R * fmath::sin(theta), 0.0, R * (fmath::cos(theta) - 1.0));
    let j = 2.0 * R * fmath::sin(0.5 * theta);
    assert!(
        (pa.distance(pb) - j).abs() <= 1e-12,
        "{} {j}",
        pa.distance(pb)
    );
    let near = |x: Point3, y: Point3| x.distance(y) <= within;
    // each face's one valley end: its station, the lune, and the section's two ends
    let valley = |f: &BlendFace| -> (usize, f64, [Point3; 3], [Point3; 2]) {
        let mut ends = f.ends().iter().enumerate().filter_map(|(k, e)| match e {
            FaceEnd::Valley { lune, t, rib, .. } => {
                let o = rib.over();
                let ab = [rib.curve().point(o.min()), rib.curve().point(o.max())];
                Some((k, *t, [lune.other, lune.feet[0], lune.feet[1]], ab))
            }
            _ => None,
        });
        let one = ends.next().unwrap_or_else(|| panic!("no valley end {f:?}"));
        assert!(ends.next().is_none(), "two valley ends {f:?}");
        one
    };
    let [(k0, t0, l0, s0), (k1, t1, l1, s1)] = [&got[0], &got[1]].map(valley);
    // the first piece ends there and the second starts there, at one station, one lune
    assert_eq!((k0, k1), (1, 0));
    assert_eq!(t0.to_bits(), t1.to_bits());
    assert_eq!(l0, l1);
    let [other, fa, fb] = l0;
    assert!(near(other, w), "{other:?} {w:?}");
    let feet = if near(fa, pa) { [fa, fb] } else { [fb, fa] };
    assert!(
        near(feet[0], pa) && near(feet[1], pb),
        "{l0:?} {pa:?} {pb:?}"
    );
    // each section runs from w to its own piece's foot, and each rail ends on it
    for (f, s, k, foot) in [(&got[0], s0, k0, fa), (&got[1], s1, k1, fb)] {
        let ok = (near(s[0], w) && near(s[1], foot)) || (near(s[1], w) && near(s[0], foot));
        assert!(ok, "{s:?} {w:?} {foot:?}");
        for r in f.rails() {
            let o = r.over();
            let end = r.curve().point(if k == 0 { o.min() } else { o.max() });
            assert!(near(end, w) || near(end, foot), "{end:?} {s:?}");
        }
    }
    // s4d2: each section is the piece's own, through the centre: the left piece's in the
    // plane x = XK - a, the fallen piece's square to its own run d = (cos theta, 0, -sin
    // theta) (the front edge kinks at the fold, so the two are apart by r sin theta at the
    // top; read at one station, the fallen piece's net ran on past the kink and folded)
    let centre = Point3::new(XK - a, R, H - R);
    let d = Vec3::new(fmath::cos(theta), 0.0, -fmath::sin(theta));
    for f in [&got[0], &got[1]] {
        let (_, _, _, s) = valley(f);
        let rib = f
            .ends()
            .iter()
            .find_map(|e| match e {
                FaceEnd::Valley { rib, .. } => Some(rib),
                _ => None,
            })
            .unwrap();
        let o = rib.over();
        let mid = rib.curve().point(0.5 * (o.min() + o.max()));
        let off = if near(s[0], pb) || near(s[1], pb) {
            (mid - centre).dot(d)
        } else {
            mid.x - centre.x
        };
        assert!(off.abs() <= within, "{off} {mid:?}");
    }
}

/// The volume of `b`.
fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Row PF5338 s4d: the one-edge block's round under `Proofs::Sample` builds with the ball's
/// lune between its two pieces. The fold turns about `y` (the top's normal stays square to
/// the front wall), so each piece's section is the 90 degree corner less a quarter disc,
/// area `A = r^2 (1 - pi / 4)`. With the ball's centre `C = (XK - a, r, H - r)`, `a = r
/// tan(theta / 2)`, the removal is, in turn along the edge:
/// - the left piece, from `x = 0` to the section plane `x = C.x`: `A (XK - a)`;
/// - the lune's wedge, the sections' planes `theta` apart about the line through `C`
///   along `y`: in polar `(rho, phi)` about it, the corner `s` in `[-r, 0]` (along `y` from
///   `C`) and `rho` from the ball, `sqrt(r^2 - s^2)`, to the top, `r / cos phi` from 0 to
///   `theta / 2` and `r / cos(theta - phi)` on to `theta`: `integral (r rho_top^2 / 2 - r^3
///   / 3) d phi = r^3 (tan(theta / 2) - theta / 3)`;
/// - the fallen piece, from the section plane square to `d = (cos theta, 0, -sin theta)`
///   through `C` to the end face `x = L`: along `d` the section's point `q` out from the
///   line along the top's normal runs `(L - C.x - q sin theta) / cos theta`, so `A (L - C.x)
///   / cos theta - tan theta * r^3 / 6` (the section's first moment in `q` is `r^3 / 6`).
///
/// Its new faces: the two pieces, the lune on the ball's sphere (centre `C`, radius `r`) and
/// the sliver on the plane `y = r` between the arc from foot to foot and the top's two lines
/// to the fold (it stands `r (sec(theta / 2) - 1) = 3.0e-5` off the ball, over the
/// resolution: ruling a2). Full clean. The volume is read to `1e-9` relative; the sampled
/// nets stand within the trace's tolerance (`5e-6`, half the resolution) of the true round,
/// over its area (`pi r L / 2`, under `2 r L`), so the removal is the closed form's within
/// `2 r L 5e-6` (2.4e-3; the lune's wedge alone is 0.238).
#[test]
fn the_folded_top_s_round_builds_its_lune_between_the_pieces() {
    let theta = 0.36_f64.to_radians();
    let b = folded(0.36, true);
    let body = one(&b, 10.0, Proofs::Sample).unwrap_or_else(|e| panic!("{e} {e:?}"));
    let a = R * fmath::tan(0.5 * theta);
    let area = R * R * (1.0 - core::f64::consts::FRAC_PI_4);
    let cx_ = XK - a;
    let r3 = R * R * R;
    let want = area * cx_
        + r3 * (fmath::tan(0.5 * theta) - theta / 3.0)
        + area * (L - cx_) / fmath::cos(theta)
        - fmath::tan(theta) * r3 / 6.0;
    let removed = vol(&b) - vol(&body);
    let within = 2.0 * R * L * 5e-6;
    assert!((removed - want).abs() <= within, "{removed} for {want}");
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{found:?}");
    assert_eq!(body.faces().count(), b.faces().count() + 4);
    let centre = Point3::new(cx_, R, H - R);
    let spheres: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(*s),
            _ => None,
        })
        .collect();
    assert_eq!(spheres.len(), 1, "{spheres:?}");
    let s = spheres[0];
    assert!(
        s.frame().origin().distance(centre) <= 1e-5 && (s.radius().mm() - R).abs() <= 1e-5,
        "{s:?}"
    );
    let slivers = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let fr = p.frame();
                fr.z().as_vec().cross(Vec3::new(0.0, 1.0, 0.0)).length() <= 1e-9
                    && (fr.origin().y - R).abs() <= 1e-5
            }
            _ => false,
        })
        .count();
    assert_eq!(slivers, 1);
}

/// Row PF5338, D64 for a whole lune (the drafted ellipse's wall knots, `t_ellipse_rim`): the
/// one-edge block folded so little that the lune's feet, `2 r sin(theta / 2)` apart, stand
/// past the trace's tolerance (`5e-6`) but within the resolution (`1e-5`): `7.5e-6` here,
/// `theta = 2 asin(7.5e-6 / 2r)`. Under `Proofs::Sample` the round builds with no lune: the
/// sliver of sphere between the pieces is below the resolution and goes (a sub-resolution
/// removal, named on the rounded edge), the two pieces sharing one section and one foot
/// halfway between the two. New faces: the two pieces only, no sphere. Full clean. The
/// removal is the closed form of the lune test above
/// ([`the_folded_top_s_round_builds_its_lune_between_the_pieces`]) within the same
/// `2 r L 5e-6` (the lune's wedge, `r^3 (tan(theta / 2) - theta / 3)`, is 1.4e-10 here).
#[test]
fn a_folded_top_s_lune_within_the_resolution_is_one_shared_foot() {
    let theta = 2.0 * fmath::asin(7.5e-6 / (2.0 * R));
    let b = folded(theta.to_degrees(), true);
    let edge = edge_near(&b, Point3::new(10.0, 0.0, H));
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(&b, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done;
    let body = done.body;
    let a = R * fmath::tan(0.5 * theta);
    let area = R * R * (1.0 - core::f64::consts::FRAC_PI_4);
    let cx_ = XK - a;
    let r3 = R * R * R;
    let want = area * cx_
        + r3 * (fmath::tan(0.5 * theta) - theta / 3.0)
        + area * (L - cx_) / fmath::cos(theta)
        - fmath::tan(theta) * r3 / 6.0;
    let removed = vol(&b) - vol(&body);
    let within = 2.0 * R * L * 5e-6;
    assert!((removed - want).abs() <= within, "{removed} for {want}");
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{found:?}");
    assert_eq!(body.faces().count(), b.faces().count() + 2);
    assert!(
        !body
            .faces()
            .any(|f| matches!(f.surface(), Surface::Sphere(_))),
        "a lune face was made"
    );
    let removal = done.report.warnings.iter().any(|w| {
        w.entity == scx_brep::Entity::Edge(edge)
            && matches!(w.kind, scx_brep::op::WarningKind::FeatureRemoved { .. })
    });
    assert!(removal, "{:?}", done.report.warnings);
}
