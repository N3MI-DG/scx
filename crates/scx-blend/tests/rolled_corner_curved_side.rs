// Written for solidcorex. Apache-2.0.
//! A convex round ending on a chain of concave ones where one of its sides is curved (row
//! `PF6609`, t2 1222bF): a post standing out of a sphere, its outline a disc of radius 4 about
//! an axis off the sphere's centre, cut by a flat. The two upright edges where the round
//! side meets the flat are rounded with the junction in one blend; each corner's ball rolls on
//! a plane and on a cylinder (or its net), the pair edge on the cylinder a space curve.
//!
//! Truth: the uprights rounded first and the junction rolled round them. The outline is then
//! arcs and a line, the junction's round the canal of the ball `R + r` from the sphere's centre
//! over the outline moved out by `r`; the volume is the flux of `z` through the flat top, the
//! sphere outside the contact trace (both line integrals) and the canal (a Gauss-Legendre
//! double integral; 24 and 40 points agree to 1e-15 of it). The same integral gives the boxes of
//! `sphere_box_every_edge` their truths.
#![allow(
    clippy::indexing_slicing,
    clippy::string_slice,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The sphere's radius, about the origin.
const R: f64 = 10.0;
/// The post's round side: its axis and radius.
const AXIS: (f64, f64) = (0.3, 0.2);
const RHO: f64 = 4.0;
/// The post's flat side, facing -y.
const FLAT: f64 = -2.0;
const TOP: f64 = 13.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion on or disabled.
fn with_cx<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promotes),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere united with the post.
fn joined(proofs: Proofs) -> Brep {
    with_cx(proofs, true, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let low = 7.0;
        let at = Frame::new(Point3::new(AXIS.0, AXIS.1, low), Vec3::Z, Vec3::Y).unwrap();
        let round = cylinder(&at, mm(RHO), mm(TOP - low), cx).unwrap().body;
        let at = Frame::new(Point3::new(-8.0, FLAT, low - 1.0), Vec3::Z, Vec3::X).unwrap();
        let keep = block(&at, [mm(16.0), mm(8.0), mm(TOP - low + 2.0)], cx)
            .unwrap()
            .body;
        let post = boolean(&round, &keep, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        boolean(&ball, &post, BooleanOp::Union, cx).unwrap().body
    })
}

/// The junction's edges and the two uprights between the flat and the round side.
fn edges(body: &Brep) -> (Vec<EdgeId>, Vec<EdgeId>) {
    let (mut low, mut upright) = (Vec::new(), Vec::new());
    for e in body.edges() {
        let fs: Vec<_> = e.fins().map(|f| f.face).collect();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if fs.len() != 2 || fs[0] == fs[1] {
            continue;
        }
        let on = |f: &dyn Fn(Point3) -> f64| {
            [0.0, 0.3, 0.8, 1.0]
                .iter()
                .all(|&t| f(curve.point(interval.evaluate(t))).abs() < 1e-6)
        };
        if on(&|p| p.to_vec().length() - R) {
            low.push(e.id());
        } else if on(&|p| p.y - FLAT) && !on(&|p| p.z - TOP) {
            upright.push(e.id());
        }
    }
    (low, upright)
}

/// Half the flat side's width left between the two uprights rounded `q`: the rounds' axes are
/// `q` in from the flat and `RHO - q` from the post's axis.
fn half_flat(q: f64) -> f64 {
    let h = FLAT + q - AXIS.1;
    ((RHO - q) * (RHO - q) - h * h).sqrt()
}

/// The distance to the post, its uprights rounded `q`, from a point outside it.
fn off_post(p: Point3, q: f64) -> f64 {
    let (x, y) = (p.x - AXIS.0, p.y - AXIS.1);
    let (w, h) = (half_flat(q), FLAT + q - AXIS.1);
    if y < h && x.abs() < w {
        return FLAT - p.y;
    }
    // past the line from the post's axis through the round's
    if y * w < h * x.abs() {
        return fmath::hypot(x.abs() - w, y - h) - q;
    }
    fmath::hypot(x, y) - RHO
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

/// Each round of the junction has the asked ball at every point read, `R + r` from the
/// sphere's centre and `r` off the post with its uprights rounded; how many points were read.
fn balls(out: &Brep, q: f64, r: f64, what: &str) -> usize {
    let mut read = 0;
    for f in out.faces() {
        let s = f.surface();
        let foot = |p: Point3| {
            s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot()
                .at
        };
        let pts: Vec<Point3> = f
            .uses()
            .filter_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
                EdgeShape::Collapsed => None,
            })
            .flat_map(|(c, i)| (0..=6).map(move |k| c.point(i.evaluate(f64::from(k) / 6.0))))
            .collect();
        // the junction's rounds: off the sphere and off the post, and near the junction
        let near = |p: &Point3| p.to_vec().length() < R + 1.5 * r;
        let on = |f: &dyn Fn(&Point3) -> f64| pts.iter().all(|p| f(p).abs() < 1e-4);
        if matches!(s, Surface::Plane(_))
            || !pts.iter().all(near)
            || on(&|p| p.to_vec().length() - R)
            || on(&|p| off_post(*p, q))
        {
            continue;
        }
        let uvs: Vec<_> = pts.iter().map(|&p| foot(p)).collect();
        for uv in uvs {
            let p = s.point(uv);
            let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec() * r;
            let off = |c: Point3| (c.to_vec().length() - (R + r)).abs();
            let c = if off(p + n) < off(p - n) {
                p + n
            } else {
                p - n
            };
            let (floor, post) = (off(c), (off_post(c, q) - r).abs());
            assert!(
                floor < 1e-6 && post < 1e-6,
                "{what}: at {p:?} the ball is {floor:e} off the sphere, {post:e} off the post"
            );
            read += 1;
        }
    }
    read
}

/// The uprights rounded 1 and 1.5, the junction 1, on the analytic post and on its NURBS image
/// with geometry promotion disabled: the truth's volume, every junction round the asked ball's,
/// and the junction's rail on the flat side one piece as long as the uprights leave it.
#[test]
fn a_corner_between_a_flat_and_a_round_side_is_the_rolled_ball() {
    let r = 1.0;
    for (q, truth) in [(1.0, 4_332.241_414_070_086), (1.5, 4_331.381_739_803_421)] {
        for (net, proofs) in [
            (false, Proofs::Prove),
            (false, Proofs::Sample),
            (true, Proofs::Sample),
        ] {
            let what = format!("uprights {q} net {net} {proofs:?}");
            let mut body = joined(proofs);
            let mut picked = edges(&body);
            if net {
                body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
                picked = edges(&body);
            }
            assert_eq!(picked.1.len(), 2, "{what}");
            let ask = |edges, r| BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let asks = [ask(picked.0, r), ask(picked.1, q)];
            let out = with_cx(proofs, !net, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .done
                    .body
            });
            let found = with_cx(proofs, !net, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{what}: {found:?}"
            );
            let v = vol(&out);
            assert!((v - truth).abs() < 1e-8 * truth, "{what}: {v} vs {truth}");
            assert!(balls(&out, q, r, &what) > 40, "{what}");
            // the rail on the flat, from one upright round's contact to the other's
            let half = half_flat(q);
            let ends = [AXIS.0 - half, AXIS.0 + half].map(|x| {
                let y = FLAT - r;
                Point3::new(x, FLAT, ((R + r) * (R + r) - x * x - y * y).sqrt())
            });
            let rail = out.edges().filter(|e| {
                let at = e.ends().map(|v| out.vertex(v).unwrap().point());
                [[0, 1], [1, 0]]
                    .iter()
                    .any(|o| (0..2).all(|i| (at[o[i]] - ends[i]).length() < 1e-5))
            });
            assert_eq!(rail.count(), 1, "{what}: the rail on the flat side");
        }
    }
}
