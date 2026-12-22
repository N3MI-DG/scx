// Written for solidcorex. Apache-2.0.
//! Rows `PF6218` (Brett's case-lab report 59771d78, `sphere_box` point
//! `edges_all_seam_corner`) and `PF5932` (points `edges_both`, `edges_all`): a square box
//! standing out of the top of a sphere, united with it, and every edge rounded in one blend:
//! the junction loop (concave), the box's four upright edges and its four top edges (convex).
//!
//! Where an upright edge meets the sphere, one convex round meets two concave ones (a Mixed
//! corner). Every edge rounded at the asked radius is the box's edges rounded first and the
//! junction then rounded along the loop they leave on the sphere: the ball rolls on the
//! sphere and on the box's flat sides (tori) and round the upright rounds' cylinders (canal
//! surfaces, the ball's centre on the cylinder of radius 2r about the upright's axis and on
//! the sphere of radius R + r). It is the closing of the sphere united with the opened box.
//!
//! Truth (docs/12 `pin-sphere-box-mixed-corner-not-rolled`): the volume as the sphere, the
//! opened box over the sphere's top and the junction round's band integrated over its
//! parametric surface (`z dx^dy`, the band's arcs between the ball's two contacts, Gauss-
//! Legendre in both directions, 24 to 64 points agreeing to 1e-12), less the sphere's top
//! under the band. The pin builds the same body in two steps (round the box's convex edges,
//! unite, round the junction) to 1e-11 of it, at every turn. The solid does not depend on the
//! box's turn about z (the sphere's seam through a face's middle at turn 0, through the
//! upright edge at the corner's turn): one truth for both.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const R: f64 = 10.0;

/// Brett's point's truth (the 6 mm box, every edge rounded 1).
const TRUTH_6: f64 = 4_302.054_064_896_564;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_on(proofs, true, f)
}

/// [`with_cx`] with geometry promotion on (the default) or, `promotes` false, disabled (row
/// `PF6194`).
fn with_cx_on<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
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

/// The case lab's box: `w` along its own x and `d` along its own y, its bottom `sink` below
/// the junction's lowest point, its top `rise` above the sphere's, turned by `turn` radians
/// about z.
struct Placed {
    w: f64,
    d: f64,
    rise: f64,
    sink: f64,
    turn: f64,
}

/// The sphere united with the box.
fn joined(b: &Placed, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(b.w, b.d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - b.sink;
        let top = R + b.rise;
        let (s, c) = fmath::sin_cos(b.turn);
        // the box's own corner (-w/2, -d/2), turned
        let at = Point3::new(
            -0.5 * b.w * c + 0.5 * b.d * s,
            -0.5 * b.w * s - 0.5 * b.d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let block = block(&f, [mm(b.w), mm(b.d), mm(top - bottom)], cx)
            .unwrap()
            .body;
        boolean(&ball, &block, BooleanOp::Union, cx).unwrap().body
    })
}

/// Every edge between two faces (all but the sphere's seam): the junction loop, the box's
/// upright edges and, with `top`, its top edges (the edges whose ends are both on the top).
fn edges(body: &Brep, b: &Placed, top: bool) -> Vec<EdgeId> {
    let z_top = R + b.rise;
    body.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let on_top = e
                .ends()
                .iter()
                .all(|&v| (body.vertex(v).unwrap().point().z - z_top).abs() < 1e-9);
            faces.len() == 2 && faces[0] != faces[1] && (top || !on_top)
        })
        .map(scx_brep::Edge::id)
        .collect()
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

/// `asks` on `body` in one blend under `proofs`: built and Full-clean; `what` names it.
fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs, what: &str) -> Brep {
    let out = with_cx(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}, {proofs:?}: {found:?}"
    );
    out
}

/// The edges rounded `fillet` in one blend under `proofs`, on the joined body or, with
/// `net`, on its NURBS twin (every face its exact NURBS image): built and Full-clean.
fn rounded_on(b: &Placed, fillet: f64, top: bool, proofs: Proofs, net: bool) -> Brep {
    let mut body = joined(b, proofs);
    if net {
        body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    }
    let asks = [BlendAsk {
        edges: edges(&body, b, top),
        size: Size::Radius(mm(fillet)),
        section: Section::Circle,
    }];
    let what = format!("w {} d {} turned {} net {net}", b.w, b.d, b.turn);
    blended(&body, &asks, proofs, &what)
}

fn rounded(b: &Placed, fillet: f64, top: bool, proofs: Proofs) -> Brep {
    rounded_on(b, fillet, top, proofs, false)
}

/// A build and the truth agree within the resolution (1e-5) over the rounds' faces, twice
/// (the build's faces and the truth's may each lie it off): `area` bounds the rounds' area.
/// The physical ceiling; [`near`] is the tighter check each form meets.
fn same_solid(v: f64, truth: f64, area: f64) {
    let within = 2.0 * 1e-5 * area;
    assert!(
        (v - truth).abs() <= within,
        "{v} vs {truth} (within {within})"
    );
}

/// The analytic build's error: its faces are the closed forms, so only the volume
/// integral's and the canal faces' traced spines are off (2.1e-7 at the 6 mm box, 1.5e-6 at
/// the 10 mm one): within 1e-9 of the volume.
const ANALYTIC: f64 = 1e-9;

/// The NURBS twin's error: the rounds are traced on the sphere's rational image (1.2e-5 at
/// the 6 mm box): within 1e-8 of the volume.
const NET: f64 = 1e-8;

fn near(v: f64, truth: f64, share: f64, what: &str) {
    let within = share * truth;
    assert!(
        (v - truth).abs() <= within,
        "{what}: {v} vs {truth} (within {within})"
    );
}

/// Brett's point: the 6 mm box, rise 3, sink 1, every edge rounded 1. At turn 0 the seam
/// crosses a face's middle; at 45 degrees it runs through an upright edge, where the pin
/// leaves the corner a sharp notch (4302.304999884272) and scx refused (`blend_end_faces`).
/// The rounds' area: the junction's 28.0, the uprights' 12.9, the top's 25.1 and 6.3, under 80.
#[test]
fn every_edge_of_a_box_on_a_sphere_rounds_to_the_rolling_ball() {
    for turn in [0.0, std::f64::consts::FRAC_PI_4] {
        let b = Placed {
            w: 6.0,
            d: 6.0,
            rise: 3.0,
            sink: 1.0,
            turn,
        };
        for (net, share, proofs) in [
            (false, ANALYTIC, Proofs::Prove),
            (false, ANALYTIC, Proofs::Sample),
            (true, NET, Proofs::Sample),
        ] {
            {
                let out = rounded_on(&b, 1.0, true, proofs, net);
                let v = vol(&out);
                same_solid(v, TRUTH_6, 80.0);
                near(
                    v,
                    TRUTH_6,
                    share,
                    &format!("turned {turn} net {net} {proofs:?}"),
                );
            }
        }
    }
}

/// The 10 mm box, rise 5, sink 2, its junction and upright edges rounded 3 (point
/// `edges_both`; the pin 4742.171148, its corner patches too full), and with its top edges
/// too (`edges_all`; the pin 4682.994150). The rounds' area is under 300 (each three times
/// the 6 mm box's scaled by 3 squared, at most).
#[test]
fn a_box_on_a_sphere_with_its_junction_and_upright_edges_rounded_3() {
    let b = Placed {
        w: 10.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: 0.0,
    };
    for (top, truth) in [(false, 4_734.264_041_870_8), (true, 4_675.087_043_517_72)] {
        let v = vol(&rounded(&b, 3.0, top, Proofs::Sample));
        same_solid(v, truth, 300.0);
        near(v, truth, ANALYTIC, &format!("top {top}"));
    }
}

/// Every point of the rounds about the box's corners (the 6 mm box turned 45 degrees, the
/// sphere's seam through one upright edge, where the pin leaves a notch) has
/// its ball: `p + n` (the radius 1 along the face's normal, out of the material) lies at
/// `R + 1` from the sphere's centre and either at 2 from the upright round's axis (the ball
/// rolling round the upright round) or at 1 off a side's plane (rolling on the side). Read
/// at the faces' edges and between them, in each face's own parameters; both forms.
#[test]
fn the_seam_corner_s_junction_rolls_at_its_radius() {
    use scx_brep::EdgeShape;
    use scx_nurbs::Approach;
    use scx_surface::Surface;
    let b = Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: std::f64::consts::FRAC_PI_4,
    };
    let hd = fmath::hypot(b.w, b.w) / 2.0;
    // the four corners, each along (cos a, sin a), its sides' normals 45 degrees either way
    let corners: Vec<(f64, f64)> = (0..4)
        .map(|k| fmath::sin_cos(f64::from(k) * std::f64::consts::FRAC_PI_2))
        .map(|(sn, cs)| (cs, sn))
        .collect();
    let k = std::f64::consts::FRAC_1_SQRT_2;
    let side = |c: Point3, (ux, uy): (f64, f64)| -> f64 {
        [
            (ux * k - uy * k, ux * k + uy * k),
            (ux * k + uy * k, uy * k - ux * k),
        ]
        .iter()
        .map(|&(nx, ny)| ((nx * c.x + ny * c.y - b.w / 2.0) - 1.0).abs())
        .fold(f64::INFINITY, f64::min)
    };
    for net in [false, true] {
        let out = rounded_on(&b, 1.0, true, Proofs::Sample, net);
        let mut read = 0;
        for f in out.faces() {
            let s = f.surface();
            if matches!(
                s,
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
            ) {
                continue;
            }
            let pts: Vec<Point3> = f
                .uses()
                .flat_map(|u| match u.edge().shape() {
                    EdgeShape::Curve { curve, interval } => (0..=6)
                        .map(|i| curve.point(interval.evaluate(f64::from(i) / 6.0)))
                        .collect::<Vec<_>>(),
                    EdgeShape::Collapsed => Vec::new(),
                })
                .collect();
            // the junction's rounds within reach of the corner, below the top's rounds
            let Some(&u) = corners.iter().find(|&&(ux, uy)| {
                pts.iter()
                    .all(|p| fmath::hypot(p.x - hd * ux, p.y - hd * uy) < 3.0 && p.z < R + 1.0)
            }) else {
                continue;
            };
            let axis = (
                (hd - std::f64::consts::SQRT_2) * u.0,
                (hd - std::f64::consts::SQRT_2) * u.1,
            );
            let foot = |p: Point3| {
                s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .into_foot()
                    .at
            };
            let uvs: Vec<_> = pts.iter().map(|&p| foot(p)).collect();
            let n = uvs.len();
            let inner = (0..n).map(|i| {
                let (a, c) = (uvs[i], uvs[(i + n / 2) % n]);
                scx_num::vector2d::Point2::new((a.x + c.x) / 2.0, (a.y + c.y) / 2.0)
            });
            for uv in uvs.clone().into_iter().chain(inner) {
                let p = s.point(uv);
                let nv = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let c = [p + nv, p - nv]
                    .into_iter()
                    .min_by(|x, y| {
                        let d = |q: &Point3| (q.to_vec().length() - (R + 1.0)).abs();
                        d(x).total_cmp(&d(y))
                    })
                    .unwrap();
                let on_sphere = (c.to_vec().length() - (R + 1.0)).abs();
                let round = (fmath::hypot(c.x - axis.0, c.y - axis.1) - 2.0).abs();
                assert!(
                    on_sphere < 1e-7 && round.min(side(c, u)) < 1e-7,
                    "net {net}: the ball at {p:?} off by {on_sphere:e} (sphere), \
                     {round:e} (upright round), {:e} (side)",
                    side(c, u)
                );
                read += 1;
            }
        }
        assert!(read > 40, "net {net}: {read} points read");
    }
}

/// The junction asked in two radii (1 on the sides facing +x, 0.8 on the others) with the
/// upright edges 1: the corners between the two radii have no one ball to roll, so the rolled
/// passes are not taken there; the blend answers the same whichever ask comes first.
#[test]
fn a_junction_of_two_radii_answers_alike_in_either_order() {
    let b = Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: 0.0,
    };
    let body = joined(&b, Proofs::Sample);
    let all = edges(&body, &b, false);
    let junction = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        edge.ends()
            .iter()
            .any(|&v| body.vertex(v).unwrap().point().z < R)
            && edge
                .ends()
                .iter()
                .all(|&v| body.vertex(v).unwrap().point().z < R)
    };
    let (low, upright): (Vec<EdgeId>, Vec<EdgeId>) = all.into_iter().partition(|&e| junction(e));
    let mid_x = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        edge.ends()
            .iter()
            .map(|&v| body.vertex(v).unwrap().point().x)
            .sum::<f64>()
    };
    let (one, other): (Vec<EdgeId>, Vec<EdgeId>) = low.into_iter().partition(|&e| mid_x(e) > 0.0);
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let answer = |asks: &[BlendAsk]| {
        with_cx(Proofs::Sample, |cx| {
            blend_with(&body, asks, &BlendOptions::default(), cx)
                .map(|o| vol(&o.done.body))
                .map_err(|e| e.to_string())
        })
    };
    let a = answer(&[
        ask(one.clone(), 1.0),
        ask(other.clone(), 0.8),
        ask(upright.clone(), 1.0),
    ]);
    let z = answer(&[ask(upright, 1.0), ask(other, 0.8), ask(one, 1.0)]);
    match (&a, &z) {
        (Ok(x), Ok(y)) => assert!((x - y).abs() < 1e-9 * x, "{x} vs {y}"),
        (Err(x), Err(y)) => assert_eq!(x, y),
        _ => panic!("{a:?} vs {z:?}"),
    }
}

/// A hair off the seam corner's turn (row `PF6274`, Brett's design a hair off 45 degrees) the
/// seam crosses a side's junction edge inside the upright round's setback, leaving a short
/// link there (6e-3 mm) that the round swallows whole. The seam's vertex is no feature of the
/// solid: the pair edge is read on through it to the next corner, so the rolled passes are
/// taken and the solid is the seam corner's own (the truth does not depend on the turn),
/// either side of the turn, under both proofs: the same faces as at the turn (27), and one edge
/// and one vertex more (58, 32 against 57, 31: at the turn the seam's foot is a vertex the
/// rounds have anyway; off it, a vertex of its own parting one rail). The pin refuses it
/// (`TooLarge`, bug:pin-sphere-box-mixed-corner-not-rolled). The NURBS twin is not yet built
/// there (the second pass's rib on the rational sphere, `RibNeedsGeneral`).
#[test]
fn a_short_seam_link_inside_the_setback_rolls_as_at_the_turn() {
    let placed = |turn: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn,
    };
    let at_turn = rounded(
        &placed(std::f64::consts::FRAC_PI_4),
        1.0,
        true,
        Proofs::Sample,
    );
    let count = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    assert_eq!(count(&at_turn), (27, 57, 31));
    for off in [-1e-3, 1e-3] {
        let b = placed(std::f64::consts::FRAC_PI_4 + off);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let out = rounded(&b, 1.0, true, proofs);
            let v = vol(&out);
            let what = format!("off {off} {proofs:?}");
            same_solid(v, TRUTH_6, 80.0);
            near(v, TRUTH_6, ANALYTIC, &what);
            // the turn's faces, and one edge and one vertex more: the seam's foot parts a rail
            assert_eq!(count(&out), (27, 58, 32), "{what}");
        }
    }
}

/// [`a_short_seam_link_inside_the_setback_rolls_as_at_the_turn`] with each edge its own ask
/// (row `PF6274`, t2 1221zzRX), picked in the body's order and reversed, a hair either side of
/// the turn, under both proofs. Where the run's surviving piece is another edge's ask than the
/// pair edge the bridge arc is named by, each made face still names an edge of its own ask and
/// a plan chain holding that edge (the first pass's swallowed short link once named the arc's
/// faces by the piece's ask). The faces, edges and vertices are the turn's own (27, 57, 31)
/// with one edge and one vertex more, the seam's foot parting a rail (27, 58, 32); the volume
/// the truth's; the swallowed link is rounded with its run, so no pick is said not honoured.
/// The same for `PF6331`'s oblong box at 45 degrees, rounded 3 (its seam inside the setback;
/// [`an_oblong_box_s_seam_inside_the_setback_rolls_to_the_truth`], 27, 58, 32).
#[test]
fn per_edge_asks_with_a_seam_link_in_the_setback_name_their_own_edges() {
    use scx_brep::op::WarningKind;
    let quarter = std::f64::consts::FRAC_PI_4;
    let square = |off: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: quarter + off,
    };
    let oblong = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: quarter,
    };
    let cases = [
        (square(-1e-3), 1.0, TRUTH_6),
        (square(1e-3), 1.0, TRUTH_6),
        (oblong, 3.0, 4_875.831_431_947_879),
    ];
    for (b, radius, truth) in &cases {
        let off = format!("w {} d {} turn {}", b.w, b.d, b.turn);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = joined(b, proofs);
            let picked = edges(&body, b, true);
            for reversed in [false, true] {
                let mut picked = picked.clone();
                if reversed {
                    picked.reverse();
                }
                let asks: Vec<BlendAsk> = picked
                    .iter()
                    .map(|&e| BlendAsk {
                        edges: vec![e],
                        size: Size::Radius(mm(*radius)),
                        section: Section::Circle,
                    })
                    .collect();
                let what = format!("{off} {proofs:?} reversed {reversed}");
                let got = with_cx(proofs, |cx| {
                    blend_with(&body, &asks, &BlendOptions::default(), cx)
                        .unwrap_or_else(|e| panic!("{what}: {e}"))
                });
                let out = &got.done.body;
                let found = with_cx(proofs, |cx| scx_check::check(out, cx, Scope::Full).unwrap());
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{what}: {found:?}"
                );
                near(vol(out), *truth, ANALYTIC, &what);
                assert_eq!(
                    (
                        out.faces().count(),
                        out.edges().count(),
                        out.vertices().count()
                    ),
                    (27, 58, 32),
                    "{what}"
                );
                let plan = scx_blend::plan(
                    &body,
                    &asks,
                    body.resolution().approx(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert!(!got.made.is_empty(), "{what}");
                for m in &got.made {
                    assert_eq!(
                        asks[m.ask()].edges,
                        vec![m.edge()],
                        "{what}: face {:?} names edge {:?} under ask {}",
                        m.face(),
                        m.edge(),
                        m.ask()
                    );
                    let chain = plan
                        .chains()
                        .get(m.chain())
                        .unwrap_or_else(|| panic!("{what}: face {:?} no chain", m.face()));
                    assert!(
                        chain.chain().links().iter().any(|l| l.edge() == m.edge()),
                        "{what}: face {:?} chain {} lacks edge {:?}",
                        m.face(),
                        m.chain(),
                        m.edge()
                    );
                }
                let unhonoured: Vec<_> = got
                    .done
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
                    .collect();
                assert!(unhonoured.is_empty(), "{what}: {unhonoured:?}");
            }
        }
    }
}

/// Row `PF6331` (Brett's case-lab report a5f7a74a, `sphere_box` point
/// `edges_all_seam_in_setback_wd`): a 13 x 10 box, rise 5, sink 2, turned 45 degrees, every
/// edge rounded 3. The box is not square, so at 45 degrees the seam misses the corner: it
/// crosses the -d side's junction edge 1.5 from the corner, inside the upright round's setback
/// (3), leaving a short link there. The corner rolls as `PF6274`'s does a hair off the turn.
/// Truth 4875.831431947879: the closing of the sphere and the opened box (the 10 mm box's
/// derivation with the sides' half-widths 6.5 and 5, Gauss-Legendre 24, 48 and 64 points
/// agreeing to 1e-12). Before `PF6274` scx refused (`blend_corner_solve`); the pin refuses
/// (`BlendFailed`, bug:pin-sphere-box-mixed-corner-not-rolled). 27 faces, 58 edges and 32
/// vertices: the 26 smooth faces with the sphere's face parted by the seam's own vertex on the
/// rail, as off the turn at the 6 mm box.
#[test]
fn an_oblong_box_s_seam_inside_the_setback_rolls_to_the_truth() {
    const TRUTH: f64 = 4_875.831_431_947_879;
    let b = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: std::f64::consts::FRAC_PI_4,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let out = rounded(&b, 3.0, true, proofs);
        let v = vol(&out);
        let what = format!("{proofs:?}");
        same_solid(v, TRUTH, 300.0);
        near(v, TRUTH, ANALYTIC, &what);
        assert_eq!(
            (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ),
            (27, 58, 32),
            "{what}"
        );
    }
}

/// Row `PF6099`: Brett's point's NURBS twin with geometry promotion disabled (row `PF6194`): no
/// edge is read as a line nor side as a plane, and the convex rounds still go first, their room
/// read from the sides' points and normals. Before, the one pass was kept: 0.0999 over the
/// truth at turn 0 and Full-clean, refused at 45 degrees.
#[test]
fn the_twin_with_promotion_disabled_rounds_to_the_rolling_ball() {
    for turn in [0.0, std::f64::consts::FRAC_PI_4] {
        let b = Placed {
            w: 6.0,
            d: 6.0,
            rise: 3.0,
            sink: 1.0,
            turn,
        };
        let body = scx_bodyq::nurbs_twin(&joined(&b, Proofs::Sample), &[])
            .unwrap()
            .body;
        let edges = edges(&body, &b, true);
        let out = clean_unpromoted(&body, edges, 1.0, &format!("turned {turn}"));
        near(
            vol(&out),
            TRUTH_6,
            NET,
            &format!("turned {turn}, promotion disabled"),
        );
    }
}

/// `edges` of `body` rounded `r` in one blend under Sample with geometry promotion disabled:
/// built and Full-clean.
fn clean_unpromoted(body: &Brep, edges: Vec<EdgeId>, r: f64, what: &str) -> Brep {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let (out, found) = with_cx_on(Proofs::Sample, false, |cx| {
        let out = blend_with(body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let found = scx_check::check(&out, cx, Scope::Full).unwrap();
        (out, found)
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {found:?}"
    );
    out
}

/// The sphere of radius 50 united with a post 50 wide and deep to z 75, cut by a cylinder along z
/// about (`x`, 0) of radius `r`: `op` of the post and the cylinder.
fn post(x: f64, r: f64, op: BooleanOp) -> Brep {
    with_cx(Proofs::Sample, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let ball = sphere(&Frame::WORLD, mm(50.0), cx).unwrap().body;
        let sides = [mm(50.0), mm(50.0), mm(75.0)];
        let square = block(&at(-25.0, -25.0, 0.0), sides, cx).unwrap().body;
        let round = cylinder(&at(x, 0.0, -10.0), mm(r), mm(100.0), cx)
            .unwrap()
            .body;
        let post = boolean(&square, &round, op, cx).unwrap().body;
        boolean(&ball, &post, BooleanOp::Union, cx).unwrap().body
    })
}

/// Rows `PF6099`, `PF6528`: a side need not be flat. The junction and the upright edges of a
/// post with cylindrical sides rounded 5: the upright rounds first, the junction's ball then
/// rolled round them, on the analytic body and its NURBS twin with promotion disabled. One side
/// bitten in, one bowed out, or the four corners cut by one cylinder coaxial with the sphere,
/// so eight upright edges, the four round sides on one surface (before, that analytic body kept
/// the one pass, 31.29 over the truth). Truth: the post's outline opened by the 5 mm disc
/// (lines, the cylinder's arcs, corner arcs tangent to both), the volume under the post over
/// it by Green's theorem and the junction round's band integrated between the ball's two
/// contacts along the outline, Gauss-Legendre at 20 and 32 points agreeing to 1e-12; the same
/// integral gives the square post's own truth.
#[test]
fn a_post_with_curved_sides_rounds_to_the_rolling_ball() {
    for (what, x, r, op, truth) in [
        (
            "bitten",
            50.0,
            40.0,
            BooleanOp::Subtract,
            577_186.013_613_595,
        ),
        (
            "bowed",
            -20.0,
            40.0,
            BooleanOp::Intersect,
            584_252.368_959_491,
        ),
        ("coaxial", 0.0, 30.0, BooleanOp::Intersect, 592_887.619_376),
    ] {
        rounds_to(&post(x, r, op), 5.0, truth, what);
    }
}

/// `analytic` and its NURBS twin, promotion disabled, with every edge but the top's (at z 75)
/// rounded `fillet`: each within [`ANALYTIC`] of `truth`.
fn rounds_to(analytic: &Brep, fillet: f64, truth: f64, what: &str) {
    let net = scx_bodyq::nurbs_twin(analytic, &[]).unwrap().body;
    for (body, name) in [(analytic, "analytic"), (&net, "net")] {
        let what = format!("{what}, {name}");
        let on_top = |v| (body.vertex(v).unwrap().point().z - 75.0).abs() < 1e-9;
        let edges = body
            .edges()
            .filter(|e| {
                let f: Vec<_> = e.fins().map(|f| f.face).collect();
                f.len() == 2 && f[0] != f[1] && !e.ends().into_iter().all(on_top)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let out = clean_unpromoted(body, edges, fillet, &what);
        near(vol(&out), truth, ANALYTIC, &what);
    }
}

/// Row `PF6494`: a bar 7.2 wide and 40 long whose ends are arcs of radius 6 through its corners,
/// standing on the sphere of radius 50, its junction and upright edges rounded 2. Along a flat
/// side the ball of an upright round leaves the end's arc 1.13 from the corner, but touches the
/// arc's cylinder again 8.5 on, where that cylinder lies inside the bar: at no one place is it
/// clear of both ends' cylinders, though each round leaves some 37 of the side. The upright
/// rounds go first there as on any post. Truth: as
/// [`a_post_with_curved_sides_rounds_to_the_rolling_ball`]'s, agreeing to 1e-15 at 20, 32 and 48
/// points; the same integral gives the 10 mm square box's own truth.
#[test]
fn a_bar_with_arc_ends_rounds_to_the_rolling_ball() {
    let bar = with_cx(Proofs::Sample, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mut bar = block(&at(-15.2, -3.6, 0.0), [30.4, 7.2, 75.0].map(mm), cx)
            .unwrap()
            .body;
        for x in [-15.2, 15.2] {
            let round = cylinder(&at(x, 0.0, -10.0), mm(6.0), mm(100.0), cx)
                .unwrap()
                .body;
            let slab = block(&at(x - 10.0, -3.6, 0.0), [20.0, 7.2, 75.0].map(mm), cx)
                .unwrap()
                .body;
            let end = boolean(&slab, &round, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            bar = boolean(&bar, &end, BooleanOp::Union, cx).unwrap().body;
        }
        let ball = sphere(&Frame::WORLD, mm(50.0), cx).unwrap().body;
        boolean(&ball, &bar, BooleanOp::Union, cx).unwrap().body
    });
    rounds_to(&bar, 2.0, 531_584.805_774_23, "arc-ended bar");
}

#[test]
fn zz_wide_balls_in_arc_ends() {
    let bar = with_cx(Proofs::Sample, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mut bar = block(&at(-15.2, -3.6, 0.0), [30.4, 7.2, 75.0].map(mm), cx)
            .unwrap()
            .body;
        for x in [-15.2, 15.2] {
            let round = cylinder(&at(x, 0.0, -10.0), mm(6.0), mm(100.0), cx)
                .unwrap()
                .body;
            let slab = block(&at(x - 10.0, -3.6, 0.0), [20.0, 7.2, 75.0].map(mm), cx)
                .unwrap()
                .body;
            let end = boolean(&slab, &round, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            bar = boolean(&bar, &end, BooleanOp::Union, cx).unwrap().body;
        }
        let ball = sphere(&Frame::WORLD, mm(50.0), cx).unwrap().body;
        boolean(&ball, &bar, BooleanOp::Union, cx).unwrap().body
    });
    let net = scx_bodyq::nurbs_twin(&bar, &[]).unwrap().body;
    for fillet in [2.0, 3.0, 5.0, 5.9, 6.0, 6.1, 6.5, 8.0] {
        for (body, name) in [(&bar, "analytic"), (&net, "net")] {
            for both in [false, true] {
                let on_top = |v| (body.vertex(v).unwrap().point().z - 75.0).abs() < 1e-9;
                let edges: Vec<_> = body
                    .edges()
                    .filter(|e| {
                        let f: Vec<_> = e.fins().map(|f| f.face).collect();
                        let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
                        let upright = (ends[0] - ends[1])
                            .cross(scx_num::vector3d::Vec3::Z)
                            .length()
                            < 1e-9;
                        f.len() == 2
                            && f[0] != f[1]
                            && !e.ends().into_iter().all(on_top)
                            && (both || upright)
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                let n = edges.len();
                let asks = [BlendAsk {
                    edges,
                    size: Size::Radius(mm(fillet)),
                    section: Section::Circle,
                }];
                let said = with_cx_on(Proofs::Sample, false, |cx| {
                    match blend_with(body, &asks, &BlendOptions::default(), cx) {
                        Ok(b) => {
                            let out = b.done.body;
                            let found = scx_check::check(&out, cx, Scope::Full).unwrap();
                            format!(
                                "built {} faces {} findings {:?} undecided {}",
                                vol(&out),
                                out.faces().count(),
                                found.list,
                                found.undecided.len()
                            )
                        }
                        Err(e) => format!("ERR {e} | {e:?}").chars().take(500).collect(),
                    }
                });
                eprintln!("ZW r {fillet} {name} both {both} n {n}: {said}");
            }
        }
    }
    panic!("probe");
}
