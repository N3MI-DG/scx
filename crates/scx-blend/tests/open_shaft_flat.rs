// Written for solidcorex. Apache-2.0.
//! The pin's `open_shaft_flat_end_refusals_name_the_interior_peak_that_fits` (SolidCraft #21938,
//! pin #2864): a shaft of radius 5 with a flat cut by the plane x = 3 + z tan 8 degrees. The
//! flat's side edge, where the plane meets the cylinder, runs up from the bottom cap and back
//! down to it. In the pin's body the cylinder's seam at x = 5 splits it in two at its top; the
//! pin's session runs a round of one piece on across the seam's vertex into the other
//! (`runs_on_across_seams`): a seam is the surface's parameterisation, not a feature.
//!
//! scx's Boolean takes that seam off the smooth side edge (row `PF5460`, docs/12
//! `seam-splits-a-smooth-cut-curve`): onto the ruling at 180 degrees, the bottom rim's arc
//! split there, so the side edge is one edge. The body is the pin's with its cylinder turned
//! 180 degrees before the cut. The rounds and fits below are the same wherever the shaft's
//! seam was made (0, 90 or 180 degrees): the fit's search past the End's side edge (the
//! bottom rim) follows it across the seam's vertex (row `PF5460`).
//!
//! The pin builds a round of 3, the named fit 3.9704 and the chamfer fit 0.9774, all valid,
//! with 6 faces, 11 edges and 7 vertices; the volumes below are the pin's (pin 303f928276).
//! The chamfer's are not (row `PF2971`, docs/12 `chamfer-wedge-at-link-middle`): the pin reads
//! its wedge at each piece's middle, where the faces' normals part by 27.7 degrees, which only
//! the seam's vertex at the peak puts there. With the cylinder's seam turned off the edge
//! (90 or 180 degrees about z, the same solid) the edge is one piece read at its middle, and
//! the pin (3c52d2d4a3) then names 0.209 at 90 and 0.278 or 0 at 180, and refuses the round
//! of 3.9 at both (fit 3.980). scx reads the edge at its middle, the peak, where the normals
//! part by 8 degrees, so its chamfer is the seam-free one: the fit is the round's times tan 4
//! degrees, 0.27764, wherever the seam was made.
//! scx builds them with 5 faces, 9 edges and 6 vertices (row `PF2703`, beyond the pin, docs/12
//! `seam-split-blend-face`): one blend face. Larger sizes are refused by both. The pin names
//! its fit (`TooLarge`) there; scx names the End's fit for the round of 5.05 (rows `PF1682`,
//! `PF1691`) and refuses the round of 4 by another name (coord test-gaps line). Its chamfers,
//! held from the edge (Brett's D70), are refused past the flat's least radius of curvature,
//! where the flat's rail folds (t2 1221zzOP, below).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    within(Settings::new(), f)
}

fn within<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The work a built size may spend (rows `SD46`, `SD310`): past the flat's bottom end the run
/// on past the net's open end creeps toward a limit point of the rails' system, where the
/// step's box test shrinks the step without end. The leg stops at the first span whose feet
/// each move less than the tolerance there, as it does where a rail has left its face (row
/// `PF1087`), or sooner, once the step there taken for every span the cap still allows falls
/// short of the leg's limit (SD46 slice 2); with the first stop alone the fits spent about
/// 48,000 and 60,000 units, and marched to the 65,536-span cap at both ends about 550,000. The
/// blend traced on as one face across the seam's vertex (row PF2703) costs more than its two
/// pieces (SD310): the round fit built in 51,768 units (47,374 as two faces) and the chamfer
/// fit in 35,170 (30,289), each within 500. On the side edge whole, the seam at 180 degrees
/// (row `PF5460`), the round fit builds in 56,500 to 57,000 units; the budget is that and
/// about 5%.
const FIT_BUDGET: u64 = 59_500;
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn sound(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
}
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's shaft: a cylinder of radius 5, 30 long up z, its seam at x = 5, less the box
/// [3, 20] x [-20, 40] x [-20, 80] turned 8 degrees about the y axis through (3, 0, 0).
fn shaft() -> Brep {
    shaft_seam(0.0)
}

/// [`shaft`] with the cylinder's seam made `deg` degrees about z from +x (the same solid).
fn shaft_seam(deg: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(
        vec![Segment::circle(q(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let t = deg.to_radians();
    let seam = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
    )
    .unwrap();
    let c = made::extrude(&region, &seam, Span::new(mm(0.0), mm(30.0)), &doc)
        .unwrap()
        .body;
    // the box's (x, z) section, turned about (3, 0)
    let a = 8_f64.to_radians();
    let (s, k) = (fmath::sin(a), fmath::cos(a));
    let at = |rx: f64, rz: f64| q(3.0 + rx * k + rz * s, -rx * s + rz * k);
    let c4 = [
        at(0.0, -20.0),
        at(17.0, -20.0),
        at(17.0, 80.0),
        at(0.0, 80.0),
    ];
    let cut = (0..4)
        .map(|i| Segment::line(c4[i], c4[(i + 1) % 4]))
        .collect();
    let region = Region::new(cut, vec![], doc.resolution()).unwrap();
    // local (x, z), extruded from y = 40 down to y = -20
    let frame = Frame::new(
        Point3::new(0.0, 40.0, 0.0),
        -Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cutter = made::extrude(&region, &frame, Span::new(mm(0.0), mm(60.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&c, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The pin's pick: the flat's side edge through (5 cos 30, 2.5, (5 cos 30 - 3) / tan 8), the
/// curved edge from the bottom cap at (3, 4, 0). It is one edge, up over the peak and back to
/// (3, -4, 0), wherever the shaft's seam was made (row `PF5460`).
fn side_edge(b: &Brep) -> EdgeId {
    let e = edge_from(b, Point3::new(3.0, 4.0, 0.0));
    assert_eq!(
        edge_from(b, Point3::new(3.0, -4.0, 0.0)),
        e,
        "one side edge"
    );
    e
}

/// The curved edge of the flat's side ending on the bottom cap at `foot`.
fn edge_from(b: &Brep, foot: Point3) -> EdgeId {
    let picked: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                !matches!(curve, Curve::Line(_) | Curve::Circle(_))
                    && [interval.min(), interval.max()]
                        .iter()
                        .any(|&t| (curve.point(t) - foot).length() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = picked[..] else {
        panic!("{picked:?}")
    };
    e
}

fn ask(e: EdgeId, size: Size) -> BlendAsk {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    BlendAsk {
        edges: vec![e],
        size,
        section,
    }
}

/// `size` on the side edge of the shaft whose seam was made at `seam` degrees, within
/// [`FIT_BUDGET`], to the volume `want`, the blend one face.
fn built(size: &Size, want: f64, seam: f64) {
    let body = shaft_seam(seam);
    let asked = ask(side_edge(&body), size.clone());
    let before = vol(&body);
    assert!(
        (before - 2_291.305_695_872).abs() <= 1e-8 * before,
        "{before}"
    );
    let out = within(Settings::new().with_budget(FIT_BUDGET), |cx| {
        blend(&body, &[asked], cx)
    })
    .unwrap_or_else(|err| panic!("{size:?} seam {seam}: {err:?}"))
    .done
    .body;
    sound(&out);
    let v = vol(&out);
    assert!(
        (v - want).abs() <= 1e-8 * want,
        "{size:?} seam {seam}: {v} (want {want})"
    );
    assert_eq!(counts(&out), [5, 9, 6], "{size:?} seam {seam}");
}

#[test]
fn a_round_of_the_flat_s_side_edge_is_one_face() {
    built(&Size::Radius(mm(3.0)), 2_281.199_318_723, 0.0);
}

/// At the pin's fit: the pin's volume.
#[test]
fn the_round_at_the_pin_s_fit_builds() {
    built(&Size::Radius(mm(ROUND_FIT)), ROUND_FIT_VOLUME, 0.0);
}

/// The pin's round fit and its volume.
const ROUND_FIT: f64 = 3.970_440_963_887_304;
const ROUND_FIT_VOLUME: f64 = 2_248.518_916_113;

/// The seam-free chamfer fit (module doc): the round's fit times tan 4 degrees, as measured
/// by the side edge's sampled search (`past_side::most_over`, the pin's), not a proved
/// maximum of the ball over the edge.
const CHAMFER_FIT: f64 = 0.277_640_278_613_715_1;

/// The shaft with that distance held along the flat and the cylinder at every station
/// (rulings D59, D70 = B): the edge is `(5 cos t, 5 sin t, (5 cos t - 3) / tan 8)`, and the
/// section square to it the corner between the flat's line and the cylinder's arc, each the
/// distance long, cut by the chord; integrated along the edge and clipped by the bottom cap
/// `z = 0` (Chebyshev in `t`, Gauss-Legendre in the section; 120 and 220 stations agree to
/// 1e-9). It takes 0.6893 off 2291.305695872. The pin's fixed offsets, read at the peak where
/// the faces part by 8 degrees, take 212 (2079.133556136): 0.2776 there, several mm lower down.
const CHAMFER_FIT_VOLUME: f64 = 2_290.616_366_247;

#[test]
fn the_seam_free_chamfer_fit_builds() {
    built(
        &Size::Chamfer(Chamfer::Equal(mm(CHAMFER_FIT))),
        CHAMFER_FIT_VOLUME,
        0.0,
    );
}

/// The shaft made with its seam at 90 degrees (where it splits the bottom rim, not the side
/// edge) and at 180 (the body the Boolean makes from the seam at 0): the round and chamfer
/// fits build to the same volumes (row `PF5460`: a seam's place does not change what a blend
/// builds; the pin refuses the round of 3.9 at both).
#[test]
fn the_fits_build_wherever_the_seam_was_made() {
    for seam in [90.0, 180.0] {
        built(&Size::Radius(mm(ROUND_FIT)), ROUND_FIT_VOLUME, seam);
        built(
            &Size::Chamfer(Chamfer::Equal(mm(CHAMFER_FIT))),
            CHAMFER_FIT_VOLUME,
            seam,
        );
    }
}

/// Rounds of 4 and 5.05 and chamfers of 1 and 2 are refused, as the pin refuses them (the
/// chamfers as their rail's fold, [`a_chamfer_past_the_flat_s_least_radius_of_curvature_folds`]).
#[test]
fn sizes_past_the_interior_peak_are_refused() {
    let body = shaft();
    let e = side_edge(&body);
    for size in [
        Size::Radius(mm(4.0)),
        Size::Radius(mm(5.05)),
        Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Size::Chamfer(Chamfer::Equal(mm(2.0))),
    ] {
        let got = with_cx(|cx| blend(&body, &[ask(e, size.clone())], cx));
        assert!(got.is_err(), "{size:?} built");
    }
}

/// The round of 5.05 rolls a ball wider than the shaft (row `PF1682`; the chamfer of 2 rolled
/// one too, its offsets at the wedge, until a chamfer was held from the edge: its rail's fold
/// refuses it now, [`a_chamfer_past_the_flat_s_least_radius_of_curvature_folds`]). The pin
/// judges each ball not enclosed by the cylinder
/// (`refuse_irregular_balls`), then names its second cause where smaller: the End at the
/// bottom cap, whose rail runs past the flat's bottom edge, both of whose ends lie back on the
/// cylinder (`max_ball_over_side_edge`, row `PF1691`). So does scx: the pin's round fit, the
/// radius `8 cos 8 / (1 + cos 8)` less the fit margin. The same wherever the shaft's seam was
/// made: the search past the side edge reads the bottom rim whole across the seam's vertex (row
/// `PF5460`).
#[test]
fn balls_wider_than_the_shaft_name_the_end_s_fit_past_its_side_edge() {
    for seam in [0.0, 90.0, 180.0] {
        named_past_side_edge(seam);
    }
}

fn named_past_side_edge(seam: f64) {
    let body = shaft_seam(seam);
    let e = side_edge(&body);
    let (size, pin) = (Size::Radius(mm(5.05)), 3.970_440_963_886_279_7);
    match with_cx(|cx| blend(&body, &[ask(e, size.clone())], cx)) {
        Err(InsertError::TooLarge { fits, .. }) => {
            assert!(
                (fits - pin).abs() <= 1e-9,
                "{size:?} seam {seam}: {fits} (pin {pin})"
            );
        }
        Err(e) => panic!("{size:?} seam {seam}: {e:?}"),
        Ok(_) => panic!("{size:?} seam {seam}: built"),
    }
}

/// t2 1221zzOP: a chamfer held from the edge (Brett's D70) stands its foot on the flat `d` from
/// the edge along the flat's section, square to the edge in the flat. With `s = sin 8`, `c =
/// cos 8` and `h = (sin^2 θ + s^2 cos^2 θ)^(1/2)` that rail is `C(θ) - (d / h)(s^2 cos θ, sin θ,
/// s c cos θ)`, the edge `C(θ) = (5 cos θ, 5 sin θ, (5 cos θ - 3) c / s)` an ellipse in the flat
/// whose least radius of curvature, at the peak, is `5 s = 0.695865505`. Past it the rail runs
/// back and folds over itself (for 2 its stations at +-22.25276076 degrees meet at (4.53797838,
/// 0, 10.94328482)): the foot is not progressive there, `|C'|^2 - (F - C) . C'' <= 0`, the
/// stations' fold test (row `BL44`) read at the chamfer's feet. A hundredth short of it the
/// chamfer builds and checks clean; a hundredth past it, and at 1 and 2, it is refused as a fold,
/// wherever the shaft's seam was made and in both modes.
#[test]
fn a_chamfer_past_the_flat_s_least_radius_of_curvature_folds() {
    let fold = 5.0 * fmath::sin(8_f64.to_radians());
    for seam in [0.0, 90.0, 180.0] {
        let body = shaft_seam(seam);
        let e = side_edge(&body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let run = |d: f64| {
                within(Settings::new().with_proofs(proofs), |cx| {
                    blend(&body, &[ask(e, Size::Chamfer(Chamfer::Equal(mm(d))))], cx)
                })
            };
            let out = run(0.99 * fold)
                .unwrap_or_else(|err| panic!("seam {seam} {proofs:?}: {err:?}"))
                .done
                .body;
            sound(&out);
            assert_eq!(counts(&out), [5, 9, 6], "seam {seam} {proofs:?}");
            for d in [1.01 * fold, 1.0, 2.0] {
                let err = run(d).map(|_| ()).unwrap_err();
                assert!(
                    matches!(
                        err,
                        InsertError::Plan(PlanError::Trace {
                            cause: TraceError::Folds { .. },
                            ..
                        })
                    ),
                    "{d} seam {seam} {proofs:?}: {err:?}"
                );
            }
        }
    }
}
