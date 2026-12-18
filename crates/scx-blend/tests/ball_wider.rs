// Written for solidcorex. Apache-2.0.
//! A round whose ball is wider than a sphere or torus face it rolls inside (the pin's
//! `ball_wider_than_a_face_along_the_edge`, `narrower_than_the_ball_by_definition`,
//! `BlendQuadric::narrower_than_a_ball`): no section is found, and the round is refused as
//! `TooTight`, naming the face's radius (a torus's tube's) as the size that fits, read from
//! the face's definition, only where the round builds at it (row PF3315; none here does). A ball as wide as the face is judged elsewhere (`closed::still`);
//! a narrower ball that finds no section is refused as before. The pin has no test of its
//! own for this; these bodies are scx's (a bowl and a ring trough with their floors filled
//! flat), the concave circle where the floor meets the wall rounded.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn run(b: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
}

/// The edge of `b` with a point within `1e-6` of `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let n = 2000;
                (0..=n).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
                    (curve.point(t) - p).length() < 1e-2
                })
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// A plate (top at z = 0) with a spherical bowl of radius `big` about the origin, its floor
/// filled flat at z = -2: the floor meets the bowl's wall in a concave circle of radius
/// `sqrt(big^2 - 4)`.
fn bowl(big: f64) -> (Brep, EdgeId) {
    let plate = block([-10.0, -10.0, -8.0], [20.0, 20.0, 8.0]);
    let ball = scx_make::sphere(
        &frame([0.0; 3]),
        mm(big),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let cut = op(&plate, &ball, BooleanOp::Subtract);
    let floor = block([-10.0, -10.0, -8.0], [20.0, 20.0, 6.0]);
    let b = op(&cut, &floor, BooleanOp::Union);
    let rho = (big * big - 4.0).sqrt();
    let e = edge_at(&b, [0.0, rho, -2.0]);
    (b, e)
}

/// A plate (top at z = 0) with a ring trough of tube radius `tube` about the circle of radius
/// 6 in z = 0, its floor filled flat at z = -1: the floor meets the trough's wall in two
/// concave circles; the outer one, of radius `6 + sqrt(tube^2 - 1)`.
fn trough(tube: f64) -> (Brep, EdgeId) {
    let plate = block([-12.0, -12.0, -8.0], [24.0, 24.0, 8.0]);
    let ring = scx_make::torus(
        &frame([0.0; 3]),
        mm(6.0),
        mm(tube),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let cut = op(&plate, &ring, BooleanOp::Subtract);
    let floor = block([-12.0, -12.0, -8.0], [24.0, 24.0, 7.0]);
    let b = op(&cut, &floor, BooleanOp::Union);
    let rho = 6.0 + (tube * tube - 1.0).sqrt();
    let e = edge_at(&b, [0.0, rho, -1.0]);
    (b, e)
}

/// The refusal's offset and the size it names (0: none).
fn too_tight(got: Result<Blended, InsertError>) -> (f64, f64) {
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::TooTight { offset, fits, .. },
            ..
        })) => (offset, fits),
        Err(e) => panic!("{e:?}"),
        Ok(_) => panic!("built"),
    }
}

#[test]
fn a_ball_wider_than_a_bowl_is_refused_naming_no_size() {
    let (b, e) = bowl(4.0);
    assert!(run(&b, e, 1.0).is_ok());
    // the bowl's radius, 4, is the largest offset the wall takes, but a ball of 4 is the bowl
    // itself and never meets the floor: it does not build, so no size is named (row PF3315)
    assert!(run(&b, e, 4.0).is_err(), "a ball as wide as the bowl");
    for r in [4.5, 6.0] {
        let (offset, fits) = too_tight(run(&b, e, r));
        assert!((offset - r).abs() <= 1e-12, "{r}: {offset}");
        assert_eq!(fits, 0.0, "{r}: names no size");
    }
    // narrower than the bowl, and still no section (the floor holds it off the wall's
    // centre): not this refusal
    let refused = run(&b, e, 3.9).err().unwrap();
    assert!(
        !matches!(
            refused,
            InsertError::Plan(PlanError::Trace {
                cause: TraceError::TooTight { .. },
                ..
            })
        ),
        "{refused:?}"
    );
}

#[test]
fn a_ball_wider_than_a_trough_s_tube_is_refused_naming_no_size() {
    let (b, e) = trough(2.0);
    assert!(run(&b, e, 0.5).is_ok());
    // a ball of the tube's 2 is the tube itself and never meets the floor: it does not
    // build, so no size is named (row PF3315)
    assert!(run(&b, e, 2.0).is_err(), "a ball as wide as the tube");
    let (offset, fits) = too_tight(run(&b, e, 2.5));
    assert!((offset - 2.5).abs() <= 1e-12, "{offset}");
    assert_eq!(fits, 0.0, "names no size");
}

/// A plate (top at z = 0) with a blind bore of radius `big` about the z axis, its floor at
/// z = -2: the floor meets the bore's wall in a concave circle of radius `big`.
fn bore(big: f64) -> (Brep, EdgeId) {
    let plate = block([-10.0, -10.0, -8.0], [20.0, 20.0, 8.0]);
    let hole = scx_make::cylinder(
        &frame([0.0, 0.0, -2.0]),
        mm(big),
        mm(3.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(&plate, &hole, BooleanOp::Subtract);
    let e = edge_at(&b, [0.0, big, -2.0]);
    (b, e)
}

/// A cylinder is judged as the pin judges it (its `Cone` kind, `BlendQuadric`'s `Cylinder`):
/// a ball wider than the bore it rolls inside is refused naming the bore's radius.
#[test]
fn a_ball_wider_than_a_bore_is_refused_naming_no_size() {
    let (b, e) = bore(3.0);
    assert!(run(&b, e, 1.0).is_ok());
    // a ball of the bore's 3 stands on the axis, touching the wall along a whole circle and
    // the floor at its centre only: it is not built, so no size is named (row PF3315)
    assert!(run(&b, e, 3.0).is_err(), "a ball as wide as the bore");
    for r in [3.5, 5.0] {
        let (offset, fits) = too_tight(run(&b, e, r));
        assert!((offset - r).abs() <= 1e-12, "{r}: {offset}");
        assert_eq!(fits, 0.0, "{r}: names no size");
    }
}

/// The refusal's offset, the size it names (0: none) and its open bound.
fn too_tight_below(got: Result<Blended, InsertError>) -> (f64, f64, Option<f64>) {
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause:
                TraceError::TooTight {
                    offset,
                    fits,
                    below,
                    ..
                },
            ..
        })) => (offset, fits, below),
        other => panic!("{:?}", other.map(|_| "built")),
    }
}

/// Row PF5624: a face wider than the ball found where no station is (the pin's
/// `ball_wider_than_a_face_along_the_edge`) names its size through the same reading as the
/// scan's refusal (`refuse_irregular_balls`, `p3.rs`): the face's radius is the radius that
/// works, read with the ball's zone at it, and kept as the open bound (the pin's
/// `fit_open_limit`). Each of these edges is a whole circle, so the zone is closed there and
/// no fit margin comes off; the size named is built and refused (row PF3315), so none is
/// named, but the bound stays: the bowl's 4, the trough's tube 2 and the bore's 3. Before,
/// these refusals kept no bound. (Pin ca90a33b45 keeps the same bound: on a bore of radius 2,
/// 2 deep, rounded at 2.5 and 4.5, 1.9999999999998, its cylinder's radius as it reads it.)
#[test]
fn a_ball_wider_than_a_closed_face_keeps_the_face_s_radius_as_its_bound() {
    for ((b, e), radius, r) in [
        (bowl(4.0), 4.0, 6.0),
        (trough(2.0), 2.0, 2.5),
        (bore(3.0), 3.0, 3.5),
        (bore(3.0), 3.0, 5.0),
    ] {
        let (offset, fits, below) = too_tight_below(run(&b, e, r));
        assert!((offset - r).abs() <= 1e-12, "{r}: {offset}");
        assert_eq!(fits, 0.0, "{r}: names no size");
        let below = below.unwrap_or_else(|| panic!("{r}: no bound"));
        assert!((below - radius).abs() <= 1e-9, "{r}: {below}");
        // no radius at or past the bound fits
        assert!(run(&b, e, below).is_err(), "{r}: built at {below}");
    }
}

/// A plate (top at z = 0) with a bore of radius `big` about the vertical line through
/// (0, -10), on the plate's side y = -10, floor at z = -2: half a bore open on the side, its
/// floor edge a half circle ending on the side face.
fn half_bore(big: f64) -> (Brep, EdgeId) {
    let plate = block([-10.0, -10.0, -8.0], [20.0, 20.0, 8.0]);
    let hole = scx_make::cylinder(
        &frame([0.0, -10.0, -2.0]),
        mm(big),
        mm(3.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(&plate, &hole, BooleanOp::Subtract);
    let e = edge_at(&b, [0.0, -10.0 + big, -2.0]);
    (b, e)
}

/// Row PF5624: the same reading where the zone is open. Half a bore of radius 2 open on the
/// plate's side, its floor rounded wider than the bore: at the bore's radius the ball's zone
/// is open at the side (pin #18190: the round's ends would run down to the floor's point under
/// the axis), so the size named is 2 less the fit margin, and it builds; the bound stays 2,
/// and the bound itself is refused. Pin ca90a33b45 at r 2.5, 3, 4.5, 8: names 1.999 (its
/// margin), which builds, bound 1.9999999999998.
#[test]
fn a_ball_wider_than_a_half_bore_names_a_size_below_the_bore_s_radius() {
    let (b, e) = half_bore(2.0);
    // the pin's fit margin: a thousand of the edge's accuracy, no less than the part's zone
    let zone = b.resolution().zone().mm();
    let acc = b.edge(e).unwrap().accuracy();
    let margin = 1e3 * acc.map_or(zone, |r| r.acc.length().mm().max(zone));
    for r in [2.5, 4.5] {
        let (offset, fits, below) = too_tight_below(run(&b, e, r));
        assert!((offset - r).abs() <= 1e-12, "{r}: {offset}");
        assert!(
            fits < 2.0 && fits >= 2.0 - 1.01 * margin,
            "{r}: {fits} ({margin})"
        );
        let below = below.unwrap_or_else(|| panic!("{r}: no bound"));
        assert!((below - 2.0).abs() <= 1e-9, "{r}: {below}");
        assert!(run(&b, e, below).is_err(), "{r}: built at {below}");
        let made = run(&b, e, fits).unwrap_or_else(|e| panic!("{r} {fits}: {e:?}"));
        let class = with_cx(|cx| {
            scx_check::check(&made.done.body, cx, Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "{r}");
    }
}
