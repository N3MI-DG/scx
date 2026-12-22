// Written for solidcorex. Apache-2.0.
//! A knife edge chamfered by distances (the pin's `chamfer_knife_edge_equal_distances.rs`,
//! #2793 and #33301; the fillets corpus's `851-chamfer-knife-edge-tip-*`; row PF5657). The
//! part is a plate whose corner a circle of radius `R` about `(TIP, -R)` cuts, so its wall
//! runs out tangent into the back face `y = 0` at the tip, extruded `H`. The faces fold back
//! on each other along the edge, so there is no wedge. Each distance runs from the edge to its
//! foot along its face, in the plane square to the edge, as on any other edge (Brett's ruling
//! D59, row `PF5783`; the pin measures the straight line, docs/12 `chamfer-section-chord-setback`):
//! the chamfer is the line between the feet, built on the offsets that stand off both faces
//! there. An angle or a chord width has no wedge to be read at and stays refused, and a
//! distance with no foot on its face is refused as a chamfer that runs through it.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, SizeError, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 21.0;
const TIP: f64 = 62.0 + 1.0 / 6.0;
const H: f64 = 10.0;

fn extrude(segs: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The part: the plate less the circle's quarter at the tip.
fn part() -> Brep {
    let p = Point2::new;
    extrude(vec![
        Segment::line(p(0.0, -R), p(TIP - R, -R)),
        Segment::arc(p(TIP, -R), p(TIP - R, -R), p(TIP, 0.0), Sense::Reversed),
        Segment::line(p(TIP, 0.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(0.0, -R)),
    ])
}

/// The knife edge: the upright edge at the tip.
fn knife(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                (p - Point3::new(TIP, 0.0, p.z)).length() < 1e-6
                    && (q - Point3::new(TIP, 0.0, q.z)).length() < 1e-6
                    && (p.z - q.z).abs() > H / 2.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// `b`'s knife edge chamfered `size`: the checked solid's volume and face count, or the
/// refusal.
fn chamfer_with(b: &Brep, size: Size) -> Result<(f64, usize), InsertError> {
    let ask = BlendAsk {
        edges: vec![knife(b)],
        size,
        section: Section::Chord,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend(b, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    let v = volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    Ok((v, body.faces().count()))
}

fn chamfer(d: f64) -> Result<(f64, usize), InsertError> {
    chamfer_with(&part(), Size::Chamfer(Chamfer::Equal(Length::from_mm(d))))
}

/// The part before the chamfer: `10 (TIP R - pi R^2 / 4)`.
fn before() -> f64 {
    (TIP - R) * R * H + R * R * (1.0 - core::f64::consts::PI / 4.0) * H
}

/// What the chamfer of `on_back` along the back face and `on_wall` round the wall takes off,
/// each from the tip to its foot along its face in the plane square to the edge (ruling D59):
/// the back face's foot is `on_back` from the tip; the wall's is `phi = on_wall / R` round its
/// circle from the tip, so `R (1 - cos phi)` below the back face. The chamfer takes the
/// triangle tip, back foot, wall foot (`on_back R (1 - cos phi) / 2`) less the wall's circular
/// segment `R^2 (phi - sin phi) / 2` between the tip and its foot, over the height.
fn removed(on_back: f64, on_wall: f64) -> f64 {
    removed_at(on_back, on_wall / R)
}

/// [`removed`] with the wall's foot `phi` round its circle from the tip.
fn removed_at(on_back: f64, phi: f64) -> f64 {
    let triangle = 0.5 * on_back * R * (1.0 - fmath::cos(phi));
    (triangle - 0.5 * R * R * (phi - fmath::sin(phi))) * H
}

/// What the pin's chamfer takes off: the wall's foot the chord `on_wall` from the tip,
/// `2 asin(on_wall / 2R)` round.
fn pin_removed(on_back: f64, on_wall: f64) -> f64 {
    removed_at(on_back, 2.0 * fmath::asin(on_wall / (2.0 * R)))
}

fn assert_near(v: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (v - want).abs() <= rel * want,
        "{what}: volume {v}, expected {want}"
    );
}

/// The knife edge's back face (the plane) and wall (the cylinder).
fn back_and_wall(b: &Brep) -> (FaceId, FaceId) {
    let faces: Vec<FaceId> = b.edge(knife(b)).unwrap().fins().map(|f| f.face).collect();
    let plane = |f: &FaceId| matches!(b.face(*f).unwrap().surface(), Surface::Plane(_));
    let back = *faces.iter().find(|f| plane(f)).unwrap();
    let wall = *faces.iter().find(|f| !plane(f)).unwrap();
    (back, wall)
}

/// The pin's `equal_distances_are_along_each_face_from_the_tip`: equal distances `d` are `d`
/// along each face from the tip, not the contacts of the ball of radius `d` (which put the
/// back face's foot `sqrt(84 d)` from the tip: 13 for 2). The rig's values, the pin's chord
/// (its closed form to 1e-8): 9590.759395 at 2 (`851-chamfer-knife-edge-tip-2-*`),
/// 9581.494716 at 5 (`-tip-5`); D59's 9590.759754 and 9581.529590. Built at 0.5, 2, 5 and 20
/// to 1e-9 of D59's closed form, the part's six faces and the chamfer's.
#[test]
fn equal_distances_are_along_each_face_from_the_tip() {
    assert!((before() - 9_591.394_099_417_254).abs() < 1e-8);
    assert!((before() - pin_removed(2.0, 2.0) - 9_590.759_395_004_457).abs() < 1e-8);
    assert!((before() - pin_removed(5.0, 5.0) - 9_581.494_715_888_106).abs() < 1e-8);
    for d in [0.5, 2.0, 5.0, 20.0] {
        let (v, faces) = chamfer(d).unwrap_or_else(|e| panic!("d {d}: {e}"));
        assert_near(v, before() - removed(d, d), 1e-9, &format!("d {d}"));
        assert_eq!(faces, 7, "d {d}");
    }
}

/// Unequal distances whose feet do not cross build too: 2 along the back face and 2.001 round
/// the wall (the point standing off both feet stays on the material side of each, offsets
/// 0.082 and 0.013; at the tip the faces' normals are one line, so only distances within
/// about 0.0025 of each other do at 2), at the closed form to 1e-9, given along either face.
#[test]
fn unequal_distances_near_enough_are_along_each_face() {
    let b = part();
    let (back, wall) = back_and_wall(&b);
    let mm = Length::from_mm;
    for (first, second, along, on_back, on_wall) in [
        (2.0, 2.001, back, 2.0, 2.001),
        (2.001, 2.0, wall, 2.0, 2.001),
    ] {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along,
        });
        let (v, _) = chamfer_with(&b, size).unwrap_or_else(|e| panic!("{first} {second}: {e}"));
        assert_near(
            v,
            before() - removed(on_back, on_wall),
            1e-9,
            &format!("{first} {second}"),
        );
    }
}

/// The pin's `other_sizes_stay_refused`: an angle or a chord width has no wedge to be read at
/// on a knife edge, and distances apart enough that the point standing off both feet lies on
/// the far side of a face (2 along the back face and 3 round the wall put it 7.1 off the back
/// face and -7.0 off the wall) have no chamfer: refused, no other size built in their place.
#[test]
fn other_sizes_stay_refused() {
    let b = part();
    let e = knife(&b);
    let (back, wall) = back_and_wall(&b);
    let mm = Length::from_mm;
    for along in [back, wall] {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(2.0),
            second: mm(3.0),
            along,
        });
        let refused = chamfer_with(&b, size).expect_err("refused");
        assert!(
            matches!(
                refused,
                InsertError::Plan(PlanError::Trace {
                    cause: TraceError::KnifeEdge { edge },
                    ..
                }) if edge == e
            ),
            "{refused:?}"
        );
    }
    for size in [
        Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(2.0),
            angle: 0.5,
            along: back,
        }),
        Size::ChordWidth(mm(2.0)),
    ] {
        assert!(chamfer_with(&b, size.clone()).is_err(), "{size:?} built");
    }
}

/// The pin's `a_distance_below_resolution_is_refused_on_a_knife_edge` (#21004): equal
/// distances at the body's zone, below eight zones, are refused as too small, naming the edge
/// and the distance, as any other chamfer's setbacks are.
#[test]
fn a_distance_below_resolution_is_refused_on_a_knife_edge() {
    let b = part();
    let e = knife(&b);
    let zone = Document::default().resolution().zone();
    let err = chamfer_with(&b, Size::Chamfer(Chamfer::Equal(zone))).unwrap_err();
    let InsertError::Plan(PlanError::Trace {
        cause:
            TraceError::Size {
                edge,
                cause: SizeError::BelowResolution { size, zone: z },
            },
        ..
    }) = err
    else {
        panic!("{err:?}");
    };
    assert_eq!(edge, e);
    assert_eq!(size, zone);
    assert_eq!(z, zone);
}

/// The face a refusal names as the one the chamfer runs through, on the knife edge.
fn through(refused: &InsertError) -> Option<(EdgeId, FaceId)> {
    match *refused {
        InsertError::Plan(PlanError::Trace {
            cause:
                TraceError::Size {
                    cause: SizeError::ChamferThroughFace { edge, face, .. },
                    ..
                },
            ..
        }) => Some((edge, face)),
        _ => None,
    }
}

/// The pin's `a_distance_past_the_walls_end_is_refused_naming_the_wall`: the wall is a
/// quarter of the circle, so its far end, `(TIP - R, -R)`, is `R pi / 2 = 32.99` from the tip
/// along it (ruling D59): no distance round it reaches farther, and a longer one (33, 65.98
/// past half the circle, and the row's 100) has no foot on the wall. Refused as a
/// chamfer that runs through that face (the pin's `NoRoom(RailLeavesFace)` naming the wall),
/// naming the edge and the wall; no other size is built in its place. 200 is past both faces
/// (the back face is `TIP` long): refused naming one of them. One a little shorter than the
/// reach builds, at the closed form to 1e-9.
#[test]
fn a_distance_past_the_wall_s_end_is_refused_naming_the_wall() {
    let b = part();
    let e = knife(&b);
    let (back, wall) = back_and_wall(&b);
    let reach = R * core::f64::consts::FRAC_PI_2;
    for d in [reach + 0.01, 65.98, 100.0] {
        let refused = chamfer(d).expect_err("refused");
        assert_eq!(through(&refused), Some((e, wall)), "d {d}: {refused:?}");
    }
    let refused = chamfer(200.0).expect_err("refused");
    let named = through(&refused);
    assert!(
        named == Some((e, wall)) || named == Some((e, back)),
        "200: {refused:?}"
    );
    let d = reach - 0.01;
    let (v, _) = chamfer(d).unwrap_or_else(|e| panic!("d {d}: {e}"));
    assert_near(v, before() - removed(d, d), 1e-9, &format!("d {d}"));
}
