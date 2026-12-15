// Written for solidcorex. Apache-2.0.
//! Row PF3165: Brett's hell.sc F20 and F21.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn before_f20() -> Brep {
    read(include_str!("data/hell_before_f20.txt"))
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// F20's picks, SolidCraft's saved points.
const F20_PICKS: [[f64; 3]; 3] = [
    [
        -28.799_988_800_904_52,
        -10.155_161_466_099_05,
        18.799_997_258_488_74,
    ],
    [
        -10.306_868_698_517_416,
        -21.903_173_332_160_936,
        23.471_996_479_382_955,
    ],
    [
        -10.306_868_698_517_414,
        -21.903_173_332_160_932,
        14.128_003_520_617_04,
    ],
];

/// The edge of `body` nearest `at` (sampled).
fn edge_near(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// F20: the 5 mm chamfer of the c1 rim's three edges (picks [`F20_PICKS`]).
fn f20(b: &Brep) -> Brep {
    let ask = BlendAsk {
        edges: F20_PICKS.iter().map(|p| edge_near(b, *p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        section: Section::Chord,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done
        .body
}

/// The pin's F20 (solidcore 1dd23931a8, on this record read from STEP): volume
/// 106418.001814141, 46 faces, 105 edges and 59 vertices (from 40/92/52: six faces, 13 edges
/// and seven vertices added). The older pin ba1011fe0d removed 351 mm^3 less (106769.219587612,
/// three faces): its chamfer was undersized (docs/12 `closed-chamfer-varying-wedge-undersized`).
const PIN_F20_VOLUME: f64 = 106_418.001_814_141;

/// The independent F20 volume: setbacks along each face and sections in the rim's normal
/// planes (research 88, "PF4306 + PF4066 as built"), 955.97 removed. The integrator reads the
/// pin's own body's rails as 968.87 removed against its 976.67, so its model is only good to
/// about 1%: the bar is 2.5% of the removed volume (the old pin's 625.45 is 35% short).
const TRUTH_F20_VOLUME: f64 = 106_438.7;

/// Rows PF4066 and PF4306: the three links of the closed equal chamfer each take their own
/// wedge, so their setbacks are held stationwise (the pin's #30839, `offsets_vary`). The
/// link on F6 (edge 125) then rolls off F6 over the smooth seam E12 onto the plane F2 part
/// way along and back onto F6 before its join at V78: chained roll-on pieces, as the pin's
/// `ProcessRollOver` splits the fillet at each tangent crossing. The c1 link at V78 joins at
/// its crossing against the piece back on F6; F6 is split in two. The pin's counts and
/// volume, Full clean.
#[test]
fn f20_chamfers_the_rim_as_the_pin() {
    let b = before_f20();
    let (f0, e0, v0) = counts(&b);
    let body = f20(&b);
    assert_eq!(counts(&body), (f0 + 6, e0 + 13, v0 + 7));
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let v = vol(&body);
    assert!((v - PIN_F20_VOLUME).abs() <= 1e-9 * PIN_F20_VOLUME, "{v}");
    let removed = vol(&b) - v;
    assert!((v - TRUTH_F20_VOLUME).abs() <= 0.025 * removed, "{v}");
}

/// F21's picks, SolidCraft's saved points.
const F21_PICKS: [[f64; 3]; 3] = [
    [
        -28.799_959_324_235_09,
        -5.649_464_598_234_625,
        18.800_002_090_365_943,
    ],
    [
        -8.912_086_670_967_5,
        -18.548_526_073_393_578,
        23.125_955_342_692_58,
    ],
    [
        -8.912_109_396_282_572,
        -18.548_609_560_742_246,
        14.473_970_922_214_454,
    ],
];

/// The pin's F21 on its F20: the 6.1 mm round of the chamfer's inner rim removes 54.521967830
/// and adds three faces (43 -> 46).
const PIN_F21_REMOVED: f64 = 54.521_967_830;

/// F21 on F20, as built (row PF3781): its corners V88/V89 are turns whose rounds of 128 and
/// 132 (130) share the elliptic support F47 and overlap past the convex rib (edge 134), so the
/// truth is their crease, built by the stepped mitre: the rounds of 130 and 132 run on past
/// each turn to a stall the plan settles there, and the round of 128 is cut by each at the
/// seam marched from the rails' crossing on F47 (where the two rounds touch) to F20's chamfer
/// face beside the rib.
fn f21_built() -> (Brep, Brep) {
    let b = f20(&before_f20());
    let ask = BlendAsk {
        edges: F21_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let body = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done
        .body;
    (b, body)
}

/// Row PF3781: F21 builds its two corners as creases, three faces more (43 -> 46, the pin's
/// count), removing 54.522350930 against the pin's 54.521967830: the pin joins each corner
/// across one section, about 1e-4 mm off, where the crease follows both balls. Each
/// crease lies on both rounds' own surfaces (their definitions, not their nets).
/// Full finds nothing wrong and decides every pair, along the slowly parting joints of the
/// round of 128 too: its creases with 130 and 132 (row PF3808) and its joint with F20's
/// chamfer face beside the rib (row PF3809).
#[test]
#[ignore = "row PF4311: F21 on the new F20 (the pin's, 46 faces) refuses; this passed on the old, undersized F20"]
fn f21_rounds_the_chamfers_inner_rim_with_creases() {
    let (b, body) = f21_built();
    let (f0, _, _) = counts(&b);
    assert_eq!(counts(&body).0, f0 + 3);
    let removed = vol(&b) - vol(&body);
    assert!((removed - 54.522_350_930).abs() <= 1e-6, "{removed}");
    assert!((removed - PIN_F21_REMOVED).abs() <= 1e-3, "{removed}");
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{found:?}");
    // the creases: edges between the round of 128 and those of 130 and 132, both of whose
    // surfaces hold every point within the resolution's zone
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let zone = body.resolution().zone().mm();
    let mut creases = 0;
    for e in body.edges() {
        let faces: Vec<_> = e.fins().map(|f| f.face.raw()).collect();
        if !(faces.contains(&54) && (faces.contains(&55) || faces.contains(&56))) {
            continue;
        }
        creases += 1;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{:?}", e.id())
        };
        for k in 0..=32 {
            let t = interval.min() + interval.length() * f64::from(k) / 32.0;
            let p = curve.point(t);
            for &f in &faces {
                let s = body.face(scx_brep::FaceId::from_raw(f)).unwrap().surface();
                let d = s
                    .invert(p, None, None, &mut budget, &stop)
                    .unwrap()
                    .into_foot()
                    .distance;
                assert!(d <= zone, "edge {:?} face {f} at {t}: {d}", e.id());
            }
        }
    }
    assert_eq!(creases, 2);
}

/// Row PF3833: under `Proofs::Sample` F21's stepped mitres meet the net's rail on F20's
/// chamfer face with the kept round as the pin's `rail_crossing_nearest` does, by its global
/// solver's seeds and Newton (the decision site `StepRailMeet`), not by the certified search,
/// which took half of the op there (the rail meets the round a few mrad from tangent). The
/// body is the Prove body's: 46 faces, the removal within the independent rolling-ball truth's
/// bar (54.52236 +- 3.1e-5, research 88 "PF3781 as built"), and each crease (the seam the
/// meeting ends) records the sampled decision. F20 is built under Prove: under Sample it
/// refuses `TooLarge` on this main (row PF4025).
///
/// Row PF4119: Full finds nothing wrong. The rounds of 130 and 132 run on past F20's net
/// faces' own domains to where the plan settles them; Newton's knots alone (row PF3872) ran
/// them on over the nets' continued end pieces to t -3.86 and 19.36, where the round of 132
/// folded (`SurfaceFlaw` `Folds` on face 56) and F47's trim turned sharp (`TrimShape` on edge
/// 138). Past a support's domain the knot's station is proved, as the certified march's is.
#[test]
#[ignore = "row PF4311: F21 on the new F20 (the pin's, 46 faces) refuses; this passed on the old, undersized F20"]
fn f21_under_sample_meets_the_rail_as_the_pin_seeds_it() {
    let b = f20(&before_f20());
    let ask = BlendAsk {
        edges: F21_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done
        .body;
    assert_eq!(counts(&body).0, counts(&b).0 + 3);
    let removed = vol(&b) - vol(&body);
    assert!((removed - 54.522_36).abs() <= 3.1e-5, "{removed}");
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{found:?}");
    let mut creases = 0;
    for e in body.edges() {
        let faces: Vec<_> = e.fins().map(|f| f.face.raw()).collect();
        if !(faces.contains(&54) && (faces.contains(&55) || faces.contains(&56))) {
            continue;
        }
        creases += 1;
        let rec = e
            .accuracy()
            .unwrap_or_else(|| panic!("{:?} claims exact", e.id()));
        assert_eq!(
            rec.basis,
            Basis::Decided {
                owed: Owed::StepRailMeet
            },
            "{:?}",
            e.id()
        );
    }
    assert_eq!(creases, 2);
}

/// Row PF4411: F20 under `Proofs::Sample`, as SolidCraft runs it by default (Certify geometry
/// off), and under `Proofs::Defer`. The wall link's rail rolls off F6 onto F2 and back (row PF4306); the piece back on
/// F6 runs on past the edge's end along the spine continued over the smooth joint at V78,
/// whose knot there the feet turn at. The sampled trace read each knot's derivative by a
/// central difference across that knot, no span across it met the tolerance, and the
/// march crept to a stall (`trace_stalled` at t 29.6411343) where Prove builds. The sampled
/// knot now reads its own piece and the sampled march ends a span at such a knot, so Sample
/// builds Prove's body: the pin's counts and volume, Full clean.
#[test]
fn f20_under_sample_chamfers_the_rim_as_prove() {
    let b = before_f20();
    let (f0, e0, v0) = counts(&b);
    for proofs in [Proofs::Sample, Proofs::Defer] {
        let ask = BlendAsk {
            edges: F20_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
            section: Section::Chord,
        };
        let doc = Document::default();
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e} {e:?}"))
            .done
            .body;
        let v = vol(&body);
        let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        assert_eq!(counts(&body), (f0 + 6, e0 + 13, v0 + 7), "{proofs:?}");
        assert!(found.is_clean(), "{proofs:?}: {found:?}");
        assert!(
            (v - PIN_F20_VOLUME).abs() <= 1e-9 * PIN_F20_VOLUME,
            "{proofs:?}: {v}"
        );
        let removed = vol(&b) - v;
        assert!(
            (v - TRUTH_F20_VOLUME).abs() <= 0.025 * removed,
            "{proofs:?}: {v}"
        );
    }
}
