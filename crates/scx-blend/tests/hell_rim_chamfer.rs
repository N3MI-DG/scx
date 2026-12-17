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
use scx_num::cert::{Owed, Proofs};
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
#[ignore = "PF5145: held along the face, support 0 has no section length to its foot at t 19.52 (NoSection)"]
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

/// The pin's F21 on the new F20 (solidcore 22ba5d37ce): removes 22.464765858 and adds seven
/// faces (46 -> 53): three rounds and four plane caps, one at each end of 134 and at the far
/// ends of 130 and 132.
const PIN_F21_REMOVED: f64 = 22.464_765_858;

/// F21's removal as scx builds it under `Proofs::Sample`: 1.98e-4 short of the pin's. The
/// faces agree with the pin's to its own spread: the pin's mirror rounds of 130 and 132
/// differ from each other by 1.1e-5 mm^2 (110.106151 and 110.106140), scx's by 2e-11
/// (110.106161 each), so 2e-4 mm^3 over the 400 mm^2 of new faces is a mean offset of 5e-7 mm,
/// the pin's surface fit (row PF4311, research 88 "PF4311 as built").
const F21_REMOVED: f64 = 22.464_568_259;

/// F21 on F20 under `proofs`.
fn f21_under(b: &Brep, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: F21_PICKS.iter().map(|p| edge_near(b, *p)).collect(),
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|r| r.done.body)
}

/// Row PF4311: F21 on the new F20 under `Proofs::Sample`, as the pin builds it. The rounds
/// of 130 and 132 run on past their edges' ends toward a limit point of the sections, where
/// the station at a span's end is not proved: the decision site `ExitPastEnd`'s Sample arm
/// reads that span as holding no exit and the End cuts the round before it, as the pin's SSI
/// trace on extended supports does (`FilletIntersector::compute_next_point`). At V88 and V92
/// the End at the smooth vertex caps each round on the held plane, the chamfer-side rail
/// ending on it at the limit point (V88) or on its seam with the next chamfer (V92). The
/// round of 134 runs out at V89 and V95, its rail on F47 missing the side edge there (128,
/// 136), which leaves the vertex away from it: the pin's `cap_end_whose_rail_misses_side_edge`
/// caps it on the smooth End's plane through the vertex. The pin's counts (46 -> 53 faces,
/// four triangular plane caps), its removal to its surface fit ([`F21_REMOVED`]), and Full,
/// read under Sample, finds nothing wrong and leaves nothing undecided. `ExitPastEnd` is
/// joined into the rails of 130 and 132, whose sampled traces (`SampledTrace`, the lesser
/// kind) the marks name. Under `Proofs::Prove` the op still refuses, first at E134's knot
/// line (`rail_joint`, row PF4461).
#[test]
#[ignore = "PF5145: held along the face, support 0 has no section length to its foot at t 19.52 (NoSection)"]
fn f21_rounds_the_chamfers_inner_rim_on_the_new_f20() {
    let b = f20(&before_f20());
    assert!(f21_under(&b, Proofs::Prove).is_err());
    let body = f21_under(&b, Proofs::Sample).unwrap_or_else(|e| panic!("{e} {e:?}"));
    let (f0, e0, v0) = counts(&b);
    assert_eq!(counts(&body), (f0 + 7, e0 + 16, v0 + 9));
    let removed = vol(&b) - vol(&body);
    assert!((removed - F21_REMOVED).abs() <= 1e-6, "{removed}");
    assert!((removed - PIN_F21_REMOVED).abs() <= 2.5e-4, "{removed}");
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{found:?}");
    // four plane caps, each a triangle
    let caps = body
        .faces()
        .filter(|f| f.id().raw() >= 46 && matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .filter(|f| f.loops().map(|l| l.uses().count()).eq([3]))
        .count();
    assert_eq!(caps, 4);
    // the rails past the edges' ends are marked sampled
    let marks = scx_brep::op::decided(&body);
    assert!(
        marks.iter().any(|(_, o)| *o == Owed::SampledTrace),
        "{marks:?}"
    );
}

/// Row PF4461's target: F21 on the new F20 under `Proofs::Prove`, the pin's counts and the
/// Sample body's removal. Prove refuses at E134's knot line (`rail_joint`).
#[test]
#[ignore = "row PF4461: Prove refuses F21 on the new F20 at E134's knot line"]
fn f21_under_prove_builds_the_sample_body() {
    let b = f20(&before_f20());
    let body = f21_under(&b, Proofs::Prove).unwrap_or_else(|e| panic!("{e} {e:?}"));
    assert_eq!(counts(&body).0, counts(&b).0 + 7);
    let removed = vol(&b) - vol(&body);
    assert!((removed - PIN_F21_REMOVED).abs() <= 2.5e-4, "{removed}");
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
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
#[ignore = "PF5145: held along the face, support 0 has no section length to its foot at t 19.52 (NoSection)"]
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
