// Written for solidcorex. Apache-2.0.
//! Row `PF5202` (user case `two_pillars`, 12-17): equal rounds on the two parallel edges of one
//! plane face past its full round (`r > t/2`) build their `A ∩ B` (rule B, the owner's 12-13
//! ruling and 12-14 scope) for every section, a pointed arch along the face's middle: the
//! circle as before, and now the curvature-continuous (G2, equal-area) round too, which was
//! refused naming the full round's size.
//!
//! The free block `[0, 20]^3`, its upright edges at `(20, 0)` and `(20, 20)` rounded `r`, the
//! face `x = 20` between them 20 wide. At `r = 10` both build the full round (two quarter
//! faces on one axis; 7 faces). Past it, each round alone takes the corner section
//! `A = (1 - pi/4) r^2` (the G2 section's equal area is the circle's, `Fullness::EqualArea`),
//! and `A ∩ B` takes their union: `2A` less the lens both take past the face's middle.
//!
//! - Circle: the union's area in closed form ([`crate::x::crossing_corners`]): 7139.874982
//!   at 10.01, 7053.685293 at 10.5.
//! - G2: no closed form for the lens; the volume is checked against the single rounds'
//!   closed form: `V0 - 2 l A < V < V0 - l A` (the lens is more than nothing and less than one
//!   section), and the result is symmetric (each single round removes `l A` exactly).
//!
//! The pin refuses both sections past 10 (`TooLarge`, `BandsOverlap`, naming 10;
//! docs/12 `equal-crossing-rounds-built-a-and-b`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// The block's side, the face's width and the rounds' length.
const L: f64 = 20.0;

fn block() -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [Length::from_mm(L); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

const FRONT: Point3 = Point3::new(L, 0.0, 10.0);
const BACK: Point3 = Point3::new(L, L, 10.0);

/// The block with the uprights through `mids` rounded `r` in one ask.
fn round(mids: &[Point3], r: f64, section: Section) -> Result<Blended, InsertError> {
    round_under(mids, r, section, Proofs::Prove)
}

/// [`round`] under `proofs`.
fn round_under(
    mids: &[Point3],
    r: f64,
    section: Section,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let b = block();
    let asks = vec![BlendAsk {
        edges: mids.iter().map(|&q| edge_at(&b, q)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section,
    }];
    let doc = Document::with_resolution(b.resolution());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
}

/// The result's volume, after a Full check finds it a clean solid.
fn sound_volume(got: &Blended) -> f64 {
    let b = &got.done.body;
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// One round's corner section, the circle's and (equal area) the G2 round's.
fn section(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

#[test]
fn both_sections_build_the_full_round_at_half_the_width() {
    let want = L * L * L - 2.0 * L * section(10.0);
    for s in [Section::Circle, G2] {
        let got = round(&[FRONT, BACK], 10.0, s).unwrap_or_else(|e| panic!("{s:?}: {e:?}"));
        assert_eq!(got.done.body.faces().count(), 7, "{s:?}");
        let v = sound_volume(&got);
        assert!((v - want).abs() < 1e-8, "{s:?}: {v} vs {want}");
        assert!((v - 7_141.592_654).abs() < 1e-6, "{s:?}: the pin's");
    }
}

/// Past the full round the circles build `A ∩ B`, a crease along the face's middle, at the
/// closed form (scx built these before; kept here beside the G2 pair).
#[test]
fn circles_past_the_full_round_build_a_and_b() {
    for (r, pinned) in [(10.01, 7_139.874_982), (10.5, 7_053.685_293)] {
        let got =
            round(&[FRONT, BACK], r, Section::Circle).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        assert_eq!(got.done.body.faces().count(), 7, "{r}");
        let v = sound_volume(&got);
        let want = L * L * L - L * crate::x::crossing_corners(r, L);
        // the crease, two cylinders' crossing, is built to the edges' accuracy: relative
        // 1e-9, as `sc_kernel_rounds`' bar past its full round (5e-7 off at 10.01)
        assert!((v - want).abs() < 1e-9 * want, "{r}: {v} vs {want}");
        assert!((v - pinned).abs() < 1e-6, "{r}: {v}");
    }
}

/// Row `PF5202`: the G2 pair past the full round builds `A ∩ B` too (it was refused
/// `TooLarge` naming 10): seven faces, a clean solid, each single round removing its equal
/// area exactly and the pair less than both and more than one.
#[test]
fn g2_rounds_past_the_full_round_build_a_and_b() {
    let r = 10.5;
    let v0 = L * L * L;
    for one in [FRONT, BACK] {
        let alone = round(&[one], r, G2).unwrap();
        let v = sound_volume(&alone);
        assert!((v - (v0 - L * section(r))).abs() < 1e-7, "{one:?}: {v}");
    }
    let got = round(&[FRONT, BACK], r, G2).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(got.done.body.faces().count(), 7);
    let v = sound_volume(&got);
    let (lo, hi) = (v0 - 2.0 * L * section(r), v0 - L * section(r));
    assert!(lo < v && v < hi, "{lo} < {v} < {hi}");
    // the G2 section lies inside the circle's near its feet (zero curvature there), so its
    // lens past the middle is thinner and it takes more than the circles' A ∩ B
    let circles = v0 - L * crate::x::crossing_corners(r, L);
    assert!(v < circles, "{v} vs {circles}");
}

/// The user's case (`two_pillars`' free block) at 10.01 under Sample, SolidCraft's default:
/// `A ∩ B`, its lens a sliver 0.02 wide whose depth is below the resolution (the G2 section
/// leaves its foot with zero curvature). The volume is the circles' to the lens's sliver:
/// within `l * 0.02 * 1e-5` of [`crate::x::crossing_corners`]'s. (Under Prove the
/// intersection of the two nets there is refused `ThinWall` or slow: PF5202's hand-back.)
#[test]
fn the_g2_pair_just_past_the_full_round_builds_under_sample() {
    let r = 10.01;
    let got =
        round_under(&[FRONT, BACK], r, G2, Proofs::Sample).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(got.done.body.faces().count(), 7);
    let v = sound_volume(&got);
    let circles = L * L * L - L * crate::x::crossing_corners(r, L);
    assert!((v - circles).abs() < L * 0.02 * 1e-5, "{v} vs {circles}");
}
