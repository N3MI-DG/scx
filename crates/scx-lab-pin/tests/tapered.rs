// Written for solidcorex. Apache-2.0.
//! `tapered_stadium` (PF5979) built on scx and on the pin side by side: the lab's tapered
//! extrusion maps onto the pin's drafted `extrude`, and both kernels build the design with
//! no sliver; flush bosses the pin splits a cone wall; the design's Fillet1 (PF5990) both
//! kernels build at SolidCraft's volume. Recorded on the pin 64e7045992 (12-20).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_lab::case::Value;
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::{SideBySide, Standing, compare_point};

fn case(at: &[(&str, Value)]) -> SideBySide {
    let path = format!(
        "{}/../scx-lab/cases/tapered_stadium.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap();
    let point: Point = at
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    compare_point(&source, &point, Mode::Sample, Scope::Full, &|| 0.0).unwrap()
}

/// The closed form: the tapered stadium (h 10) and two boss frustums `rise` above it.
fn volume(rise: f64) -> f64 {
    let pi = core::f64::consts::PI;
    let t = scx_num::fmath::tan(5.0 * pi / 180.0);
    let (r0, l, h) = (10.0, 30.0, 10.0);
    let r1 = r0 - h * t;
    let fr = |a: f64, b: f64, h: f64| pi * h / 3.0 * (a * a + a * b + b * b);
    fr(r0, r1, h) + l * h * (r0 + r1) + 2.0 * fr(r1, r1 - rise * t, rise)
}

/// The design (bosses 10 past the top): both kernels build the same 8 faces, 6 planes and 2
/// cones (each side wall one plane tangent to both cones), at the closed-form volume.
#[test]
fn the_design_has_no_sliver_on_either_kernel() {
    let s = case(&[("rise", Value::Num(10.0))]);
    assert_eq!(s.standing, Standing::Agree, "{}", s.json(false).line());
    assert_eq!(s.pin.counts, Some([8, 18, 12]));
    assert_eq!(s.scx.modes[0].counts, Some([8, 18, 12]));
    assert_eq!(s.pin.surfaces, s.scx.modes[0].surfaces);
    assert_eq!(s.pin.surfaces.get("cone"), Some(&2));
    let want = volume(10.0);
    for v in [
        s.scx.modes[0].volume.unwrap().0,
        s.pin.volume.clone().unwrap().unwrap(),
    ] {
        assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
    }
}

/// Flush bosses: the same solid as the stadium alone. scx gives its 6 faces; the pin keeps
/// one cone wall in two (3 cones, 7 faces), the same shape split.
#[test]
fn flush_bosses_the_pin_splits_a_cone_wall() {
    let s = case(&[("rise", Value::Num(0.0))]);
    assert_eq!(
        s.standing,
        Standing::SameShapeSplit,
        "{}",
        s.json(false).line()
    );
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(6));
    assert_eq!(s.pin.counts.map(|c| c[0]), Some(7));
    assert_eq!(s.pin.surfaces.get("cone"), Some(&3));
    let want = volume(0.0);
    assert!((s.scx.modes[0].volume.unwrap().0 - want).abs() <= 1e-9 * want);
}

/// A rectangle drafted along x (lab-ext-1's tapered box pieces): both kernels build the same
/// six planes at the closed-form volume.
#[test]
fn a_drafted_rectangle_agrees_on_both_kernels() {
    let source = r#"
        describe("block", "a rectangle drafted along x");
        let f = frame([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let b = tapered(f, polygon([[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]]), 2.0, 10.0);
        expect(b, #{ check: "clean", faces: 6 });
        show(b);
    "#;
    let s = compare_point(source, &Point::new(), Mode::Sample, Scope::Full, &|| 0.0).unwrap();
    assert_eq!(s.standing, Standing::Agree, "{}", s.json(false).line());
    assert_eq!(s.pin.counts, Some([6, 12, 8]));
    let t = scx_num::fmath::tan(10.0 * core::f64::consts::PI / 180.0);
    let want = 24.0 - t * 7.0 * 4.0 + 4.0 * t * t * 8.0 / 3.0;
    let v = s.pin.volume.clone().unwrap().unwrap();
    assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
}

/// The source design (PF5990): the line 7.46e-5 off the tangent point and Fillet1, r 3 on the
/// y = -R wall's top edge. Both kernels build 9 faces at the volume SolidCraft's pin gives the
/// whole design, 13320.657255 (its 6 decimals); SolidCraft's own body has 11 faces.
#[test]
fn the_designs_fillet1_has_solidcrafts_volume_on_both_kernels() {
    let s = case(&[
        ("rise", Value::Num(10.0)),
        ("offset", Value::Num(7.461_253_125_413_648e-5)),
        ("fillet1", Value::Text("on".into())),
    ]);
    assert_eq!(s.scx.modes[0].counts.map(|c| c[0]), Some(9));
    assert_eq!(s.pin.counts.map(|c| c[0]), Some(9));
    for v in [
        s.scx.modes[0].volume.unwrap().0,
        s.pin.volume.clone().unwrap().unwrap(),
    ] {
        assert!((v - 13_320.657_255).abs() <= 1e-6, "{v}");
    }
}

/// Fillet1 on the input SolidCraft gives it (PF5990): each cone cut in two along its
/// generators from the fillet's end vertex up (`split = cones`, an imprint). On both kernels
/// the round adds exactly one face (no end patches on the cones), at the same volume as
/// on the unsplit body.
#[test]
fn fillet1_on_split_cones_adds_one_face_on_both_kernels() {
    let split = case(&[
        ("rise", Value::Num(10.0)),
        ("split", Value::Text("cones".into())),
    ]);
    let filleted = case(&[
        ("rise", Value::Num(10.0)),
        ("split", Value::Text("cones".into())),
        ("fillet1", Value::Text("on".into())),
    ]);
    let faces = |s: &SideBySide| {
        (
            s.scx.modes[0].counts.map(|c| c[0]),
            s.pin.counts.map(|c| c[0]),
        )
    };
    let (scx, pin) = faces(&split);
    assert_eq!(
        faces(&filleted),
        (scx.map(|n| n + 1), pin.map(|n| n + 1)),
        "{}",
        filleted.json(false).line()
    );
    for v in [
        filleted.scx.modes[0].volume.unwrap().0,
        filleted.pin.volume.clone().unwrap().unwrap(),
    ] {
        assert!((v - 13_320.657_255).abs() <= 1e-6, "{v}");
    }
}

/// PF6036: the bosses' discs in two arcs, as SolidCraft sweeps them (`discs` = `halves`), so
/// each cone is two faces and the round's end vertex has the split edge running up the cone:
/// the input SolidCraft's Fillet1 meets. Both kernels trim the round by each cone and grow
/// the cone piece over what the round bares: 10 + 1 faces, no NURBS. The pin before 54472e42f5
/// built that bared triangle of each cone as a spline face of its own, 13 faces (docs/12
/// `fillet-end-patches-over-a-split-cone`, fixed in the pin at #34862).
#[test]
fn fillet1_on_halved_cones_adds_one_face_and_no_patch_on_both_kernels() {
    let input = case(&[
        ("rise", Value::Num(10.0)),
        ("discs", Value::Text("halves".into())),
    ]);
    let out = case(&[
        ("rise", Value::Num(10.0)),
        ("discs", Value::Text("halves".into())),
        ("fillet1", Value::Text("on".into())),
    ]);
    let line = out.json(false).line();
    assert_eq!(input.scx.modes[0].counts.map(|c| c[0]), Some(10));
    assert_eq!(input.pin.counts.map(|c| c[0]), Some(10));
    assert_eq!(out.scx.modes[0].counts.map(|c| c[0]), Some(11), "{line}");
    assert_eq!(out.scx.modes[0].surfaces.get("nurbs"), None, "{line}");
    assert_eq!(out.pin.counts.map(|c| c[0]), Some(11), "{line}");
    assert_eq!(out.pin.surfaces.get("nurbs"), None, "{line}");
    for v in [
        out.scx.modes[0].volume.unwrap().0,
        out.pin.volume.clone().unwrap().unwrap(),
    ] {
        assert!((v - 13_320.657_255).abs() <= 1e-6, "{v}");
    }
}
