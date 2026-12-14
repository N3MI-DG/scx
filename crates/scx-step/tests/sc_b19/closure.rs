// Written for solidcorex. Apache-2.0.
//! A shell's closure decided from its edges' uses, not from its entity's name (rows PF3605 and
//! PF3606): the pin's `Assembly::finish` reads a surface model's shell (and a solid's) as closed
//! where every edge its faces use has two uses or more (`Assembly::closed`), and a closed shell
//! of a model bounds a region of material of its own (`Kind::Model`). Each case is a hand-written
//! unit cube (or a cube without its top, five faces, `#431` left out), with what the pin
//! (22ba5d37ce, `solidcore_step::topology::read_solids`) reads it as in the test's doc.

use super::*;
use scx_brep::FaceSide;

/// The unit square sheet at z = 5 (one face, `#866`) in open shell `#130`.
fn unit_sheet() -> String {
    let mut t = String::new();
    let corners = [(0, 0), (1, 0), (1, 1), (0, 1)];
    for (i, (x, y)) in corners.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,5.));\n#{}=VERTEX_POINT('',#{});\n",
            800 + i,
            810 + i,
            800 + i
        );
    }
    let mut oes = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        t += &format!(
            "#{}=DIRECTION('',({}.,{}.,0.));\n#{}=VECTOR('',#{},1.);\n",
            820 + 2 * i,
            b.0 - a.0,
            b.1 - a.1,
            821 + 2 * i,
            820 + 2 * i
        );
        t += &format!("#{}=LINE('',#{},#{});\n", 830 + i, 800 + i, 821 + 2 * i);
        t += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n",
            840 + i,
            810 + i,
            810 + (i + 1) % 4,
            830 + i,
            850 + i,
            840 + i
        );
        oes.push(format!("#{}", 850 + i));
    }
    t += &format!(
        "#860=EDGE_LOOP('',({}));\n#861=FACE_OUTER_BOUND('',#860,.T.);\n",
        oes.join(",")
    );
    t += "#862=CARTESIAN_POINT('',(0.,0.,5.));\n#863=DIRECTION('',(0.,0.,1.));\n#864=AXIS2_PLACEMENT_3D('',#862,#863,$);\n#865=PLANE('',#864);\n";
    t += "#866=ADVANCED_FACE('',(#861),#865,.T.);\n#130=OPEN_SHELL('',(#866));\n";
    t
}

/// The unit cube's entities but its shell and solid (faces `#411` to `#511`).
fn cube_faces() -> String {
    let c = cube_entities();
    let at = c.find("#100=CLOSED_SHELL").unwrap();
    c[..at].to_owned()
}

/// [`cube_faces`] with every entity id raised by 1000 and lifted 3 up (faces `#1411` to
/// `#1511`): a second cube clear of the first.
fn second_cube_faces() -> String {
    let mut out = String::new();
    for line in cube_faces().lines() {
        let mut l = String::new();
        let mut rest = line;
        while let Some(i) = rest.find('#') {
            l += &rest[..=i];
            rest = &rest[i + 1..];
            let n = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            let id: u64 = rest[..n].parse().unwrap();
            l += &(id + 1000).to_string();
            rest = &rest[n..];
        }
        l += rest;
        if l.contains("CARTESIAN_POINT") {
            let open = l.rfind(",").unwrap();
            let z: i32 = l[open + 1..].trim_end_matches(".));").parse().unwrap();
            l = format!("{},{}.));", &l[..open], z + 3);
        }
        out += &l;
        out.push('\n');
    }
    out
}

const CUBE: &str = "#411,#431,#451,#471,#491,#511";
const OPEN_BOX: &str = "#411,#451,#471,#491,#511";
const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";

/// A file of `entities` whose representation lists `item`.
fn file(entities: &str, item: &str, rep: &str) -> String {
    format!(
        "{HEAD}{entities}{}#60={rep}('',({item}),#20);\n{TAIL}",
        context(20, MM)
    )
}

fn model(entities: &str) -> String {
    file(entities, "#110", "MANIFOLD_SURFACE_SHAPE_REPRESENTATION")
}

/// Whether a face of `b` has the same shell on both sides (a sheet's face).
fn has_sheet_face(b: &Brep) -> bool {
    b.faces()
        .any(|f| f.record().side(FaceSide::Front) == f.record().side(FaceSide::Back))
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// PF3606: a surface model of one closed shell whose edges close is a solid (the pin: one body,
/// not a sheet, regions [outside, material]).
#[test]
fn a_surface_model_of_a_closed_shell_is_a_solid() {
    let t = model(&format!(
        "{}#100=CLOSED_SHELL('',({CUBE}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100));\n",
        cube_faces()
    ));
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Solid, "closed model");
    assert_eq!(b.body.faces().count(), 6);
    assert!(rel(vol(&b.body), 1.0) < 1e-9);
    sound_solid("closed model", &b.body);
}

/// PF3606: a surface model of two closed shells apart is one solid of two lumps (the pin: one
/// body, a region of material for each shell).
#[test]
fn a_surface_model_of_two_closed_shells_is_one_solid_of_two_lumps() {
    let t = model(&format!(
        "{}{}#100=CLOSED_SHELL('',({CUBE}));\n#1100=CLOSED_SHELL('',({}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100,#1100));\n",
        cube_faces(),
        second_cube_faces(),
        CUBE.replace('#', "#1")
    ));
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Solid, "two closed shells");
    assert_eq!(b.body.faces().count(), 12);
    assert_eq!(solid_regions(&b.body), 2);
    assert!(rel(vol(&b.body), 2.0) < 1e-9);
    sound_solid("two closed shells", &b.body);
}

/// PF3605: a `CLOSED_SHELL` whose edges do not close (a cube without its top) beside an open
/// shell: the pin reads it as an item of its own (`items`) that is a sheet (its edges' uses), so
/// the model is two sheets, five faces and one; it is not refused.
#[test]
fn a_closed_shell_whose_edges_do_not_close_beside_a_sheet_is_a_sheet() {
    let t = model(&format!(
        "{}{}#100=CLOSED_SHELL('',({OPEN_BOX}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100,#130));\n",
        cube_faces(),
        unit_sheet()
    ));
    let imp = read_text(&t);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let got: Vec<(SolidOrSheet, usize)> = imp
        .built
        .iter()
        .map(|b| (b.kind, b.body.faces().count()))
        .collect();
    assert_eq!(got, [(SolidOrSheet::Sheet, 5), (SolidOrSheet::Sheet, 1)]);
    assert!(rel(surface_area(&imp.built[0].body), 5.0) < 1e-9);
    assert!(imp.built.iter().all(|b| solid_regions(&b.body) == 0));
}

/// PF3605: a surface model of one `CLOSED_SHELL` whose edges do not close is one sheet (the
/// pin: one body, a sheet).
#[test]
fn a_surface_model_of_a_closed_shell_left_open_is_a_sheet() {
    let t = model(&format!(
        "{}#100=CLOSED_SHELL('',({OPEN_BOX}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100));\n",
        cube_faces()
    ));
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Sheet, "open box");
    assert_eq!(b.body.faces().count(), 5);
    assert_eq!(solid_regions(&b.body), 0);
}

/// PF3605: an `OPEN_SHELL` whose edges close is closed all the same: a surface model of it is a
/// solid (the pin: one body, not a sheet).
#[test]
fn a_surface_model_of_an_open_shell_that_closes_is_a_solid() {
    let t = model(&format!(
        "{}#100=OPEN_SHELL('',({CUBE}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100));\n",
        cube_faces()
    ));
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Solid, "open-named cube");
    assert!(rel(vol(&b.body), 1.0) < 1e-9);
    sound_solid("open-named cube", &b.body);
}

/// PF3605: a `MANIFOLD_SOLID_BREP` whose outer shell the file names an `OPEN_SHELL` but whose
/// edges close is the solid (the pin reads a solid's shells by their edges' uses too).
#[test]
fn a_solid_on_an_open_shell_that_closes_is_the_solid() {
    let t = file(
        &format!(
            "{}#100=OPEN_SHELL('',({CUBE}));\n#101=MANIFOLD_SOLID_BREP('S',#100);\n",
            cube_faces()
        ),
        "#101",
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
    );
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Solid, "solid on an open shell");
    assert!(rel(vol(&b.body), 1.0) < 1e-9);
    sound_solid("solid on an open shell", &b.body);
}

/// A surface model of a closed shell beside one left open, both written `CLOSED_SHELL`: one
/// body (the pin's `items` splits only a model of both names), its closed shell a region of
/// material and the open box a sheet beside it, as the pin's regions [outside {0, 1},
/// material {0}]. The body has a sheet's faces, so it is not a solid.
#[test]
fn a_closed_shell_beside_one_left_open_bounds_material_beside_a_sheet() {
    let t = model(&format!(
        "{}{}#100=CLOSED_SHELL('',({CUBE}));\n#1100=CLOSED_SHELL('',({}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100,#1100));\n",
        cube_faces(),
        second_cube_faces(),
        OPEN_BOX.replace('#', "#1")
    ));
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Sheet, "cube beside an open box");
    assert_eq!(b.body.faces().count(), 11);
    assert_eq!(solid_regions(&b.body), 1);
    assert!(has_sheet_face(&b.body));
    assert!(rel(vol(&b.body), 1.0) < 1e-9);
}

/// The pin's `a_surface_model_of_open_shells_is_a_sheet` (solidcore-step `topology_tests.rs`):
/// a model of a box left open and a face apart, both `OPEN_SHELL`s, is one sheet of six faces,
/// sixteen edges (eight of one use, the box's rim and the face's sides) and twelve vertices,
/// with no material. Its second half, a model of one closed shell, is
/// [`a_surface_model_of_a_closed_shell_is_a_solid`].
#[test]
fn a_surface_model_of_open_shells_is_a_sheet() {
    let t = model(&format!(
        "{}{}#100=OPEN_SHELL('',({OPEN_BOX}));\n#110=SHELL_BASED_SURFACE_MODEL('M',(#100,#130));\n",
        cube_faces(),
        unit_sheet()
    ));
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Sheet, "open shells");
    let body = &b.body;
    assert_eq!(
        (
            body.faces().count(),
            body.edges().count(),
            body.vertices().count()
        ),
        (6, 16, 12)
    );
    assert_eq!(solid_regions(body), 0);
    assert_eq!(body.edges().filter(|e| e.fins().len() == 1).count(), 8);
}
