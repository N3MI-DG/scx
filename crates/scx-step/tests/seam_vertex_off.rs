// Written for solidcorex. Apache-2.0.
//! A closed face whose seam vertex stands off the seam by more than the zone but within the
//! file's stated accuracy (PF4226): a rod, a frustum, a rod cut by an inclined plane, and a
//! tube in two closed B-spline halves, each side bounded by rims and the seam's ruling, a rim's
//! vertex a hair round from the ruling in a file of 0.01 mm. That rim then runs the hair past
//! the seam in the side's uv while the seam edge's uses end on it, and the face covered the
//! hair twice (`FaceWraps`); the pin reads each whole. The seam edge's uses are tilted onto the
//! rim's ends, their gap (the vertex's standoff) recorded. The files are written here, entity
//! by entity, in the shapes SolidCraft's Stealthchanger parts and spring have (cylinders 21 nm
//! and 3.2 um off, a cone 0.75 um off, a spline tube 0.13 to 0.4 um off).

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_p21::parse;
use scx_step::{BuildError, Built, Note, ReadOptions, SolidOrSheet, build, read};

const R: f64 = 3.2;
const H: f64 = 10.0;

/// The side's kind.
#[derive(Clone, Copy, Debug)]
enum Side {
    /// A cylinder, its top rim a circle.
    Rod,
    /// A cone of half-angle 10 degrees widening upwards, its top rim a circle.
    Frustum,
    /// A cylinder cut at the top by a plane tilted 20 degrees about `y`, its top rim an
    /// ellipse.
    Tilted,
}

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn p3(p: [f64; 3]) -> String {
    format!("({},{},{})", real(p[0]), real(p[1]), real(p[2]))
}

/// The top rim's radius about the axis.
fn top_radius(side: Side) -> f64 {
    match side {
        Side::Rod | Side::Tilted => R,
        Side::Frustum => R + H * 10f64.to_radians().tan(),
    }
}

/// The file: the side, the top rim's vertex `off` mm round from the seam's ruling, in a file
/// of `uncertainty` mm.
fn file(side: Side, off: f64, uncertainty: f64) -> String {
    let rt = top_radius(side);
    let d = off / rt;
    let th = 20f64.to_radians();
    let (surface, top_n, top_x, rim) = match side {
        Side::Rod => (
            format!("CYLINDRICAL_SURFACE('',#4,{})", real(R)),
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            format!("CIRCLE('',#7,{})", real(rt)),
        ),
        Side::Frustum => (
            format!(
                "CONICAL_SURFACE('',#4,{},{})",
                real(R),
                real(10f64.to_radians())
            ),
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            format!("CIRCLE('',#7,{})", real(rt)),
        ),
        Side::Tilted => (
            format!("CYLINDRICAL_SURFACE('',#4,{})", real(R)),
            [th.sin(), 0.0, th.cos()],
            [th.cos(), 0.0, -th.sin()],
            format!("ELLIPSE('',#7,{},{})", real(R / th.cos()), real(R)),
        ),
    };
    // The top rim's point at angle `a` about the axis.
    let top = |a: f64| match side {
        Side::Tilted => [R * a.cos(), R * a.sin(), H - R * a.cos() * th.tan()],
        _ => [rt * a.cos(), rt * a.sin(), H],
    };
    let (s0, v1) = (top(0.0), top(d));
    let l = ((s0[0] - R).powi(2) + s0[1].powi(2) + s0[2].powi(2)).sqrt();
    let ld = [(s0[0] - R) / l, s0[1] / l, s0[2] / l];
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5={surface};
#6=CARTESIAN_POINT('',(0.,0.,{h}));
#7=AXIS2_PLACEMENT_3D('',#6,#40,#41);
#8=PLANE('',#7);
#9=PLANE('',#4);
#10=CIRCLE('',#4,{r});
#11={rim};
#12=CARTESIAN_POINT('',({r},0.,0.));
#13=CARTESIAN_POINT('',{v1});
#14=VERTEX_POINT('',#12);
#15=VERTEX_POINT('',#13);
#16=VECTOR('',#42,1.);
#17=LINE('',#12,#16);
#18=EDGE_CURVE('',#14,#14,#10,.T.);
#19=EDGE_CURVE('',#15,#15,#11,.T.);
#20=EDGE_CURVE('',#14,#15,#17,.T.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#20,.T.);
#23=ORIENTED_EDGE('',*,*,#19,.F.);
#24=ORIENTED_EDGE('',*,*,#20,.F.);
#25=EDGE_LOOP('',(#21,#22,#23,#24));
#26=FACE_OUTER_BOUND('',#25,.T.);
#27=ADVANCED_FACE('',(#26),#5,.T.);
#28=ORIENTED_EDGE('',*,*,#19,.T.);
#29=EDGE_LOOP('',(#28));
#30=FACE_OUTER_BOUND('',#29,.T.);
#31=ADVANCED_FACE('',(#30),#8,.T.);
#32=ORIENTED_EDGE('',*,*,#18,.F.);
#33=EDGE_LOOP('',(#32));
#34=FACE_OUTER_BOUND('',#33,.T.);
#35=ADVANCED_FACE('',(#34),#9,.F.);
#36=CLOSED_SHELL('',(#27,#31,#35));
#37=MANIFOLD_SOLID_BREP('Body1',#36);
#38=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#37),#70);
#40=DIRECTION('',{tn});
#41=DIRECTION('',{tx});
#42=DIRECTION('',{ld});
#70=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#71))GLOBAL_UNIT_ASSIGNED_CONTEXT((#72,#73))REPRESENTATION_CONTEXT('',''));
#71=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({unc}),#72,'','');
#72=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#73=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
ENDSEC;
END-ISO-10303-21;
",
        h = real(H),
        r = real(R),
        v1 = p3(v1),
        tn = p3(top_n),
        tx = p3(top_x),
        ld = p3(ld),
        unc = real(uncertainty),
    )
}

/// The file's one body, built in the default document.
fn try_built(text: &str) -> Result<Built, BuildError> {
    let ex = parse(text).unwrap().exchange;
    let r = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(&ex, &r.bodies[0], &mut cx)
}

fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The closed-form volume: a cylinder's, a frustum's, and the tilted cut's (its plane passes
/// through the axis at `H`, so the wedge it takes off matches the one it adds).
fn true_volume(side: Side) -> f64 {
    match side {
        Side::Rod | Side::Tilted => PI * R * R * H,
        Side::Frustum => {
            let rt = top_radius(side);
            PI * H * (R * R + R * rt + rt * rt) / 3.0
        }
    }
}

/// The tube's radius and each half's height.
const TUBE_R: f64 = 0.25;
const TUBE_H: f64 = 2.0;

/// A straight tube in two halves, each a closed uniform cubic B-spline in `u` (32 spans, its
/// knots at the circle's angles) and a line in `v`, joined at a circle whose vertex stands
/// `off` mm round from both halves' seam rulings, capped by two planes, in a file of
/// `uncertainty` mm: the spring's tube, straightened.
fn tube_file(off: f64, uncertainty: f64) -> String {
    let (r, h, m) = (TUBE_R, TUBE_H, 32usize);
    let th = 2.0 * PI / m as f64;
    // Control points at this radius put the curve through the circle at every knot.
    let rho = r * 6.0 / (4.0 + 2.0 * th.cos());
    let cp: Vec<[f64; 2]> = (0..m + 3)
        .map(|i| {
            let a = (i as f64 - 1.0) * th;
            [rho * a.cos(), rho * a.sin()]
        })
        .collect();
    let knots: Vec<String> = (0..m + 7).map(|k| real((k as f64 - 3.0) * th)).collect();
    let mut ents: Vec<String> = Vec::new();
    let mut e = |s: String| {
        ents.push(s);
        format!("#{}", 100 + ents.len())
    };
    let surf = |e: &mut dyn FnMut(String) -> String, z0: f64, z1: f64| {
        let rows: Vec<String> = cp
            .iter()
            .map(|p| {
                let a = e(format!("CARTESIAN_POINT('',{})", p3([p[0], p[1], z0])));
                let b = e(format!("CARTESIAN_POINT('',{})", p3([p[0], p[1], z1])));
                format!("({a},{b})")
            })
            .collect();
        e(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.T.,.F.,.F.,({}),(2,2),({}),({},{}),.UNSPECIFIED.)",
            rows.join(","),
            vec!["1"; knots.len()].join(","),
            knots.join(","),
            real(z0),
            real(z1)
        ))
    };
    let s0 = surf(&mut e, 0.0, h);
    let s1 = surf(&mut e, h, 2.0 * h);
    let z = e("DIRECTION('',(0.,0.,1.))".into());
    let x = e("DIRECTION('',(1.,0.,0.))".into());
    let mut ax = |zz: f64| {
        let o = e(format!("CARTESIAN_POINT('',{})", p3([0.0, 0.0, zz])));
        e(format!("AXIS2_PLACEMENT_3D('',{o},{z},{x})"))
    };
    let (a0, am, a2) = (ax(0.0), ax(h), ax(2.0 * h));
    let pb = e(format!("PLANE('',{a0})"));
    let pt = e(format!("PLANE('',{a2})"));
    let cb = e(format!("CIRCLE('',{a0},{})", real(r)));
    let cm = e(format!("CIRCLE('',{am},{})", real(r)));
    let ct = e(format!("CIRCLE('',{a2},{})", real(r)));
    let d = off / r;
    let mut vertex = |p: [f64; 3]| {
        let c = e(format!("CARTESIAN_POINT('',{})", p3(p)));
        (c.clone(), e(format!("VERTEX_POINT('',{c})")))
    };
    let (p0, v0) = vertex([r, 0.0, 0.0]);
    let (_, vm) = vertex([r * d.cos(), r * d.sin(), h]);
    let (_, v2) = vertex([r, 0.0, 2.0 * h]);
    let vec = e(format!("VECTOR('',{z},1.)"));
    let l0 = e(format!("LINE('',{p0},{vec})"));
    let p1 = e(format!("CARTESIAN_POINT('',{})", p3([r, 0.0, h])));
    let l1 = e(format!("LINE('',{p1},{vec})"));
    let eb = e(format!("EDGE_CURVE('',{v0},{v0},{cb},.T.)"));
    let em = e(format!("EDGE_CURVE('',{vm},{vm},{cm},.T.)"));
    let et = e(format!("EDGE_CURVE('',{v2},{v2},{ct},.T.)"));
    let e0 = e(format!("EDGE_CURVE('',{v0},{vm},{l0},.T.)"));
    let e1 = e(format!("EDGE_CURVE('',{vm},{v2},{l1},.T.)"));
    let face =
        |e: &mut dyn FnMut(String) -> String, uses: &[(&str, bool)], sf: &str, same: bool| {
            let oes: Vec<String> = uses
                .iter()
                .map(|(edge, s)| {
                    e(format!(
                        "ORIENTED_EDGE('',*,*,{edge},{})",
                        if *s { ".T." } else { ".F." }
                    ))
                })
                .collect();
            let lp = e(format!("EDGE_LOOP('',({}))", oes.join(",")));
            let fb = e(format!("FACE_OUTER_BOUND('',{lp},.T.)"));
            e(format!(
                "ADVANCED_FACE('',({fb}),{sf},{})",
                if same { ".T." } else { ".F." }
            ))
        };
    let f0 = face(
        &mut e,
        &[(&eb, true), (&e0, true), (&em, false), (&e0, false)],
        &s0,
        true,
    );
    let f1 = face(
        &mut e,
        &[(&em, true), (&e1, true), (&et, false), (&e1, false)],
        &s1,
        true,
    );
    let ft = face(&mut e, &[(&et, true)], &pt, true);
    let fb = face(&mut e, &[(&eb, false)], &pb, false);
    let sh = e(format!("CLOSED_SHELL('',({f0},{f1},{ft},{fb}))"));
    let br = e(format!("MANIFOLD_SOLID_BREP('Body1',{sh})"));
    e(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',({br}),#70)"));
    let data: Vec<String> = ents
        .iter()
        .enumerate()
        .map(|(i, s)| format!("#{}={s};", 101 + i))
        .collect();
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
{}
#70=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#71))GLOBAL_UNIT_ASSIGNED_CONTEXT((#72,#73))REPRESENTATION_CONTEXT('',''));
#71=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#72,'','');
#72=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#73=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
ENDSEC;
END-ISO-10303-21;
",
        data.join("\n"),
        real(uncertainty),
    )
}

/// The zone: a standoff within it needs no move.
const ZONE: f64 = 1e-5;

/// Built whole and Full-clean, its volume `truth` within 1e-6 of it, with each of `seams` (a
/// seam edge's entity, on the face's entity) moved onto its rim at both uses and its recorded
/// gap the vertex's standoff (the chord of the hair, certified with no more than the zone's
/// slack).
#[track_caller]
fn imports_with_the_standoff_recorded(
    text: &str,
    faces: usize,
    truth: f64,
    seams: &[(u64, u64)],
    off: f64,
) {
    let b = try_built(text).unwrap_or_else(|e| panic!("{off}: {e} ({})", e.name()));
    assert_eq!(b.kind, SolidOrSheet::Solid);
    assert_eq!(b.body.faces().len(), faces);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    let v = vol(&b);
    assert!((v - truth).abs() <= 1e-6 * truth, "{v} vs {truth}");
    let mut moved: Vec<(u64, u64)> = Vec::new();
    for n in &b.notes {
        if let Note::OntoSeam { face, edge, bound } = n {
            moved.push((*face, *edge));
            let bound = bound.expect("a gap past the zone is recorded");
            assert!(bound >= off && bound <= off + ZONE, "{bound} for {off}");
        }
    }
    let want: Vec<(u64, u64)> = seams.iter().flat_map(|&s| [s, s]).collect();
    assert_eq!(moved, want);
}

#[track_caller]
fn side_imports(side: Side, off: f64) {
    imports_with_the_standoff_recorded(
        &file(side, off, 0.01),
        3,
        true_volume(side),
        &[(27, 20)],
        off,
    );
}

#[test]
fn a_rod_whose_top_vertex_stands_3_2_um_off_its_seam_imports() {
    side_imports(Side::Rod, 3.2e-3);
}

#[test]
fn a_rod_whose_top_vertex_stands_21_nm_off_its_seam_imports() {
    side_imports(Side::Rod, 2.1e-5);
}

#[test]
fn a_frustum_whose_top_vertex_stands_0_75_um_off_its_seam_imports() {
    side_imports(Side::Frustum, 7.5e-4);
}

#[test]
fn a_rod_cut_by_an_inclined_plane_whose_vertex_stands_3_2_um_off_its_seam_imports() {
    side_imports(Side::Tilted, 3.2e-3);
}

/// The tube's section's area, `1/2` the integral of `x dy - y dx` round its 32 cubic spans
/// (each a degree-5 integrand: three-point Gauss is exact).
fn tube_area() -> f64 {
    let (r, m) = (TUBE_R, 32usize);
    let th = 2.0 * PI / m as f64;
    let rho = r * 6.0 / (4.0 + 2.0 * th.cos());
    let p = |i: usize| {
        let a = i as f64 * th;
        [rho * a.cos(), rho * a.sin()]
    };
    let g = [
        (-(0.6f64).sqrt(), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        ((0.6f64).sqrt(), 5.0 / 9.0),
    ];
    let mut area = 0.0;
    for j in 0..m {
        for &(x, w) in &g {
            let t = 0.5 * (x + 1.0);
            let b = [
                (1.0 - t).powi(3) / 6.0,
                (3.0 * t.powi(3) - 6.0 * t * t + 4.0) / 6.0,
                (-3.0 * t.powi(3) + 3.0 * t * t + 3.0 * t + 1.0) / 6.0,
                t.powi(3) / 6.0,
            ];
            let db = [
                -0.5 * (1.0 - t).powi(2),
                1.5 * t * t - 2.0 * t,
                -1.5 * t * t + t + 0.5,
                0.5 * t * t,
            ];
            let (mut q, mut dq) = ([0.0; 2], [0.0; 2]);
            for k in 0..4 {
                let c = p(j + k);
                for c_i in 0..2 {
                    q[c_i] += b[k] * c[c_i];
                    dq[c_i] += db[k] * c[c_i];
                }
            }
            area += 0.5 * w * 0.5 * (q[0] * dq[1] - q[1] * dq[0]);
        }
    }
    area
}

#[test]
fn a_spline_tube_whose_joint_vertex_stands_0_13_to_0_4_um_off_its_seams_imports() {
    let truth = tube_area() * 2.0 * TUBE_H;
    for off in [1.3e-4, 4e-4] {
        imports_with_the_standoff_recorded(
            &tube_file(off, 0.01),
            4,
            truth,
            &[(277, 269), (284, 270)],
            off,
        );
    }
}

/// Within the zone the face already covers its hair once (no move, as on main); past the
/// file's stated accuracy the tilt is not taken, and the face stays refused.
#[test]
fn a_seam_vertex_within_the_zone_stays_and_past_the_accuracy_stays_refused() {
    let b = try_built(&file(Side::Rod, 3.2e-6, 0.01)).unwrap();
    assert!(!b.notes.iter().any(|n| matches!(n, Note::OntoSeam { .. })));
    // 0.02 mm off in a file of 0.01 mm.
    assert!(try_built(&file(Side::Rod, 2e-2, 0.01)).is_err());
    assert!(try_built(&tube_file(2e-2, 0.01)).is_err());
}
