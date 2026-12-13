// Written for solidcorex. Apache-2.0.
//! Two faces on one NURBS surface, read by the full check's coincident rule over their common
//! uv box (scx-check `cross.rs` module doc, "One NURBS surface"; rows PF3097 and its review):
//! faces that only share an edge are clean, faces overlapping past the allowance cross, an
//! overlap under it is a touch, a reparameterized copy of the surface is not taken as the same
//! surface, and on a closed surface the boxes are met across the seam.

use super::*;

use scx_check::{Finding, Undecided};

/// The two-face sheets' check: its findings and undecided pairs.
fn checked(text: &str, what: &str) -> scx_check::Findings {
    let imp = read_text(text);
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = &imp.built[0];
    assert_eq!(b.body.faces().count(), 2, "{what}");
    run(|cx| scx_check::check(&b.body, cx, Scope::Full)).unwrap()
}

fn crosses(r: &scx_check::Findings) -> bool {
    r.list
        .iter()
        .any(|f| matches!(f, Finding::FacesCross { .. }))
}

fn touches(r: &scx_check::Findings) -> bool {
    r.list
        .iter()
        .any(|f| matches!(f, Finding::ShellsTouch { .. }))
}

/// How the second lid face's surface is written.
#[derive(Clone, Copy, Debug)]
enum Lid {
    /// The first face's surface entity.
    Same,
    /// A second entity, the same surface.
    Copy,
    /// A second entity, the same surface with `u` reversed (another parameterization).
    ReversedU,
}

/// The lid of `split_top_block`: a biquadratic-by-linear B-spline over 100 x 50 mm, height
/// 10 + 0.003 x^2.
fn lid_surface(w: &mut Synthetic, kind: Lid) -> u64 {
    let (l, wd, h, c) = (100.0_f64, 50.0_f64, 10.0_f64, 0.003_f64);
    let top = |x: f64| h + c * x * x;
    let mut net = vec![
        [0.0, 0.0, h],
        [0.0, wd, h],
        [l / 2.0, 0.0, h],
        [l / 2.0, wd, h],
        [l, 0.0, top(l)],
        [l, wd, top(l)],
    ];
    if let Lid::ReversedU = kind {
        net = vec![net[4], net[5], net[2], net[3], net[0], net[1]];
    }
    let n: Vec<u64> = net.iter().map(|p| w.point(*p)).collect();
    w.add(format_args!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#{},#{}),(#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        n[0], n[1], n[2], n[3], n[4], n[5]
    ))
}

/// Two faces of the lid, split by a wavy cubic edge of 64 poles on it (y = 25 + 10 sin(4 pi x /
/// 100)): face A below the edge, face B above the edge moved by `-d` in y. With `d` 0 they share
/// the edge in one shell (B's face written against its surface, its loop reversed, with
/// `flip`); with `d > 0` they overlap in a band `d` wide and lie in two shells.
fn two_lids(d: f64, kind: Lid, flip: bool) -> String {
    let poles = 64;
    let mut w = Synthetic::default();
    let (l, wd, h, c) = (100.0_f64, 50.0_f64, 10.0_f64, 0.003_f64);
    let top = |x: f64| h + c * x * x;
    let spans = poles - 3;
    let knot = |i: usize| l * (i.saturating_sub(3).min(spans)) as f64 / spans as f64;
    // The control points of the cubic interpolating quadratic-in-x heights exactly on the lid.
    let wavy = |off: f64| -> Vec<[f64; 3]> {
        (0..poles)
            .map(|i| {
                let (a, b, k) = (knot(i + 1), knot(i + 2), knot(i + 3));
                let (x, x2) = ((a + b + k) / 3.0, (a * b + a * k + b * k) / 3.0);
                [
                    x,
                    25.0 + off + 10.0 * (2.0 * std::f64::consts::TAU * x / l).det_sin(),
                    h + c * x2,
                ]
            })
            .collect()
    };
    let (w0, w1) = (wavy(0.0), wavy(-d));
    let pts = [
        [0.0, 0.0, top(0.0)],
        [l, 0.0, top(l)],
        [l, wd, top(l)],
        [0.0, wd, top(0.0)],
        [0.0, w0[0][1], top(0.0)],
        [l, w0[poles - 1][1], top(l)],
        [0.0, w1[0][1], top(0.0)],
        [l, w1[poles - 1][1], top(l)],
    ];
    let v: Vec<(u64, [f64; 3])> = pts.iter().map(|p| (w.vertex(*p), *p)).collect();
    let [a, b, cc, dd, p, q, p2, q2] = [v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]];
    let bq = w.line_edge(b, q);
    let pa = w.line_edge(p, a);
    let parabola = |s: &mut Synthetic, (va, pa): (u64, [f64; 3]), (vb, _): (u64, [f64; 3])| {
        let y = pa[1];
        let curve = s.spline_of_degree(&[[0.0, y, h], [l / 2.0, y, h], [l, y, top(l)]], 2);
        s.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"))
    };
    let (ab, dc) = (parabola(&mut w, a, b), parabola(&mut w, dd, cc));
    let c0 = w.spline_of_degree(&w0, 3);
    let pq = w.add(format_args!("EDGE_CURVE('',#{},#{},#{c0},.T.)", p.0, q.0));
    let s_a = lid_surface(&mut w, Lid::Same);
    let s_b = match kind {
        Lid::Same => s_a,
        k => lid_surface(&mut w, k),
    };
    let fa = w.face(&[(bq, true), (pq, false), (pa, true), (ab, true)], s_a);
    let item = if d == 0.0 {
        let (qc, dp) = (w.line_edge(q, cc), w.line_edge(dd, p));
        let fb = if flip {
            let uses = [(dc, true), (qc, false), (pq, false), (dp, false)];
            reversed_face(&mut w, &uses, s_b)
        } else {
            w.face(&[(dp, true), (pq, true), (qc, true), (dc, false)], s_b)
        };
        let sh = w.add(format_args!("OPEN_SHELL('',(#{fa},#{fb}))"));
        w.add(format_args!(
            "SHELL_BASED_SURFACE_MODEL('two lids',(#{sh}))"
        ))
    } else {
        let (q2c, dp2) = (w.line_edge(q2, cc), w.line_edge(dd, p2));
        let c1 = w.spline_of_degree(&w1, 3);
        let pq2 = w.add(format_args!("EDGE_CURVE('',#{},#{},#{c1},.T.)", p2.0, q2.0));
        let fb = w.face(&[(dp2, true), (pq2, true), (q2c, true), (dc, false)], s_b);
        two_shells(&mut w, fa, fb)
    };
    w.file(&[item])
}

/// A face over `uses` written against its surface (`.F.`).
fn reversed_face(w: &mut Synthetic, uses: &[(u64, bool)], surface: u64) -> u64 {
    let oes: Vec<String> = uses
        .iter()
        .map(|(e, f)| {
            let f = if *f { ".T." } else { ".F." };
            format!("#{}", w.add(format_args!("ORIENTED_EDGE('',*,*,#{e},{f})")))
        })
        .collect();
    let lp = w.add(format_args!("EDGE_LOOP('',({}))", oes.join(",")));
    let bd = w.add(format_args!("FACE_OUTER_BOUND('',#{lp},.T.)"));
    w.add(format_args!("ADVANCED_FACE('',(#{bd}),#{surface},.F.)"))
}

fn two_shells(w: &mut Synthetic, fa: u64, fb: u64) -> u64 {
    let s1 = w.add(format_args!("OPEN_SHELL('',(#{fa}))"));
    let s2 = w.add(format_args!("OPEN_SHELL('',(#{fb}))"));
    w.add(format_args!(
        "SHELL_BASED_SURFACE_MODEL('two faces',(#{s1},#{s2}))"
    ))
}

/// Two halves of the lid sharing the wavy edge are clean, whether the second is on the same
/// surface entity, on an identical second entity, or written against its surface with its loop
/// reversed.
#[test]
fn two_faces_of_one_nurbs_lid_sharing_only_their_split_edge_are_clean() {
    for (kind, flip) in [(Lid::Same, false), (Lid::Copy, false), (Lid::Same, true)] {
        let what = format!("{kind:?} flip {flip}");
        let r = checked(&two_lids(0.0, kind, flip), &what);
        assert!(r.is_clean(), "{what}: {:?} {:?}", r.list, r.undecided);
    }
}

/// Two faces of the lid overlapping in a band 1e-2 mm wide (two shells, no shared edge) cross,
/// on the same surface entity and on an identical second one.
#[test]
fn two_faces_of_one_nurbs_lid_overlapping_past_the_allowance_cross() {
    for kind in [Lid::Same, Lid::Copy] {
        let r = checked(&two_lids(1e-2, kind, false), &format!("{kind:?}"));
        assert!(crosses(&r), "{kind:?}: {:?} {:?}", r.list, r.undecided);
        assert!(r.undecided.is_empty(), "{kind:?}: {:?}", r.undecided);
    }
}

/// An overlap under the allowance (1e-7 mm) is where the shells touch, not a crossing.
#[test]
fn two_faces_of_one_nurbs_lid_overlapping_under_the_allowance_touch() {
    let r = checked(&two_lids(1e-7, Lid::Same, false), "1e-7");
    assert!(!crosses(&r), "{:?}", r.list);
    assert!(touches(&r), "{:?} {:?}", r.list, r.undecided);
    assert!(r.undecided.is_empty(), "{:?}", r.undecided);
}

/// A copy of the lid with `u` reversed is another parameterization of the same points, not an
/// equal surface: the pair is not read by the one-surface rule, and is left to the general
/// intersector (which refuses it, as before the rule).
#[test]
fn a_u_reversed_copy_of_the_lid_is_not_taken_as_one_surface() {
    let r = checked(&two_lids(1e-2, Lid::ReversedU, false), "reversed");
    assert!(
        r.undecided
            .iter()
            .any(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{:?} {:?}",
        r.list,
        r.undecided
    );
}

/// A closed rational B-spline wall, radius 10 on the axes and its corner points pushed out to
/// 13 (no cylinder, so it is read as a NURBS surface), z 0..10: `u` periodic over four
/// quarters, each a C0 joint.
const WALL: [(f64, f64, f64); 9] = [
    (1.0, 0.0, 1.0),
    (1.3, 1.3, std::f64::consts::FRAC_1_SQRT_2),
    (0.0, 1.0, 1.0),
    (-1.3, 1.3, std::f64::consts::FRAC_1_SQRT_2),
    (-1.0, 0.0, 1.0),
    (-1.3, -1.3, std::f64::consts::FRAC_1_SQRT_2),
    (0.0, -1.0, 1.0),
    (1.3, -1.3, std::f64::consts::FRAC_1_SQRT_2),
    (1.0, 0.0, 1.0),
];

fn wall_at(i: usize, z: f64) -> [f64; 3] {
    let (x, y, _) = WALL[i % 8];
    [10.0 * x, 10.0 * y, z]
}

fn wall_surface(w: &mut Synthetic) -> u64 {
    let mut rows = Vec::new();
    let mut wts = Vec::new();
    for (i, (_, _, wt)) in WALL.iter().enumerate() {
        let p0 = w.point(wall_at(i, 0.0));
        let p1 = w.point(wall_at(i, 10.0));
        rows.push(format!("(#{p0},#{p1})"));
        wts.push(format!("({wt:.17},{wt:.17})"));
    }
    w.add(format_args!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.T.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,0.25,0.5,0.75,1.),(0.,1.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        wts.join(",")
    ))
}

/// The wall's ring at height `z` over `quarters` quarters from control index `i0` (even).
fn wall_arc(w: &mut Synthetic, i0: usize, quarters: usize, z: f64) -> u64 {
    let n = 2 * quarters + 1;
    let ps: Vec<String> = (0..n)
        .map(|j| format!("#{}", w.point(wall_at(i0 + j, z))))
        .collect();
    let ws: Vec<String> = (0..n)
        .map(|j| format!("{:.17}", WALL[(i0 + j) % 8].2))
        .collect();
    let mults: Vec<String> = (0..=quarters)
        .map(|k| if k == 0 || k == quarters { "3" } else { "2" }.to_string())
        .collect();
    let knots: Vec<String> = (0..=quarters).map(|k| format!("{k}.")).collect();
    w.add(format_args!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({}),({}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
        ps.join(","),
        mults.join(","),
        knots.join(","),
        ws.join(",")
    ))
}

/// A wall's corner vertices at control index `i` (bottom, top) and the line between them.
struct Side {
    bottom: (u64, [f64; 3]),
    top: (u64, [f64; 3]),
    edge: u64,
}

fn wall_side(w: &mut Synthetic, i: usize) -> Side {
    let (b, t) = (wall_at(i, 0.0), wall_at(i, 10.0));
    let bottom = (w.vertex(b), b);
    let top = (w.vertex(t), t);
    let edge = w.line_edge(bottom, top);
    Side { bottom, top, edge }
}

/// The wall's face from control index `i0` over `quarters` quarters, between its sides.
fn wall_face(
    w: &mut Synthetic,
    surf: u64,
    i0: usize,
    quarters: usize,
    s0: &Side,
    s1: &Side,
) -> u64 {
    let (cb, ct) = (
        wall_arc(w, i0, quarters, 0.0),
        wall_arc(w, i0, quarters, 10.0),
    );
    let bottom = w.add(format_args!(
        "EDGE_CURVE('',#{},#{},#{cb},.T.)",
        s0.bottom.0, s1.bottom.0
    ));
    let top = w.add(format_args!(
        "EDGE_CURVE('',#{},#{},#{ct},.T.)",
        s0.top.0, s1.top.0
    ));
    w.face(
        &[
            (bottom, true),
            (s1.edge, true),
            (top, false),
            (s0.edge, false),
        ],
        surf,
    )
}

/// Two faces in two shells on the wall: A from 270 degrees over the seam to 90 (its uv box past
/// the base window, [0.75, 1.25]), B from 0 to 180 ([0, 0.5]). They overlap over a quarter
/// turn, 10 mm high, met only at the lift of B's box by one period.
fn overlapping_wall(a_first: bool) -> String {
    let mut w = Synthetic::default();
    let surf = wall_surface(&mut w);
    let face = |w: &mut Synthetic, i0: usize| {
        let (s0, s1) = (wall_side(w, i0), wall_side(w, i0 + 4));
        wall_face(w, surf, i0, 2, &s0, &s1)
    };
    let (fa, fb) = if a_first {
        (face(&mut w, 6), face(&mut w, 0))
    } else {
        (face(&mut w, 0), face(&mut w, 6))
    };
    let item = two_shells(&mut w, fa, fb);
    w.file(&[item])
}

/// On a closed NURBS wall, two faces overlapping across the seam cross, in either order.
#[test]
fn two_faces_of_one_closed_nurbs_wall_overlapping_across_its_seam_cross() {
    for a_first in [true, false] {
        let r = checked(&overlapping_wall(a_first), &format!("{a_first}"));
        assert!(crosses(&r), "{a_first}: {:?} {:?}", r.list, r.undecided);
        assert!(r.undecided.is_empty(), "{a_first}: {:?}", r.undecided);
    }
}

/// On the wall, a quarter from 270 to 360 degrees ([0.75, 1]) and one from 0 to 90 ([0, 0.25]),
/// sharing the side at the seam in one shell: the boxes meet across the seam along the shared
/// side only, and the pair is clean. (The wall's own C0 joints, where its pushed-out corner
/// points crease it, are reported as the surface's flaws; nothing else is found.)
#[test]
fn two_faces_of_one_closed_nurbs_wall_meeting_at_its_seam_only_are_clean() {
    let mut w = Synthetic::default();
    let surf = wall_surface(&mut w);
    let (s270, s0, s90) = (
        wall_side(&mut w, 6),
        wall_side(&mut w, 8),
        wall_side(&mut w, 2),
    );
    let fa = wall_face(&mut w, surf, 6, 1, &s270, &s0);
    let fb = wall_face(&mut w, surf, 0, 1, &s0, &s90);
    let sh = w.add(format_args!("OPEN_SHELL('',(#{fa},#{fb}))"));
    let item = w.add(format_args!(
        "SHELL_BASED_SURFACE_MODEL('two quarters',(#{sh}))"
    ));
    let r = checked(&w.file(&[item]), "seam");
    assert!(
        r.list
            .iter()
            .all(|f| matches!(f, Finding::SurfaceFlaw { .. })),
        "{:?}",
        r.list
    );
    assert!(r.undecided.is_empty(), "{:?}", r.undecided);
}
