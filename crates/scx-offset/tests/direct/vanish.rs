// Written for solidcorex. Apache-2.0.
use super::*;

fn sloped(face: &scx_brep::Face<'_>) -> bool {
    let Surface::Plane(plane) = face.surface() else {
        return false;
    };
    let vertical = plane.frame().z().as_vec().z.abs();
    vertical > 0.1 && vertical < 0.99
}

#[test]
fn parallel_motion_reaches_the_sharp_edge_and_stops_there() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    for (second, both) in [(2., false), (4., false), (2., true)] {
        let edges = b
            .face(lid)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                let y = e.start().point().y;
                (e.end().point().y - y).abs() < 1e-8 && (both || y < 0.)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let size = if second == 2. {
            scx_blend::Chamfer::Equal(mm(2.))
        } else {
            scx_blend::Chamfer::Distances {
                along: lid,
                first: mm(2.),
                second: mm(second),
            }
        };
        let cut = scx_blend::blend(
            &b,
            &[BlendAsk {
                edges,
                size: Size::Chamfer(size),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let ids: Vec<_> = cut.faces().filter(sloped).map(scx_brep::Face::id).collect();
        assert_eq!(ids.len(), if both { 2 } else { 1 });
        let h = 2. * second / (4. + second * second).sqrt();
        let plan = direct::prepare(&cut, &ids, cx).unwrap();
        for factor in [-0.5, 0.5, 1., 1.001, 2., 0.25] {
            let by = Motion::Offset(mm(factor * h));
            let out = plan
                .apply(by, cx)
                .unwrap_or_else(|e| panic!("{second} {both} {factor} {e:?}"));
            let remaining = (1. - factor).max(0.);
            let want = 8000. - 20. * second * (if both { 2. } else { 1. }) * remaining * remaining;
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            assert_eq!(
                out.body.faces().len(),
                if factor >= 1. { 6 } else { cut.faces().len() }
            );
            for &id in &ids {
                assert_eq!(out.changes.faces.kept(id).is_empty(), factor >= 1.);
            }
        }
    }
}

#[test]
fn the_end_of_a_triangular_frustum_can_reach_its_apex() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let p = Point3::new;
    let b = scx_make::polyhedron(
        &[
            p(0., 0., 0.),
            p(10., 0., 0.),
            p(0., 10., 0.),
            p(0., 0., 6.),
            p(4., 0., 6.),
            p(0., 4., 6.),
        ],
        &[
            vec![0, 2, 1],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ],
        cx,
    )
    .unwrap()
    .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    for dz in [4., 5.] {
        let target = b
            .face(lid)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(Vec3::Z * dz))
            .unwrap()
            .0;
        for out in [
            direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx).unwrap(),
            direct::replace_faces(&b, &[(lid, target)], cx).unwrap(),
        ] {
            assert_eq!(out.body.faces().len(), 4);
            assert!((valid(&out.body, cx) - 500. / 3.).abs() < 1e-7);
        }
    }
}

#[test]
fn the_rail_can_end_on_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let slab = scx_make::block(&frame(-10., -11., -9.), [mm(20.), mm(22.), mm(18.)], cx)
        .unwrap()
        .body;
    let post = scx_make::cylinder(&frame(-11., 3., -1.5), mm(7.), mm(13.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x + 10.).abs() < 1e-8 && (p.z - 9.).abs() < 1e-8 && p.y > 9.
            })
        })
        .unwrap()
        .id();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = b.faces().find(sloped).unwrap().id();
    for delta in [0.5, std::f64::consts::FRAC_1_SQRT_2, 0.9] {
        let out = direct::move_faces(&b, &[id], Motion::Offset(mm(delta)), cx).unwrap();
        let volume = valid(&out.body, cx);
        if delta < 0.7 {
            assert!(volume < valid(&stock, cx));
        } else {
            assert_eq!(out.body.faces().len(), stock.faces().len());
            assert!((volume - valid(&stock, cx)).abs() < 1e-7);
        }
    }
}

#[test]
fn polygonal_caps_converge_without_a_diagonal() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for sides in [4usize, 5, 6, 9, 16] {
        let n = f64::from(u32::try_from(sides).unwrap());
        let tau = std::f64::consts::TAU;
        let mut pts = vec![];
        for z in [0., 6.] {
            for i in 0..sides {
                let t = tau * f64::from(u32::try_from(i).unwrap()) / n;
                let w = 10. - z;
                pts.push(Point3::new(
                    0.25 * z + w * scx_num::fmath::cos(t),
                    w * scx_num::fmath::sin(t),
                    z,
                ));
            }
        }
        let mut rings: Vec<Vec<_>> = vec![(0..sides).rev().collect(), (sides..2 * sides).collect()];
        for i in 0..sides {
            let j = (i + 1) % sides;
            rings.push(vec![i, j, j + sides, i + sides]);
        }
        let b = scx_make::polyhedron(&pts, &rings, cx).unwrap().body;
        let lid = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z > 5.))
            .unwrap()
            .id();
        let area = 50. * n * scx_num::fmath::sin(tau / n);
        for dz in [3., 4., 5.] {
            let out = direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx)
                .unwrap_or_else(|e| panic!("{sides} {dz} {e:?}"));
            let h = (4. - dz).max(0.);
            let want = area * (10. - h * h * h / 100.) / 3.;
            assert_eq!(out.body.faces().len(), sides + 1 + usize::from(h > 0.));
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
        }
    }
}

#[test]
fn the_rail_can_run_along_a_cylinder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let slab = scx_make::block(&frame(-11., -11.5, -9.5), [mm(22.), mm(23.), mm(19.)], cx)
        .unwrap()
        .body;
    let post = scx_make::cylinder(&frame(-1., 1., -8.1), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    for sign in [-1., 1.] {
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.y - 11.5).abs() < 1e-8 && sign * (p.x + 1.) > 0.
                })
            })
            .unwrap();
        let corner = edge.start().point();
        let b = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let (id, distance) = b
            .faces()
            .find_map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return None;
                };
                let n = p.frame().z().as_vec();
                (n.x.abs() > 0.1 && n.y.abs() > 0.1)
                    .then(|| (f.id(), (corner - p.frame().origin()).dot(n).abs()))
            })
            .unwrap();
        // A reflection flips both the face side and cylinder sense.
        // The physical radial normal must still point out of the stock.
        let mut draft = b.edit();
        draft
            .transform(&Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap(), &d)
            .unwrap();
        let reflected = draft.finish(&d).unwrap().0;
        for b in [&b, &reflected] {
            let plan = direct::prepare(b, &[id], cx).unwrap();
            for factor in [-1., 0.5, 1., 1.001, 5.] {
                let out = plan
                    .apply(Motion::Offset(mm(factor * distance)), cx)
                    .unwrap_or_else(|e| panic!("{sign} {factor} {e:?}"));
                let v = valid(&out.body, cx);
                if factor < 1. {
                    assert!(v < volume - 1e-4);
                    assert_eq!(out.body.faces().len(), b.faces().len());
                } else {
                    assert!((v - volume).abs() < 1e-7);
                    assert_eq!(out.body.faces().len(), stock.faces().len());
                    assert!(
                        out.body
                            .edges()
                            .any(|e| [e.start(), e.end()].iter().all(|v| {
                                let p = v.point();
                                (p.x - corner.x).abs() < 1e-8 && (p.y - corner.y).abs() < 1e-8
                            }))
                    );
                }
            }
        }
    }
}

#[test]
fn the_end_of_a_bevel_can_retract_into_a_notch() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    for angle in [0_f64, 0.06] {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let x = Vec3::new(c, 0., s);
        let z = Vec3::new(-s, 0., c);
        let base = Point3::new(9., 2., 0.) - x * 6.5 - z * 12.;
        let cutter = Frame::new(base, z, x).unwrap();
        let tool = scx_make::block(&cutter, [mm(13.), mm(12.), mm(24.)], cx)
            .unwrap()
            .body;
        let stock = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let v = valid(&stock, cx);
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.z + 10.).abs() < 1e-8 && p.y > 1.99 && p.x > 1. && p.x < 4.
                })
            })
            .unwrap();
        let cut = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
        .compact()
        .0;
        let id = cut.faces().find(sloped).unwrap().id();
        for by in [0.5, 0.9] {
            let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
            let got = valid(&out.body, cx);
            if by < 0.7 {
                assert!(got < v - 1e-3);
            } else {
                assert!((got - v).abs() < 1e-7);
                assert_eq!(out.body.faces().len(), stock.faces().len());
            }
        }
    }
}

#[test]
fn closing_a_bevel_preserves_an_oblique_sphere_trim() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(&frame(-11., -12., -10.25), [mm(22.), mm(24.), mm(20.5)], cx)
        .unwrap()
        .body;
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let frame = Frame::new(
        Point3::new(6., 5., 8.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, mm(7.), cx).unwrap().body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.z - 10.25).abs() < 1e-8 && (p.x + 11.).abs() < 1e-8
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = cut.faces().find(sloped).unwrap().id();
    let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(0.9)), cx).unwrap();
    assert!((valid(&out.body, cx) - volume).abs() < 1e-6);
    assert_eq!(out.body.faces().len(), stock.faces().len());
}

#[test]
fn a_bevel_ending_on_a_sphere_keeps_the_other_planar_component() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(
        &frame(-11.5, -11.125, -9.75),
        [mm(23.), mm(22.25), mm(19.5)],
        cx,
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let volume = valid(&stock, cx);
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.z - 9.75).abs() < 1e-8 && (p.x - 11.5).abs() < 1e-8 && p.y > 8.
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = cut.faces().find(sloped).unwrap().id();
    for by in [0.5, std::f64::consts::FRAC_1_SQRT_2, 0.9] {
        let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
        let v = valid(&out.body, cx);
        if by < 0.7 {
            assert!(v < volume - 1e-3);
            assert_eq!(out.body.faces().len(), cut.faces().len());
        } else {
            assert!((v - volume).abs() < 1e-6);
            assert_eq!(out.body.faces().len(), stock.faces().len());
            assert_eq!(out.body.faces().filter(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z.abs()>0.999 && (p.frame().origin().z-9.75).abs()<1e-8)).count(),2);
        }
    }
}
