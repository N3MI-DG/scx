// Written for solidcorex.
use super::*;
use crate::{corner, mesh, norm, sub};
use scx_field::{BoxField, Sphere};

const DOMAIN: Aabb = Aabb {
    min: [-1.5; 3],
    max: [1.5; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 0.36,
    max_cells: 20_000,
};
const ADAPT: Coarsening = Coarsening {
    max_displacement: Length::from_mm(0.53),
    levels: 2,
    min_cosine: 0.9,
    refinement_queries: 0,
};
const BLOCK: BoxField = BoxField {
    center: [0.; 3],
    half: [0.8, 0.6, 0.4],
};
const BALL: Sphere = Sphere {
    center: [0.; 3],
    radius: 1.,
};

#[test]
fn flat_regions_coarsen_while_corners_survive() -> Result<(), MeshError> {
    let fine = mesh(&BLOCK, DOMAIN, SETTINGS)?;
    let adapted = mesh_adaptive(
        &BLOCK,
        DOMAIN,
        SETTINGS,
        ADAPT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    let m = adapted.mesh();
    eprintln!(
        "block triangles {} -> {}, displacement <= {} mm",
        fine.triangles.len(),
        m.triangles.len(),
        adapted.displacement_bound().mm()
    );
    assert!(m.is_closed_preview());
    assert_eq!(adapted.original_triangles(), fine.triangles.len());
    assert!(m.triangles.len() * 4 < fine.triangles.len() * 3);
    assert!(adapted.displacement_bound().mm() > 0.);
    assert!(adapted.displacement_bound().mm() <= ADAPT.max_displacement.mm());
    let shells = m.shell_orientations(usize::MAX)?;
    assert!(matches!(shells.as_slice(),[shell] if shell.outward));
    for i in 0..8 {
        let p = corner(
            i,
            Aabb {
                min: BLOCK.half.map(|x| -x),
                max: BLOCK.half,
            },
        );
        assert!(m.vertices.iter().any(|&v| norm(sub(v, p)) < 0.0001));
    }
    for &v in &fine.vertices {
        assert!(
            m.vertices
                .iter()
                .any(|&p| norm(sub(p, v)) <= adapted.displacement_bound().mm())
        );
    }
    Ok(())
}

#[test]
fn sphere_remains_closed_and_oriented() -> Result<(), MeshError> {
    let out = mesh_adaptive(
        &BALL,
        DOMAIN,
        SETTINGS,
        ADAPT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    let m = out.mesh();
    eprintln!(
        "sphere triangles {} -> {}, displacement <= {} mm",
        out.original_triangles(),
        m.triangles.len(),
        out.displacement_bound().mm()
    );
    assert!(m.triangles.len() < out.original_triangles());
    assert!(m.is_closed_preview());
    assert_eq!(m.triangles.len() + 4, 2 * m.vertices.len());
    for &face in &m.triangles {
        let [a, b, c] = m.triangle(face)?;
        let [x, y, z] = sub(b, a);
        let [u, v, w] = sub(c, a);
        assert!(a[0] * (y * w - z * v) + a[1] * (z * u - x * w) + a[2] * (x * v - y * u) > 0.);
    }
    Ok(())
}

#[test]
fn cutoff_and_cancellation_are_deterministic() -> Result<(), MeshError> {
    let stop = Stop::new();
    let run = |b: &mut Budget| mesh_adaptive(&BLOCK, DOMAIN, SETTINGS, ADAPT, b, &stop);
    let mut used = Budget::unlimited();
    let first = run(&mut used)?;
    let mut exact = Budget::new(used.used());
    let second = run(&mut exact)?;
    assert_eq!(exact.remaining(), 0);
    assert_eq!(first.mesh().vertices, second.mesh().vertices);
    assert_eq!(first.mesh().triangles, second.mesh().triangles);
    let mut short = Budget::new(used.used() - 1);
    assert!(matches!(
        run(&mut short),
        Err(MeshError::Field(Error::Limit))
    ));
    assert_eq!(short.used(), used.used());
    stop.set();
    assert!(matches!(
        run(&mut exact),
        Err(MeshError::Field(Error::Cancelled))
    ));
    assert_eq!(exact.used(), used.used());
    Ok(())
}

#[test]
fn unresolved_or_invalid_never_returns_a_simplification() {
    let hidden = Sphere {
        center: [0.08; 3],
        radius: 0.02,
    };
    let run = |options| {
        mesh_adaptive(
            &hidden,
            DOMAIN,
            SETTINGS,
            options,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(run(ADAPT), Err(MeshError::Field(Error::Unknown))));
    assert!(matches!(
        run(Coarsening {
            levels: 31,
            ..ADAPT
        }),
        Err(MeshError::InvalidInput)
    ));
    assert!(matches!(
        run(Coarsening {
            max_displacement: Length::from_mm(f64::NAN),
            ..ADAPT
        }),
        Err(MeshError::InvalidInput)
    ));
}

#[test]
fn directed_distances_cover_original_leaf_and_mesh_motion() -> Result<(), MeshError> {
    let mut work = Budget::new(10_000_000);
    let out =
        crate::mesh_adaptive_with_bounds(&BALL, DOMAIN, SETTINGS, ADAPT, &mut work, &Stop::new())?;
    assert!(out.mesh().is_closed_preview());
    assert!(out.surface_to_mesh_bound() <= SETTINGS.tolerance + ADAPT.max_displacement.mm());
    assert_eq!(
        out.mesh_to_surface_bound(),
        out.mesh().surface_distance_bound(&BALL)?
    );
    for &p in &out.mesh().vertices {
        assert!((norm(p) - 1.).abs() <= out.mesh_to_surface_bound());
    }
    for point in [[1., 0., 0.], [0., -1., 0.], [0., 0., 1.]] {
        assert!(
            out.mesh()
                .vertices
                .iter()
                .any(|&p| norm(sub(p, point)) <= out.surface_to_mesh_bound())
        );
    }
    eprintln!(
        "sphere bounds mesh to field {} mm, field to mesh {} mm, units {}",
        out.mesh_to_surface_bound(),
        out.surface_to_mesh_bound(),
        work.used()
    );
    Ok(())
}
