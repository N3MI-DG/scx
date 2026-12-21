// Written for solidcorex.
use super::*;
use scx_field::{Graph, Node, Provider};

fn camera() -> Camera {
    Camera {
        center: Point3::ORIGIN,
        eye: Vec3::Z,
        width: 17,
        height: 11,
        view_width: Length::from_mm(4.),
        depth: Length::from_mm(6.),
        steps: 71,
    }
}
fn plan(nodes: Vec<Node>) -> Result<Evaluator<'static>, Error> {
    Evaluator::new(
        &Graph {
            root: (nodes.len() - 1) as u32,
            nodes,
        },
        None,
    )
}
fn sphere(x: f64) -> Node {
    Node::Sphere {
        center: [x, 0., 0.],
        radius: 1.,
    }
}

#[test]
fn sphere_depth_normal_culling_and_partial_tiles() -> Result<(), Error> {
    let scaled = plan(vec![
        sphere(0.),
        sphere(10.),
        Node::Union(0, 1),
        Node::Constant(1e6),
        Node::Mul(2, 3),
    ])?;
    let view = camera();
    let mut total = Budget::unlimited();
    let pixels = render(&scaled, view, &mut total, &Stop::new())?;
    assert_eq!(pixels.len(), 187);
    let error = view.depth.mm() / f64::from(view.steps) / 1024.;
    for (index, pixel) in pixels.iter().enumerate() {
        let x = ((index % 17) as f64 - 8.) * 4. / 17.;
        let y = (5. - (index / 17) as f64) * 4. / 17.;
        let z2 = 1. - x * x - y * y;
        if z2 < 0. {
            assert_eq!(*pixel, Pixel::NoHit);
            continue;
        }
        let Pixel::Surface {
            depth,
            normal: Some(normal),
        } = pixel
        else {
            return Err(Error::Defect);
        };
        let expected = Vec3::new(x, y, z2.sqrt());
        assert!((depth.mm() - (3. - z2.sqrt())).abs() < error);
        assert!((normal.as_vec() - expected).length() < 2. * error);
    }
    let mut exact = Budget::new(total.used());
    assert_eq!(pixels, render(&scaled, view, &mut exact, &Stop::new())?);
    assert_eq!(exact.remaining(), 0);
    let mut short = Budget::new(total.used() - 1);
    assert_eq!(
        render(&scaled, view, &mut short, &Stop::new()),
        Err(Error::Limit)
    );
    Ok(())
}

#[test]
fn reject_invalid_cancelled_and_oversized_frames() -> Result<(), Error> {
    let e = plan(vec![Node::X])?;
    let mut c = camera();
    let stop = Stop::new();
    let mut b = Budget::unlimited();
    c.eye = Vec3::splat(0.);
    assert_eq!(render(&e, c, &mut b, &stop), Err(Error::Invalid));
    c.eye = Vec3::X;
    c.height = u32::MAX;
    assert_eq!(render(&e, c, &mut b, &stop), Err(Error::Limit));
    stop.set();
    assert_eq!(render(&e, camera(), &mut b, &stop), Err(Error::Cancelled));
    assert_eq!(b.used(), 0);
    Ok(())
}

#[test]
fn clipped_inside_and_unresolved_normal() -> Result<(), Error> {
    let mut c = camera();
    c.width = 1;
    c.height = 1;
    for (value, expected) in [
        (-1., Pixel::Clipped),
        (
            0.,
            Pixel::Surface {
                depth: Length::ZERO,
                normal: None,
            },
        ),
        (1., Pixel::NoHit),
    ] {
        let e = plan(vec![Node::Constant(value)])?;
        assert_eq!(
            render(&e, c, &mut Budget::unlimited(), &Stop::new())?,
            vec![expected]
        );
    }
    Ok(())
}

#[test]
fn provider_errors_abort_without_a_partial_frame() -> Result<(), Error> {
    struct Missing;
    impl Provider for Missing {
        fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
            Err(Error::Missing)
        }
    }
    let e = Evaluator::new(
        &Graph {
            nodes: vec![Node::External { id: 3, revision: 2 }],
            root: 0,
        },
        Some(&Missing),
    )?;
    assert_eq!(
        render(&e, camera(), &mut Budget::unlimited(), &Stop::new()),
        Err(Error::Missing)
    );
    Ok(())
}
