// Written for solidcorex. Apache-2.0.
//! The step cap of one geodesic, which no public call tells from an end that did not settle.

use super::*;

/// Row `PF6493`: a plane strip as a net of degree one whose parameter runs out at `x = 1`: along
/// `x` it is `t / (t + 1)`, `t` from 0 to 1e9. From `x = 0` to `1 - g` the parameter lines bend by
/// `2 ln(1 / g)` in all, so a count of `n` steps takes some `n ln(1 / g) / 2` of them ([`BENDS`]):
/// for `g = 1e-8` about 19200 at 2048, under the cap of 32768, and 38300 at 4096, past
/// it. The first ends at `x = 1 - g`; the second is refused, not ended by one long step.
#[test]
fn a_step_count_that_runs_to_the_cap_is_refused() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = 1e9 + 1.0;
    let far = 1e9 / w;
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 4.0, 0.0],
        [far, 0.0, 0.0],
        [far, 4.0, 0.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap()),
    )
    .unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let d = 1.0 - 1e-8;
    let mut shoot = Shoot::new(&s, &dom, None, d, Side::Left, 1e-6, &mut budget, &stop);
    let (start, _, _) = shoot
        .leaving_point(Point3::new(0.0, 2.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
        .unwrap();
    let (end, _, stopped) = shoot.integrate_over(start, 2048, d).unwrap();
    assert_eq!(stopped, None);
    assert!((s.point(end).x - d).abs() <= 1e-9, "{end:?}");
    assert_eq!(
        shoot.integrate_over(start, 4096, d).unwrap_err(),
        GeodesicOffsetError::NotSettled
    );
}
