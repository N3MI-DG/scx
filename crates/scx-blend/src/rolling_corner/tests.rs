// Written for solidcorex. Apache-2.0.
//! The rolling-ball corner's geometry against closed forms and against an independent
//! distance to the fitting set `C` (the truth of "rolling ball": a point bounds the result
//! exactly where its distance to `C` is `r`, and lies inside the balls where it is less).

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, SQRT_2};

use super::*;

fn sq(x: f64) -> f64 {
    x * x
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `three_square`'s corner (vertex (25, 25, 20), edges along -x, +y, +z) and the same turned
/// about a skew axis and moved, so no result leans on the world axes.
fn corners(r: f64) -> [RollingCorner; 2] {
    let square = RollingCorner::new(
        Point3::new(25.0, 25.0, 20.0),
        [
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        mm(r),
    )
    .unwrap();
    // a rotation by its unit quaternion (1, 2, 3, 4)/sqrt30: exact enough to 1e-15
    let (w, x, y, z) = (1.0, 2.0, 3.0, 4.0);
    let q = 30.0_f64;
    let rot = |v: Vec3| {
        let m = [
            [
                w * w + x * x - y * y - z * z,
                2.0 * (x * y - w * z),
                2.0 * (x * z + w * y),
            ],
            [
                2.0 * (x * y + w * z),
                w * w - x * x + y * y - z * z,
                2.0 * (y * z - w * x),
            ],
            [
                2.0 * (x * z - w * y),
                2.0 * (y * z + w * x),
                w * w - x * x - y * y + z * z,
            ],
        ];
        let row = |i: usize| (m[i][0] * v.x + m[i][1] * v.y + m[i][2] * v.z) / q;
        Vec3::new(row(0), row(1), row(2))
    };
    let turned = RollingCorner::new(
        Point3::new(-3.0, 7.5, 11.0),
        [
            rot(Vec3::new(1.0, 0.0, 0.0)),
            rot(Vec3::new(0.0, 1.0, 0.0)),
            rot(Vec3::new(0.0, 0.0, 1.0)),
        ],
        mm(r),
    )
    .unwrap();
    [square, turned]
}

/// `p`'s coordinates in the corner's frame.
fn s_of(c: &RollingCorner, p: Point3) -> [f64; 3] {
    let d = p - c.at;
    let [a, b, e] = c.axes;
    [d.dot(a), d.dot(b), d.dot(e)]
}

/// The distance from `s` (frame coordinates) to `C` for radius `r`: written from the
/// definition, apart from the module (the corner-ball-1 tally's method): `C`'s faces in
/// closed form, its ridge ellipses by a dense scan refined by golden sections, its lines
/// and its vertex.
fn to_fitting(s: [f64; 3], r: f64) -> f64 {
    let p = s.map(|x| x / r);
    let pos = |x: f64| x.max(0.0);
    let fits = |c: [f64; 3]| {
        let q = |i: usize, j: usize| sq(pos(c[i])) + sq(pos(c[j])) - 1.0;
        q(0, 1) >= -1e-12 && q(0, 2) >= -1e-12 && q(1, 2) >= -1e-12
    };
    if fits(p) {
        return 0.0;
    }
    let d2 = |c: [f64; 3]| (0..3).map(|i| sq(p[i] - c[i])).sum::<f64>();
    let mut best = f64::INFINITY;
    let mut take = |c: [f64; 3]| {
        if fits(c) {
            best = best.min(d2(c));
        }
    };
    for (i, j, k) in [(1, 2, 0), (0, 2, 1), (0, 1, 2)] {
        // the face c_i+^2 + c_j+^2 = 1: its planes and its cylinder about axis k
        let (a, b) = (p[i], p[j]);
        let mut near = vec![(1.0, b.min(0.0)), (a.min(0.0), 1.0), (1.0, 0.0), (0.0, 1.0)];
        if a > 0.0 && b > 0.0 {
            let n = (a * a + b * b).sqrt();
            near.push((a / n, b / n));
        }
        for (x, y) in near {
            let mut c = p;
            c[i] = x;
            c[j] = y;
            take(c);
        }
        // round k's axis line and its ellipse on to the vertex
        let mut c = [0.0; 3];
        c[i] = 1.0;
        c[j] = 1.0;
        c[k] = p[k].min(0.0);
        take(c);
        let arc = |t: f64| {
            let a = (1.0 - t * t).max(0.0).sqrt();
            let mut c = [0.0; 3];
            c[i] = a;
            c[j] = a;
            c[k] = t;
            c
        };
        let n = 400;
        let at = |m: usize| FRAC_1_SQRT_2 * m as f64 / n as f64;
        let m = (0..=n)
            .min_by(|&x, &y| d2(arc(at(x))).total_cmp(&d2(arc(at(y)))))
            .unwrap();
        let (mut lo, mut up) = (at(m.max(1) - 1), at((m + 1).min(n)));
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..90 {
            let (x1, x2) = (up - g * (up - lo), lo + g * (up - lo));
            if d2(arc(x1)) < d2(arc(x2)) {
                up = x2;
            } else {
                lo = x1;
            }
        }
        take(arc(0.5 * (lo + up)));
        take(arc(FRAC_1_SQRT_2));
    }
    best.sqrt() * r
}

fn dist(c: &RollingCorner, p: Point3) -> f64 {
    to_fitting(s_of(c, p), c.r)
}

/// Unit and square axes only, a positive radius only.
#[test]
fn refuses_crooked_frames_and_bad_radii() {
    let at = Point3::new(0.0, 0.0, 0.0);
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let lean = Vec3::new(0.0, 0.6, 0.8);
    assert_eq!(
        RollingCorner::new(at, [x, y, lean], mm(1.0)),
        Err(RollingCornerError::NotSquare)
    );
    assert_eq!(
        RollingCorner::new(at, [x, y, z * 2.0], mm(1.0)),
        Err(RollingCornerError::NotSquare)
    );
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            RollingCorner::new(at, [x, y, z], mm(r)),
            Err(RollingCornerError::Radius)
        );
    }
}

/// The corner ball touches every convex edge at r/sqrt2 from the vertex, and `C`'s three
/// ridge ellipses end at its centre.
#[test]
fn the_corner_ball_touches_each_edge_at_r_over_root2() {
    for r in [1.0, 2.0, 3.0] {
        for c in corners(r) {
            let v = c.centre();
            for k in 0..3 {
                let t = c.touch(k);
                assert!((t.distance(v) - r).abs() < 1e-12 * r);
                let s = s_of(&c, t);
                let mut want = [0.0; 3];
                want[k] = r * FRAC_1_SQRT_2;
                assert!((0..3).all(|i| (s[i] - want[i]).abs() < 1e-12 * r), "{s:?}");
                assert!((dist(&c, t) - r).abs() < 1e-9 * r);
                assert!(c.ridge(k, r * FRAC_1_SQRT_2).distance(v) < 1e-12 * r);
                assert!(c.ridge(k, 0.0).distance(c.round_point(k, 0.0, 0.0)) > 0.99 * r);
            }
        }
    }
}

/// On a round's mid-line the corner sphere cuts the cylinder at
/// `t = r (1/sqrt2 - sqrt(1 - 2 (sqrt2 - 1)^2))`, a crease of `acos(2 - sqrt2)`.
#[test]
fn the_sphere_cuts_the_mid_line_in_closed_form() {
    let mid = FRAC_1_SQRT_2 - (1.0 - 2.0 * sq(SQRT_2 - 1.0)).sqrt();
    assert!((mid + 0.103_359).abs() < 1e-6, "{mid}");
    for r in [1.0, 2.0, 3.0] {
        for c in corners(r) {
            for k in 0..3 {
                let cut = c.trim(k, FRAC_PI_4);
                assert_eq!(cut.by, TrimBy::Sphere);
                assert!((cut.t - mid * r).abs() < 1e-12 * r, "{} {}", cut.t, mid * r);
                let p = cut.point;
                assert!((p.distance(c.centre()) - r).abs() < 1e-12 * r);
                // the normals, both pointing out of the material
                let axis = c.ridge(k, 0.0) + c.frame(k).2 * cut.t - p;
                let n_cyl = axis * (1.0 / axis.length());
                let n_sph = (c.centre() - p) * (1.0 / r);
                let deg = fmath::acos(n_cyl.dot(n_sph)).to_degrees();
                let want = fmath::acos(2.0 - SQRT_2).to_degrees();
                assert!(
                    (deg - want).abs() < 1e-9 && (deg - 54.141).abs() < 1e-3,
                    "{deg}"
                );
            }
        }
    }
}

/// The cut on every ruling is the least lower end of the balls along the ridge (a dense
/// scan of `g`, written apart from the module's bisection), by the sphere exactly beyond the
/// triple angle; and the cut bounds the closing: just below it the cylinder is at `r` from
/// `C`, just above it inside a ball.
#[test]
fn the_cut_is_the_least_ball_end_and_bounds_the_closing() {
    let triple = corners(1.0)[0].triple();
    assert!((triple - 0.585_26).abs() < 1e-5, "{triple}");
    for r in [1.0, 2.5] {
        for c in corners(r) {
            assert!((c.triple() - triple).abs() < 1e-15);
            for m in 1..40 {
                let theta = FRAC_PI_2 * f64::from(m) / 40.0;
                let (sn, cs) = fmath::sin_cos(theta);
                let n = 200_000;
                let (mut low, mut arg) = (0.0_f64, 0);
                for i in 0..=n {
                    let tau = FRAC_1_SQRT_2 * f64::from(i) / f64::from(n);
                    let a = (1.0 - tau * tau).sqrt();
                    let h = sq(1.0 - cs - a) + sq(1.0 - sn - a);
                    if h < 1.0 {
                        let g = tau - (1.0 - h).sqrt();
                        if g < low {
                            (low, arg) = (g, i);
                        }
                    }
                }
                for k in 0..3 {
                    let cut = c.trim(k, theta);
                    assert!(
                        (cut.t - low * r).abs() < 1e-9 * r,
                        "{theta}: {} {low}",
                        cut.t
                    );
                    let sphere = theta >= triple && theta <= FRAC_PI_2 - triple;
                    assert_eq!(matches!(cut.by, TrimBy::Sphere), sphere, "{theta}");
                    assert_eq!(arg == n, sphere, "{theta}");
                    let below = c.round_point(k, theta, cut.t - 1e-3 * r);
                    assert!((dist(&c, below) - r).abs() < 1e-9 * r, "{theta}");
                    let above = c.round_point(k, theta, 0.5 * cut.t);
                    assert!(dist(&c, above) < r * (1.0 - 1e-9), "{theta}");
                    assert!((dist(&c, cut.point) - r).abs() < 1e-9 * r, "{theta}");
                }
            }
        }
    }
}

/// Each pipe sheet is outermost between its crease with the cylinder (the cut's point, on
/// the ball at the cut's `tau`) and the convex edge, and covered on the cylinder's side of the
/// crease; at the corner ball it lies on the sphere, and on the edge at `e_j a`.
#[test]
fn the_pipe_sheets_run_from_the_cylinder_to_the_edge() {
    for r in [1.0, 2.5] {
        for c in corners(r) {
            let k = 2;
            for m in 1..12 {
                let theta = c.triple() * f64::from(m) / 12.0;
                let cut = c.trim(k, theta);
                let TrimBy::Pipe { tau } = cut.by else {
                    panic!("{theta}: {:?}", cut.by)
                };
                // the cut point is on the ball's characteristic circle
                let rel = cut.point - c.ridge(k, tau);
                assert!((rel.length() - r).abs() < 1e-9 * r, "{theta}");
                let crease = c.pipe_angle(k, tau, cut.point);
                assert!(c.pipe_point(k, tau, crease).distance(cut.point) < 1e-9 * r);
                let edge = c.edge_angle(tau);
                assert!(crease < edge, "{theta}: {crease} {edge}");
                for f in [0.1, 0.5, 0.9, 1.0] {
                    let p = c.pipe_point(k, tau, crease + f * (edge - crease));
                    assert!((dist(&c, p) - r).abs() < 1e-9 * r, "{theta} {f}");
                }
                let p = c.pipe_point(k, tau, crease - 0.05);
                assert!(dist(&c, p) < r * (1.0 - 1e-9), "{theta}");
                let on_edge = s_of(&c, c.pipe_point(k, tau, edge));
                let a = (r * r - tau * tau).sqrt();
                assert!((on_edge[0]).abs() < 1e-12 * r, "{on_edge:?}");
                assert!((on_edge[1] - a).abs() < 1e-12 * r && on_edge[2].abs() < 1e-12 * r);
            }
            // the last ball is the corner ball: its circle lies on the sphere
            let t = r * FRAC_1_SQRT_2;
            for psi in [0.0, 0.3, c.edge_angle(t)] {
                let p = c.pipe_point(k, t, psi);
                assert!((p.distance(c.centre()) - r).abs() < 1e-12 * r);
            }
            assert!((c.edge_angle(t) - core::f64::consts::FRAC_PI_6).abs() < 1e-15);
            // and the sphere is outermost in the middle of its patch
            let mid = c.centre() - (c.axes[0] + c.axes[1] + c.axes[2]) * (r / 3.0_f64.sqrt());
            assert!((dist(&c, mid) - r).abs() < 1e-9 * r);
        }
    }
}
