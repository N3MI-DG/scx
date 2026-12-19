// Written for solidcorex. Apache-2.0.
//! A face on a cone that is its cylinder within the accuracy read as that cylinder (the pin's
//! `topology::swept::round_cone` and `support_bound`, #33979): a writer that rounds an
//! axis-aligned face writes a semi-angle a rounding error from zero (3.49e-14 rad in a
//! leadscrew file, 6.9e-13 in SolidCraft's own export), a cone whose apex lies 1e14 mm away.
//!
//! The reading is decided up front from the face's bound, before the face is built: the cone's
//! radius at height `v` over its frame's origin is `r + v tan a`, so its distance from the
//! cylinder of the same frame and radius is `|v tan a|`. Over a face that lies clear of the
//! apex that distance is largest at the bound's heights; each bound curve's height range
//! ([`Curve::ends_along`]) bounds it between samples. A face of one loop that winds round the
//! axis is a cap running to the apex, where the distance is the radius however small the angle:
//! it stays the cone it is.

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder};

/// The points per edge use a loop is walked by: the pin's nine (`Extent::walks`), each step
/// of a full circle under a half turn, so the walk's turn about the axis is the loop's.
const WALK_POINTS: usize = 9;

/// A face's bound as the cone reading needs it (the pin's `swept::Extent`, less its seam).
#[derive(Debug, Default)]
pub(crate) struct FaceBound<'a> {
    /// Points of the bound: its walks' points and the face's vertex-only bounds.
    pub points: Vec<Point3>,
    /// Each loop walked in order, each use sampled the way the loop runs it.
    pub walks: Vec<Vec<Point3>>,
    /// Each bound edge's curve and its interval on it.
    pub curves: Vec<(&'a Curve, Extent1d)>,
}

impl<'a> FaceBound<'a> {
    /// Adds a loop: each use's curve over its interval, run forward where `forward`.
    pub(crate) fn add_loop(&mut self, uses: impl IntoIterator<Item = (&'a Curve, Extent1d, bool)>) {
        let mut walk = Vec::new();
        for (curve, over, forward) in uses {
            let (lo, hi) = (over.min(), over.max());
            for i in 0..WALK_POINTS {
                let s = i as f64 / (WALK_POINTS - 1) as f64;
                let s = if forward { s } else { 1.0 - s };
                walk.push(curve.point(lo + (hi - lo) * s));
            }
            self.curves.push((curve, over));
        }
        self.points.extend_from_slice(&walk);
        self.walks.push(walk);
    }
}

/// The cylinder of `cone`'s frame and radius where the face `bound` holds lies within `within`
/// (mm) of it, with the distance bound; `None` where it does not, or where the face is a cap
/// winding round the axis. The cylinder's sense is the cone's, turned where the face is on the
/// far side of the axis (`r + v tan a < 0` at its widest point), as the pin's `reversed`.
pub(crate) fn cylinder(cone: &Cone, bound: &FaceBound<'_>, within: f64) -> Option<(Cylinder, f64)> {
    let frame = *cone.frame();
    let (o, k) = (frame.origin(), frame.z().as_vec());
    let tan = cone.slope();
    let radial = |p: Point3| {
        let d = p - o;
        d - k * d.dot(k)
    };
    // A loop winding round the axis bounds a cap whose region reaches the apex, however the
    // file writes it (a bare circle, or a circle with its seam out to the apex and back).
    if let [walk] = bound.walks.as_slice() {
        let mut turn = 0.0;
        let mut prev: Option<Vec3> = None;
        for &p in walk {
            let w = radial(p);
            if let Some(q) = prev {
                turn += fmath::atan2(q.cross(w).dot(k), q.dot(w));
            }
            prev = Some(w);
        }
        if turn.abs() >= core::f64::consts::PI {
            return None;
        }
    }
    // The face's height range along the axis: its points', and each bound curve's two
    // points reaching least and farthest along it (none proved: no bound, and the cone is
    // kept, the pin's `f64::MAX`).
    let height = |p: Point3| (p - o).dot(k);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut widest: Option<(f64, f64)> = None;
    for &p in &bound.points {
        let h = height(p);
        (lo, hi) = (lo.min(h), hi.max(h));
        let r = radial(p).length();
        if widest.is_none_or(|(w, _)| r > w) {
            widest = Some((r, h));
        }
    }
    for &(c, over) in &bound.curves {
        match c.ends_along(over.min(), over.max(), k) {
            Some([a, b]) => {
                lo = lo.min(height(a)).min(height(b));
                hi = hi.max(height(a)).max(height(b));
            }
            None => return None,
        }
    }
    let (_, h) = widest?;
    // The cylinder is the cone's circle at the height `base` of the range nearest the frame's
    // origin: the origin itself wherever it lies within the range (the pin's cylinder of the
    // same frame and radius), else the range's nearer end. The pin's frame keeps an offset
    // cone's origin; scx's offset moves it along the normal, off the face, and the same circle
    // is then the one at the face's end (scx-only, the pin's law where its frame holds).
    let base = 0.0_f64.clamp(lo, hi);
    let deviation = (hi - base).max(base - lo) * tan.abs();
    // A NaN distance (a bound point not finite) is no bound: the cone is kept.
    if !lo.is_finite() || !hi.is_finite() || deviation.is_nan() || deviation > within {
        return None;
    }
    let radius = cone.radius().mm() + base * tan;
    if radius < 0.0 {
        // The face's nearer end past the apex: no circle of the cone there (kept).
        return None;
    }
    let sense = if cone.radius().mm() + h * tan < 0.0 {
        cone.sense().reversed()
    } else {
        cone.sense()
    };
    let frame = if base == 0.0 {
        frame
    } else {
        Frame::new(o + k * base, k, frame.x().as_vec())?
    };
    let cyl = Cylinder::new(frame, Length::from_mm(radius), sense).ok()?;
    Some((cyl, deviation))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use std::f64::consts::{PI, TAU};
    use std::sync::Arc;

    use scx_curve::{Circle, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Sense;
    use scx_num::units::Accuracy;
    use scx_p21::part42::geom::{self, Logical, Placement};
    use scx_surface::Surface;

    use super::*;
    use crate::geom::{Recognize, face_surface};

    const WORLD: Placement = Placement {
        origin: [0.0, 0.0, 0.0],
        axis: None,
        ref_direction: None,
    };

    fn cone(radius: f64, semi_angle: f64) -> geom::Surface {
        geom::Surface::Cone {
            position: WORLD,
            radius,
            semi_angle,
        }
    }

    /// `s` as a face bounded by `bound` reads it, at the pin's default tolerance (1e-3 mm).
    fn read(s: &geom::Surface, bound: &FaceBound<'_>) -> Surface {
        let mut budget = Budget::unlimited();
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            budget: &mut budget,
            stop: &Stop::new(),
        };
        face_surface(s, &mut rec, &[], None, || FaceBound {
            points: bound.points.clone(),
            walks: bound.walks.clone(),
            curves: bound.curves.clone(),
        })
        .unwrap()
        .0
    }

    fn points(points: Vec<Point3>) -> FaceBound<'static> {
        FaceBound {
            points,
            ..FaceBound::default()
        }
    }

    /// The `us` x `vs` grid of the cone's points (the pin's `same_surface` extent).
    fn grid(radius: f64, semi_angle: f64, us: (f64, f64), vs: (f64, f64)) -> FaceBound<'static> {
        let mut p = Vec::new();
        for i in 0..=4 {
            for j in 0..=4 {
                let u = us.0 + (us.1 - us.0) * f64::from(i) / 4.0;
                let v = vs.0 + (vs.1 - vs.0) * f64::from(j) / 4.0;
                let r = radius + v * fmath::tan(semi_angle);
                p.push(Point3::new(r * fmath::cos(u), r * fmath::sin(u), v));
            }
        }
        points(p)
    }

    fn is_cylinder(s: &Surface, radius: f64) -> bool {
        matches!(s, Surface::Cylinder(c) if c.radius().mm() == radius)
    }

    /// The pin's `a_cone_rounding_error_from_a_cylinder_reads_as_the_cylinder_it_is` (#33823):
    /// a cone whose semi-angle is a rounding error from zero is read as the cylinder of its
    /// frame and radius, a cone whose taper over the face passes the accuracy is kept.
    #[test]
    fn a_cone_rounding_error_from_a_cylinder_reads_as_the_cylinder_it_is() {
        // 3.49e-14 rad (the issue's face): over 5 mm of height the taper is 1.7e-13 mm.
        for a in [3.49e-14, -3.49e-14] {
            let s = read(&cone(5.0, a), &grid(5.0, a, (0.0, TAU), (0.0, 5.0)));
            assert!(is_cylinder(&s, 5.0), "{a}: {s:?}");
        }
        // 0.3 rad over 1 mm is 0.31 mm, far past the accuracy: the cone.
        let s = read(&cone(5.0, 0.3), &grid(5.0, 0.3, (0.0, TAU), (0.0, 1.0)));
        assert!(matches!(s, Surface::Cone(_)), "{s:?}");
        // At the accuracy's edge: a taper of half the accuracy over the face's 10 mm reads as
        // the cylinder, twice it is kept.
        let bound = points(vec![
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 10.0),
        ]);
        for (a, want) in [(0.5e-4, true), (2e-4, false)] {
            let s = read(&cone(5.0, a), &bound);
            assert_eq!(is_cylinder(&s, 5.0), want, "{a}: {s:?}");
        }
    }

    /// The reading's distance bound is the face's largest `|v tan a|`, and the cylinder keeps
    /// the cone's frame, radius and sense.
    #[test]
    fn the_cylinder_is_the_cones_frame_and_radius_within_the_taper() {
        let frame = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let c = Cone::new(frame, Length::from_mm(5.0), 1e-5, Sense::Reversed).unwrap();
        let bound = points(vec![
            Point3::new(6.0, 2.0, -7.0),
            Point3::new(6.0, 2.0, 13.0),
        ]);
        let (cyl, dev) = cylinder(&c, &bound, 1e-3).unwrap();
        assert_eq!(*cyl.frame(), frame);
        assert_eq!(cyl.radius().mm(), 5.0);
        assert_eq!(cyl.sense(), Sense::Reversed);
        assert!((dev - 10.0 * fmath::tan(1e-5)).abs() <= 1e-18, "{dev}");
        assert!(cylinder(&c, &bound, dev * (1.0 - 1e-9)).is_none());
    }

    /// The pin's `an_offset_cone_is_its_cylinder_only_once_composed`: an offset of a cone is
    /// read as its cylinder only once the offset has composed. The offset shifts the cone's
    /// reference radius by `d / cos a`, which the basis's taper over the face cannot see; the
    /// reading is of the face's own surface, the composed cone.
    #[test]
    fn an_offset_cone_is_its_cylinder_only_once_composed() {
        // tan of the semi-angle, over heights +-0.01: at 0.01 the taper is 1e-4, within the
        // accuracy, and the cylinder is the composed one, radius 1 + 100 / cos a. At 0.15 the
        // composed cone's own taper is 0.0015, past it: kept, at its composed radius.
        for (tan, want_cylinder) in [(0.01_f64, true), (0.15, false)] {
            let a = fmath::atan(tan);
            let r_top = 1.0 + 0.01 * tan;
            let bound = points(vec![
                Point3::new(r_top, 0.0, 0.01),
                Point3::new(2.0 - r_top, 0.0, -0.01),
            ]);
            let s = geom::Surface::Offset {
                basis: Arc::new(cone(1.0, a)),
                distance: 100.0,
                self_intersect: Logical::False,
            };
            let got = read(&s, &bound);
            let composed = 1.0 + 100.0 / fmath::cos(a);
            // The composed cone's radius at height 0 (scx's offset moves its frame along the
            // normal; the pin's keeps the basis's).
            let at_zero = |c: &Cone| c.radius().mm() - c.frame().origin().z * c.slope();
            if want_cylinder {
                // The cylinder within the taper of the composed surface over the face's
                // heights +-0.01: the pin's radius at height 0, within 0.02 tan.
                assert!(
                    matches!(&got, Surface::Cylinder(c)
                        if (c.radius().mm() - composed).abs() <= 0.02 * tan + 1e-12),
                    "{tan}: {got:?}"
                );
            } else {
                assert!(
                    matches!(&got, Surface::Cone(c)
                        if (at_zero(c) - composed).abs() < 1e-12
                            && (c.half_angle() - a).abs() < 1e-15),
                    "{tan}: {got:?}"
                );
            }
        }
    }

    /// The pin's `a_cone_is_kept_when_its_boundary_curve_rises_past_its_samples`: the reading
    /// takes each bound curve's height range, not only its samples. An oblique circle rises
    /// 0.3 / sqrt 2 above the origin, 0.00212 over the taper of 0.01, past the accuracy, while
    /// the samples at heights +-0.01 alone read the cylinder. The line through the same samples
    /// is exact at its ends, and the cone reads as the cylinder.
    #[test]
    fn a_cone_is_kept_when_its_boundary_curve_rises_past_its_samples() {
        let a = fmath::atan(0.01);
        let samples = vec![Point3::new(5.0, 0.0, 0.01), Point3::new(5.0, 0.0, -0.01)];
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let oblique = Curve::Circle(
            Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::new(0.0, -half, half), Vec3::X).unwrap(),
                Length::from_mm(0.3),
                Sense::Forward,
            )
            .unwrap(),
        );
        let bound = FaceBound {
            points: samples.clone(),
            walks: Vec::new(),
            curves: vec![(&oblique, Extent1d::new(0.0, TAU).unwrap())],
        };
        let s = read(&cone(5.0, a), &bound);
        assert!(matches!(s, Surface::Cone(_)), "{s:?}");
        let line = Curve::Line(Line::new(samples[0], samples[1] - samples[0]).unwrap());
        let bound = FaceBound {
            points: samples,
            walks: Vec::new(),
            curves: vec![(&line, Extent1d::new(0.0, 1.0).unwrap())],
        };
        let s = read(&cone(5.0, a), &bound);
        assert!(is_cylinder(&s, 5.0), "{s:?}");
    }

    /// The pin's `a_one_loop_cone_face_reads_as_a_cylinder_only_when_its_bound_clears_the_apex`:
    /// a face of one loop reads as the cylinder only where its bound winds nothing round the
    /// axis. The split shaft's half wall (two half circles and the two rulings between them)
    /// lies clear of the apex and reads as the cylinder; a cap's bare circle winds once round
    /// the axis, and so does the same circle with its seam out to the apex and back: both stay
    /// the cone, every sample of the bare circle lying within the accuracy.
    #[test]
    fn a_one_loop_cone_face_reads_as_a_cylinder_only_when_its_bound_clears_the_apex() {
        let a = 3.49e-14;
        let s = cone(5.0, a);
        let at = |t: f64, z: f64| Point3::new(5.0 * fmath::cos(t), 5.0 * fmath::sin(t), z);
        let quarter = PI / 4.0;
        let walked = |walk: Vec<Point3>| FaceBound {
            points: walk.clone(),
            walks: vec![walk],
            curves: Vec::new(),
        };
        let mut half_wall = Vec::new();
        for k in 0..=4 {
            half_wall.push(at(quarter * f64::from(k), 0.0));
        }
        for k in 1..=4 {
            half_wall.push(Point3::new(-5.0, 0.0, 2.5 * f64::from(k)));
        }
        for k in (0..=4).rev() {
            half_wall.push(at(quarter * f64::from(k), 10.0));
        }
        for k in (1..=4).rev() {
            half_wall.push(Point3::new(5.0, 0.0, 10.0 - 2.5 * f64::from(k)));
        }
        half_wall.push(at(0.0, 0.0));
        let got = read(&s, &walked(half_wall));
        assert!(is_cylinder(&got, 5.0), "{got:?}");
        let bare: Vec<Point3> = (0..=8)
            .map(|k| at(quarter * f64::from(k % 8), 0.0))
            .collect();
        let got = read(&s, &walked(bare));
        assert!(matches!(got, Surface::Cone(_)), "{got:?}");
        let apex = -5.0 / a;
        let mut seamed: Vec<Point3> = (0..8).map(|k| at(quarter * f64::from(k), 0.0)).collect();
        for k in 1..=8 {
            let t = f64::from(k) / 8.0;
            seamed.push(Point3::new(5.0 * (1.0 - t), 0.0, apex * t));
        }
        for k in (1..=8).rev() {
            let t = f64::from(k) / 8.0;
            seamed.push(Point3::new(5.0 * (1.0 - t), 0.0, apex * t));
        }
        seamed.push(at(0.0, 0.0));
        let got = read(&s, &walked(seamed));
        assert!(matches!(got, Surface::Cone(_)), "{got:?}");
    }
}
