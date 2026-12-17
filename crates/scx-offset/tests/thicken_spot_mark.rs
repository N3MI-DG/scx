// Written for solidcorex. Apache-2.0.
//! `thicken` of SolidCraft's spot-weld mark footprints on a curved face (row `PF5015`,
//! SolidCraft's `marks_thicker_than_a_concave_face_curves_are_refused_with_a_diameter_that_builds`):
//! the inner face of a pipe of radius 2 (about a 2.5 radian sector, 30 long) cut by the
//! spot's column, a solid cylinder about the radial line through the sector's middle. Where the
//! column is wider than the pipe, the footprint runs from one side of the sector to the other:
//! its rim is the two sector sides and two traced curves where the column meets the pipe,
//! each held within its accuracy of the vertices it ends at, so its first point is off them.
//! The offset of a cylinder scales every point's part square to the axis, so each traced
//! rim's image is the rim mapped by it, from the normal at the rim's own start (the vertex's
//! normal named a direction a few nanoradians off the start's, and the image was refused).
//! Thickened toward the axis and away, each mark is Full-clean with the volume of the closed
//! form `A |(R + t)^2 - R^2| / 2`, `A` the region's area in angle and height, by Gauss
//! quadrature, read nowhere from the kernel's build. Marks thicker than the radius collapse
//! the face and are refused as the collapse.
//!
//! SolidCraft's `projected_emboss_on_a_full_revolve_changes_only_the_sketch_side` thickens the
//! offset of a revolved dome's wall: its top parallel, where the meridian runs square to the
//! axis, takes a cylinder for its rim wall, its image a circle about the axis in closed form.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Bound;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetFacesError, OffsetSurfaceError, Thicken, thicken};
use scx_surface::{Cylinder, Surface};

/// The pipe's inner radius.
const R: f64 = 2.0;
/// The sector's arc length over the radius (the cylinder's `u` is near the arc length).
const SECTOR: f64 = 2.5;
/// How far the column reaches each way along its line.
const REACH: f64 = 10.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

/// The pipe's inner face: a reversed cylinder (its natural normal toward the axis), `u` the
/// arc length over the sector, `v` the height from -15 to 15.
fn pipe() -> Surface {
    Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(R), Sense::Reversed).unwrap())
}

/// The face's footprint in the column of radius `r` about the radial line through the
/// sector's middle at height 0, as SolidCraft's spot cuts it (the face's sheet intersected
/// with the column).
fn footprint(r: f64) -> Brep {
    let bound = Bound::Box(Extent2d::from_bounds(0.0, -15.0, R * SECTOR, 15.0).unwrap());
    let face = scx_make::face(&pipe(), &bound, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let p = pipe().point(Point2::new(R * SECTOR / 2.0, 0.0));
    let toward_axis = (Point3::new(0.0, 0.0, 0.0) - p)
        .normalized()
        .unwrap()
        .as_vec();
    let frame = Frame::new(p - toward_axis * REACH, toward_axis, Vec3::X).unwrap();
    let column = scx_make::cylinder(
        &frame,
        mm(r),
        mm(2.0 * REACH),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    boolean(
        &face,
        &column,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn thicken_with(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|done| done.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The angle about the axis of the pipe's point at arc parameter `u` (the cylinder's `u` runs
/// round by rational quarter arcs, so it is not the angle in proportion).
fn angle(u: f64) -> f64 {
    let p = pipe().point(Point2::new(u, 0.0));
    fmath::atan2(p.y, p.x)
}

/// The footprint's area in angle and height: a point at angle `phi` from the column's line
/// and height `z` is `sqrt(z^2 + R^2 sin^2 phi)` from it, so the region is
/// `|z| <= sqrt(r^2 - R^2 sin^2 phi)` over the whole sector (`r > R`), by five Gauss points
/// on each of 32 cells.
fn area(r: f64) -> f64 {
    let mid = angle(R * SECTOR / 2.0);
    let (a0, a1) = (angle(0.0) - mid, angle(R * SECTOR) - mid);
    let (lo, hi) = (a0.min(a1), a0.max(a1));
    let g = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let cells = 32;
    let w = (hi - lo) / f64::from(cells);
    let mut total = 0.0;
    for i in 0..cells {
        for &(a, wa) in &g {
            let phi = lo + w * (f64::from(i) + f64::midpoint(a, 1.0));
            let s = fmath::sin(phi);
            total += wa * w * (r * r - R * R * s * s).sqrt();
        }
    }
    total
}

/// Marks 0.9 across (SolidCraft's marks two diameters thick, the column's radius 1.05 of the
/// mark's plus the thickness: 2.2725), thickened 1.8 toward the axis and 0.5 away: each a
/// solid of six faces (the face, its offset, four walls), Full-clean, of the closed-form
/// volume.
#[test]
fn a_mark_across_a_pipe_sector_thickens_toward_and_away_from_the_axis() {
    let d = 0.9;
    let (h, r) = (2.0 * d, 1.05 * d / 2.0 + 2.0 * d);
    let sheet = footprint(r);
    assert_eq!(sheet.edges().len(), 4);
    let a = area(r);
    // the reversed face's natural normal points toward the axis
    for (how, t) in [(Thicken::Out(mm(h)), -h), (Thicken::In(mm(0.5)), 0.5)] {
        let body = thicken_with(&sheet, how).unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{how:?}");
        assert!(found.is_clean(), "{how:?}: {found:?}");
        assert_eq!(body.faces().len(), 6, "{how:?}");
        let other = R + t;
        let want = a * (other * other - R * R).abs() / 2.0;
        let got = vol(&body);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{how:?}: {got} vs {want}"
        );
    }
}

/// Marks 1.2 across, 2.4 thick toward the axis of a pipe of radius 2: the offset face would
/// have radius -0.4, refused as the face's collapse.
#[test]
fn marks_thicker_than_the_pipe_radius_are_refused_as_a_collapse() {
    let d = 1.2;
    let (h, r) = (2.0 * d, 1.05 * d / 2.0 + 2.0 * d);
    let got = thicken_with(&footprint(r), Thicken::Out(mm(h)));
    assert!(
        matches!(
            got,
            Err(OffsetError::Faces(OffsetFacesError::Face {
                cause: OffsetSurfaceError::Collapses { .. },
                ..
            }))
        ),
        "{got:?}"
    );
}

/// The meridian of SolidCraft's dome (`projected_emboss_on_a_full_revolve_changes_only_the_sketch_side`):
/// a cubic Bezier from the floor's rim up to the flat top, square to the axis at both ends.
const MERIDIAN: [(f64, f64); 4] = [(20.0, 0.0), (20.0, 20.0), (10.0, 30.0), (5.0, 30.0)];

/// The dome's wall, the cubic meridian with a flat top and the axis turned a whole turn about
/// z, offset 0.2 into the body as the emboss's slab starts: one face, its two parallels and
/// the seam.
fn dome_sheet() -> Brep {
    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts: Vec<[f64; 3]> = MERIDIAN.iter().map(|&(x, z)| [x, 0.0, z]).collect();
    let spline = Arc::new(NurbsCurve::new(kv, pts, None).unwrap());
    let line = |a: [f64; 3], b: [f64; 3]| {
        let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
        let l = scx_curve::Line::new(a, (b - a).normalized().unwrap().as_vec()).unwrap();
        (
            Curve::Line(l),
            Extent1d::new(0.0, (b - a).length()).unwrap(),
        )
    };
    let pieces = vec![
        (Curve::Nurbs(spline), Extent1d::new(0.0, 1.0).unwrap()),
        line([5.0, 0.0, 30.0], [0.0, 0.0, 30.0]),
        line([0.0, 0.0, 30.0], [0.0, 0.0, 0.0]),
        line([0.0, 0.0, 0.0], [20.0, 0.0, 0.0]),
    ];
    let d = doc();
    let mut cx = PlainCx::new();
    let mut cx = cx.cx(&d);
    // the frame's y is the axis the revolve turns about: world z
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let regions = scx_planar::regions_in_frame(
        &pieces,
        &frame,
        d.resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let r = &regions[0];
    let made = scx_make::revolve_joined(&r.region, &r.joins, &frame, scx_make::Turn::Full, &mut cx)
        .unwrap()
        .body;
    let wall: Vec<_> = made
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(wall.len(), 1);
    scx_offset::offset_sheets(&made, &[(wall[0], mm(-0.2))], 1e-5, &mut cx)
        .unwrap()
        .done
        .body
}

/// SolidCraft's projected emboss on a full revolve: the offset sheet of the dome's wall. Its
/// seam's pcurve runs along the sweep's first arc break; read as crossing it at every width,
/// the rail's breaks were halved to the last bits of the parameter, without end. The offset
/// sheet is the one face, its two parallels and the seam.
#[test]
fn a_revolved_wall_offsets_along_its_seam() {
    let sheet = dome_sheet();
    assert_eq!((sheet.faces().len(), sheet.edges().len()), (1, 3));
    let found = scx_check::check(&sheet, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

/// The emboss's slab: the dome sheet thickened 1.2 out (back through the wall, to 1 outside
/// it) and in. The top parallel, where the meridian runs square to the axis, has axial
/// normals: its rim wall is the cylinder of radius 5 between the parallel and its image, a
/// circle about the axis in closed form; the floor's parallel has radial normals and a plane
/// wall; the seam's image is the rail's certified fit on the offset revolution. Each solid is
/// Full-clean, of four faces, with the volume the meridian's normals sweep from the dome's
/// offset -0.2 to 1 (out) or -1.4 to -0.2 (in), turned a whole turn ([`swept_by_normals`]).
#[test]
fn a_revolved_dome_sheet_thickens_with_a_cylinder_at_its_top() {
    let sheet = dome_sheet();
    for (how, span) in [
        (Thicken::Out(mm(1.2)), [-0.2, 1.0]),
        (Thicken::In(mm(1.2)), [-1.4, -0.2]),
    ] {
        let body = thicken_with(&sheet, how).unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{how:?}");
        assert!(found.is_clean(), "{how:?}: {found:?}");
        assert_eq!(body.faces().len(), 4, "{how:?}");
        let walls = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 5.0).abs() < 1e-9))
            .count();
        assert_eq!(
            walls, 1,
            "{how:?}: the top rim's wall is the radius 5 cylinder"
        );
        let want = swept_by_normals(span);
        let got = vol(&body);
        // the layers' meridians are fitted within the resolution's approximation tolerance
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{how:?}: {got} vs {want}"
        );
    }
}

/// The volume the dome meridian's outward normals sweep from `t0` to `t1`, turned a whole
/// turn: by Pappus, `2 pi` times the integral over the meridian's parameter `s` and the
/// distance `t` of `x(s, t)` times the area element `|c'| + t (x' z'' - z' x'') / |c'|^2`; the
/// integral over `t` is exact (a cubic in `t`), over `s` by 5-point Gauss-Legendre on 400
/// pieces. Read nowhere from the kernel's build.
fn swept_by_normals([t0, t1]: [f64; 2]) -> f64 {
    let p = MERIDIAN;
    let bez = |s: f64, k: fn((f64, f64)) -> f64| {
        let m = 1.0 - s;
        let [a, b, c, d] = [k(p[0]), k(p[1]), k(p[2]), k(p[3])];
        let at = m * m * m * a + 3.0 * m * m * s * b + 3.0 * m * s * s * c + s * s * s * d;
        let d1 = 3.0 * (m * m * (b - a) + 2.0 * m * s * (c - b) + s * s * (d - c));
        let d2 = 6.0 * (m * (c - 2.0 * b + a) + s * (d - 2.0 * c + b));
        [at, d1, d2]
    };
    let f = |s: f64| {
        let [x, dx, ddx] = bez(s, |q| q.0);
        let [_, dz, ddz] = bez(s, |q| q.1);
        let speed = (dx * dx + dz * dz).sqrt();
        let nx = dz / speed;
        let bend = (dx * ddz - dz * ddx) / (speed * speed);
        // (x + t nx)(speed + t bend) = a + b t + c t^2
        let (a, b, c) = (x * speed, x * bend + nx * speed, nx * bend);
        let i = |t: f64| t * (a + t * (b / 2.0 + t * c / 3.0));
        i(t1) - i(t0)
    };
    let gauss = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let n = 400_u32;
    let mut sum = 0.0;
    for k in 0..n {
        let (a, b) = (f64::from(k) / f64::from(n), f64::from(k + 1) / f64::from(n));
        for (xi, w) in gauss {
            sum += w * (b - a) / 2.0 * f((a + b) / 2.0 + xi * (b - a) / 2.0);
        }
    }
    2.0 * core::f64::consts::PI * sum
}
