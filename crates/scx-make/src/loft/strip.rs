// Written for solidcorex. Apache-2.0.
//! A sheet loft's strips with no area, found before skinning: the pin's
//! `solidcore_ops::sweep::loft_strip_without_area` and the kernel's `points_on_a_line`
//! (`primitive_creation::p2::skin`, #32997), which SolidCraft's surface loft asks before it
//! skins sections in space. [`loft_sheet`](super::loft_sheet) refuses such a strip itself,
//! while skinning ([`LoftRefusal::Folded`](super::LoftRefusal::Folded)); this names it first.

use scx_curve::Curve;
use scx_num::vector3d::Point3;

use crate::patch::PatchSide;

/// Each distance's rounding, as a multiple of the size of the points it is made from: the
/// pin's `ROUNDING` (`p2::skin`). A cross product with a unit vector (two) and a length (two)
/// stay under ten units in the last place of `|p| + |first|`; sixteen leaves room.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// Whether every one of `points` lies within `d` of the line through the first and the one
/// farthest from it (of points all within `d` of the first, that point), each distance with
/// its rounding added: a curve lies on a line exactly when its control points do (it lies in
/// their hull, with positive weights). No points, or a point that is not finite: no (a NaN
/// would compare false and pass every test below).
#[must_use]
pub fn points_on_a_line(points: &[Point3], d: f64) -> bool {
    let Some(&first) = points.first() else {
        return false;
    };
    if !points.iter().all(|p| p.is_finite()) {
        return false;
    }
    let far = points.iter().copied().fold(first, |far, p| {
        if (p - first).length() > (far - first).length() {
            p
        } else {
            far
        }
    });
    let size = |p: Point3| p.to_vec().length() + first.to_vec().length();
    let slack = |p: Point3| ROUNDING * size(p);
    let length = (far - first).length();
    if length + slack(far) <= d {
        return true;
    }
    let along = (far - first) / length;
    points
        .iter()
        .all(|&p| (p - first).cross(along).length() + slack(p) <= d)
}

/// The points whose hull holds `side`, for the line test; `None` for a curve that is never on
/// a line (a conic).
fn hull(side: &PatchSide) -> Option<Vec<Point3>> {
    match &side.curve {
        Curve::Line(l) => Some(vec![
            l.point(side.interval.min()),
            l.point(side.interval.max()),
        ]),
        Curve::Nurbs(n) => Some(n.points().iter().map(|&p| Point3::from_array(p)).collect()),
        _ => None,
    }
}

/// The first strip of a sheet loft through `sections` (each its curves, matched one to one as
/// [`loft_sheet`](super::loft_sheet) takes them), skinned across them at `degree`, that has no
/// area: `Some((section, curve))` naming curve `curve` of sections `section` and
/// `section + 1`.
///
/// A ruled skin (degree 1) has a strip between each two sections' matched curves, of no area
/// where both lie on one straight line. A skin of higher degree interpolates each column of
/// matched curves across every section, so a strip of it lies on a line only where the whole
/// column does (`section` 0 then); two sections on a line between others off it make a strip
/// that bends off the line. A curve lies on a line exactly when its control points do
/// ([`points_on_a_line`], within `tol`); a conic never does.
#[must_use]
pub fn loft_strip_without_area(
    sections: &[Vec<PatchSide>],
    degree: usize,
    tol: f64,
) -> Option<(usize, usize)> {
    let column = |rows: &[Vec<PatchSide>], j: usize| -> Option<Vec<Point3>> {
        let mut pts = Vec::new();
        for row in rows {
            pts.extend(hull(row.get(j)?)?);
        }
        Some(pts)
    };
    let on_a_line = |rows: &[Vec<PatchSide>], j: usize| {
        column(rows, j).is_some_and(|p| points_on_a_line(&p, tol))
    };
    let curves = sections.first().map_or(0, Vec::len);
    if degree > 1 {
        return (0..curves)
            .find(|&j| on_a_line(sections, j))
            .map(|j| (0, j));
    }
    sections
        .windows(2)
        .enumerate()
        .find_map(|(k, pair)| (0..curves).find(|&j| on_a_line(pair, j)).map(|j| (k, j)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// Ported from the pin (#32997, `points_on_a_line_refuse_a_point_that_is_not_finite`).
    #[test]
    fn points_on_a_line_refuse_a_point_that_is_not_finite() {
        let on = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
        ];
        assert!(points_on_a_line(&on, 1e-6));
        assert!(!points_on_a_line(
            &[on[0], Point3::new(5.0, 1e-3, 0.0), on[2]],
            1e-6
        ));
        assert!(
            points_on_a_line(&[on[0]], 1e-6),
            "one point is on a line through it"
        );
        assert!(!points_on_a_line(&[], 1e-6));
        for bad in [f64::NAN, f64::INFINITY] {
            let odd = Point3::new(bad, 0.0, 0.0);
            assert!(
                !points_on_a_line(&[Point3::ORIGIN, odd], 1e-6),
                "{bad} last"
            );
            assert!(
                !points_on_a_line(&[odd, Point3::ORIGIN], 1e-6),
                "{bad} first"
            );
            assert!(
                !points_on_a_line(&[on[0], odd, on[2]], 1e-6),
                "{bad} between"
            );
        }
    }
}
