// Written for solidcorex. Apache-2.0.
//! Faces of separate shells that lie apart although their boxes and surfaces meet (row
//! PF6567): a mark's wall crosses the surface of the ring round it inside that ring's hole.

use scx_brep::{CellSides, Face, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    extent3d::Extent3d,
    vector2d::Point2,
};
use scx_surface::Surface;

use super::{Halt, boxes_apart, spend};

/// The most pairs of cells one pair of faces is cut into: a bound on the work, not a
/// tolerance (a ring's wall 0.55 from the ring round it takes a few hundred). Past it the
/// faces are not proved apart and are asked of the intersector.
const PAIRS: usize = 1 << 12;

/// A uv cell of a face that may hold points of it, and its surface's box over the cell.
#[derive(Clone, Copy)]
struct Cell {
    uv: Extent2d,
    image: Extent3d,
}

impl Cell {
    /// `Ok(None)` for a cell with no point of the face; `Err(())` for one not enclosed.
    fn of(s: &Surface, sides: &mut CellSides<'_>, uv: Extent2d) -> Result<Option<Self>, ()> {
        if sides.side_of(uv) == Some(UvSide::Outside) {
            return Ok(None);
        }
        let image = s.box_over(uv).ok_or(())?;
        Ok(Some(Self { uv, image }))
    }

    fn size(&self) -> f64 {
        (self.image.max() - self.image.min()).length()
    }

    /// The cell cut across the parameter it is longer along in space, as three points a side
    /// read it (any cut would do); `None` where it cannot be cut finer.
    fn halves(&self, s: &Surface) -> Option<[Extent2d; 2]> {
        let (lo, hi, m) = (self.uv.min(), self.uv.max(), self.uv.mid());
        let long = |a: Point2, b: Point2| {
            let at = s.point(m);
            (s.point(a) - at).length() + (s.point(b) - at).length()
        };
        let along_u = long(Point2::new(lo.x, m.y), Point2::new(hi.x, m.y));
        let along_v = long(Point2::new(m.x, lo.y), Point2::new(m.x, hi.y));
        if along_u >= along_v {
            (lo.x < m.x && m.x < hi.x).then_some(())?;
            Some([
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ])
        } else {
            (lo.y < m.y && m.y < hi.y).then_some(())?;
            Some([
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ])
        }
    }
}

/// Whether faces `a` and `b`, in their uv boxes, are proved further apart than `reach`: every
/// pair of their cells is, each cell with no point of its face dropped. `false` proves
/// nothing.
// perf: at most `PAIRS` pairs of cells, each cut enclosing two images and two sides, once on a
// pair of faces of separate shells whose boxes meet and no closed form answers; it takes the
// place of the intersector's ask where it proves the pair.
pub(super) fn parted(
    [a, b]: [Face<'_>; 2],
    [ea, eb]: [Extent2d; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let surfaces = [a.surface(), b.surface()];
    let mut sides = [a.cell_sides(), b.cell_sides()];
    let [sides_a, sides_b] = &mut sides;
    let (Ok(first), Ok(second)) = (
        Cell::of(surfaces[0], sides_a, ea),
        Cell::of(surfaces[1], sides_b, eb),
    ) else {
        return Ok(false);
    };
    let (Some(first), Some(second)) = (first, second) else {
        return Ok(true);
    };
    let mut todo = vec![(first, second)];
    let mut read = 0;
    while let Some((x, y)) = todo.pop() {
        spend(budget, stop)?;
        read += 1;
        if boxes_apart(Some(x.image), Some(y.image), reach) {
            continue;
        }
        let cut_first = x.size() >= y.size();
        let (cut, s, side) = if cut_first {
            (x, surfaces[0], &mut *sides_a)
        } else {
            (y, surfaces[1], &mut *sides_b)
        };
        // Two cells within the reach of each other, both no longer than it: near enough.
        if read >= PAIRS || cut.size() <= reach {
            return Ok(false);
        }
        let Some(halves) = cut.halves(s) else {
            return Ok(false);
        };
        for uv in halves {
            match Cell::of(s, side, uv) {
                Ok(Some(c)) => todo.push(if cut_first { (c, y) } else { (x, c) }),
                Ok(None) => {}
                Err(()) => return Ok(false),
            }
        }
    }
    Ok(true)
}
