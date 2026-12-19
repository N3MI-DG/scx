// Written for solidcorex. Apache-2.0.
//! Triangles covering a region for a filled display, by slabs between its polylines' vertex
//! heights (PF5068, research 107 slice S1; SolidCraft's `Region2Geom::triangulate` at
//! 22d4cd3e4c, whole). Inside each slab the boundary edges do not cross, so consecutive
//! crossings pair up into trapezoids, each two triangles.
//!
//! | SolidCraft at 22d4cd3e4c (`cad_geom::profile`) | here |
//! |---|---|
//! | `Region2Geom::triangulate(tol) -> Vec<[Vec2; 3]>` (empty past 20 000 edges) | [`Region::triangulate`] (typed [`SlabFillError`]) |
//!
//! The pin's route is kept over a constrained Delaunay fill (`scx_algo::cdt`): the triangles
//! are a display fill of the polylines at the pin's cost. The slabs cover the polylines but for
//! heights within 1e-12, which are merged into one (a vertex there is moved to the merged
//! height), and edges rising less than that, which are left out.

use scx_num::vector2d::Point2;

use crate::region::Region;

/// Most non-level polyline edges [`Region::triangulate`] fills (the pin's limit).
pub const MAX_SLAB_EDGES: usize = 20_000;

/// Why [`Region::triangulate`] gives no triangles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SlabFillError {
    /// The tolerance is not finite and above 0, or a loop's polyline is not made at it
    /// ([`crate::Loop::polyline`]).
    Polyline,
    /// The polylines have more than [`MAX_SLAB_EDGES`] edges that are not level.
    TooManyEdges {
        /// How many.
        edges: usize,
    },
}

impl SlabFillError {
    /// Always [`scx_num::error::ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> scx_num::error::ErrorKind {
        scx_num::error::ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Polyline => "slab_fill_polyline",
            Self::TooManyEdges { .. } => "slab_fill_too_many_edges",
        }
    }
}

impl core::fmt::Display for SlabFillError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Polyline => f.write_str("a loop's polyline is not made at the tolerance"),
            Self::TooManyEdges { edges } => {
                write!(f, "{edges} edges to fill, more than {MAX_SLAB_EDGES}")
            }
        }
    }
}

impl core::error::Error for SlabFillError {}

/// An edge from its lower end to its upper end.
type Edge = (Point2, Point2);

fn x_at(e: &Edge, y: f64) -> f64 {
    e.0.x + (y - e.0.y) / (e.1.y - e.0.y) * (e.1.x - e.0.x)
}

impl Region {
    /// Triangles covering it, holes left out, for a filled display: its loops as polylines
    /// within `tol` ([`crate::Loop::polyline`]), cut into slabs at every vertex height; in a
    /// slab the edges crossing it, in order across, pair up into trapezoids, each split into
    /// two triangles (`[a, b, c]` and `[a, c, d]`, lower left, lower right, upper right,
    /// upper left). A sweep upward adds each edge once its lower end is passed and drops it
    /// after its upper end, so each slab sorts only its own edges. Heights within 1e-12 are
    /// one, and edges that rise less than 1e-12 are left out (the pin's), so the fill is the
    /// polylines' only to within that. A `tol` not finite and above 0 is refused at once
    /// (the pin's line shortcut took any positive one, an infinite one included).
    ///
    /// # Errors
    ///
    /// [`SlabFillError::Polyline`], [`SlabFillError::TooManyEdges`].
    pub fn triangulate(&self, tol: f64) -> Result<Vec<[Point2; 3]>, SlabFillError> {
        if !(tol.is_finite() && tol > 0.0) {
            return Err(SlabFillError::Polyline);
        }
        let mut edges: Vec<Edge> = Vec::new();
        for l in core::iter::once(self.outer()).chain(self.holes()) {
            let pl = l.polyline(tol).ok_or(SlabFillError::Polyline)?;
            for (a, b) in pl.iter().zip(pl.iter().skip(1).chain(pl.first())) {
                if (a.y - b.y).abs() > 1e-12 {
                    edges.push(if a.y < b.y { (*a, *b) } else { (*b, *a) });
                }
            }
        }
        if edges.len() > MAX_SLAB_EDGES {
            return Err(SlabFillError::TooManyEdges { edges: edges.len() });
        }
        let mut ys: Vec<f64> = edges.iter().flat_map(|(a, b)| [a.y, b.y]).collect();
        ys.sort_by(f64::total_cmp);
        ys.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        edges.sort_by(|a, b| a.0.y.total_cmp(&b.0.y));
        let mut next = 0;
        let mut span: Vec<&Edge> = Vec::new();
        let mut out = Vec::new();
        for (&y0, &y1) in ys.iter().zip(ys.iter().skip(1)) {
            let ym = (y0 + y1) * 0.5;
            while let Some(e) = edges.get(next)
                && e.0.y <= ym
            {
                span.push(e);
                next += 1;
            }
            span.retain(|e| e.1.y >= ym);
            span.sort_by(|a, b| x_at(a, ym).total_cmp(&x_at(b, ym)));
            for pair in span.chunks(2) {
                let [l, r] = pair else { continue };
                let (a, b) = (Point2::new(x_at(l, y0), y0), Point2::new(x_at(r, y0), y0));
                let (c, d) = (Point2::new(x_at(r, y1), y1), Point2::new(x_at(l, y1), y1));
                out.push([a, b, c]);
                out.push([a, c, d]);
            }
        }
        Ok(out)
    }
}
