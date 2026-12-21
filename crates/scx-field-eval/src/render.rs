// Written for solidcorex.
//! Direct orthographic field previews. No triangle extraction and no
//! assumption that field magnitudes are distances. See RENDER.md.
use super::Evaluator;
use scx_field::{Aabb, BatchError, Error, Field, charge};
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
    vector3d::{Point3, UnitVec3, Vec3},
};

const TILE: u32 = 8;
const SLAB: u32 = 8;
const MAX_PIXELS: u32 = 4_194_304;
const MAX_STEPS: u32 = 4096;
const REFINEMENTS: usize = 10;

/// The viewing volume uses square pixels and parallel rays.
#[derive(Debug, Clone, Copy)]
pub struct Camera {
    /// Midpoint of the viewing volume.
    pub center: Point3,
    /// Direction from the midpoint toward the viewer. Up is projected
    /// world Z, or projected world Y near the poles.
    pub eye: Vec3,
    /// Horizontal pixel count.
    pub width: u32,
    /// Vertical pixel count.
    pub height: u32,
    /// Width across the image.
    pub view_width: Length,
    /// Distance between near and far clipping planes.
    pub depth: Length,
    /// Number of uniform depth intervals, from 1 through 4096.
    pub steps: u32,
}

/// Sampled evidence along a single ray. Thin features can be missed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Pixel {
    /// No nonpositive sample in the visible range.
    NoHit,
    /// The ray already started inside material.
    Clipped,
    /// The first sampled zero or a refined positive-to-negative crossing.
    Surface {
        /// Distance from the near plane.
        depth: Length,
        /// Unit field gradient if numerically available.
        normal: Option<UnitVec3>,
    },
}

struct View {
    camera: Camera,
    right: Vec3,
    up: Vec3,
    eye: Vec3,
}

impl View {
    fn new(camera: Camera) -> Result<Self, Error> {
        let c = camera;
        if c.width == 0
            || c.height == 0
            || c.steps == 0
            || !c.center.is_finite()
            || !c.eye.is_finite()
            || !c.view_width.mm().is_finite()
            || !c.depth.mm().is_finite()
            || c.view_width.mm() <= 0.
            || c.depth.mm() <= 0.
        {
            return Err(Error::Invalid);
        }
        if c.steps > MAX_STEPS || c.width.saturating_mul(c.height) > MAX_PIXELS {
            return Err(Error::Limit);
        }
        let scale = c.view_width.mm() / f64::from(c.width);
        if scale == 0. || c.depth.mm() / f64::from(c.steps) == 0. {
            return Err(Error::Unknown);
        }
        let eye = c.eye.normalized().ok_or(Error::Invalid)?.as_vec();
        let reference = if eye.z.abs() > 0.999 {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let right = reference
            .cross(eye)
            .normalized()
            .ok_or(Error::Invalid)?
            .as_vec();
        Ok(Self {
            camera,
            right: right * scale,
            up: eye.cross(right) * scale,
            eye,
        })
    }

    fn origin(&self, x: u32, y: u32) -> Point3 {
        let c = self.camera;
        c.center
            + self.right * (f64::from(x) + 0.5 - 0.5 * f64::from(c.width))
            + self.up * (0.5 * f64::from(c.height) - (f64::from(y) + 0.5))
    }

    fn depth(&self, step: u32) -> f64 {
        self.camera.depth.mm() * (f64::from(step) / f64::from(self.camera.steps))
    }

    fn point(&self, origin: Point3, depth: f64) -> Point3 {
        origin + self.eye * (self.camera.depth.mm() * 0.5 - depth)
    }

    // Each coordinate of point(origin(x,y),d) is monotone in x, y and d
    // separately, including ordinary rounding. Use identical operations for
    // the corners and actual sample points, avoiding a tilted-box shortcut.
    fn bounds(&self, xs: [u32; 2], ys: [u32; 2], depths: [f64; 2]) -> Result<Aabb, Error> {
        let mut lo = Vec3::splat(f64::INFINITY);
        let mut hi = Vec3::splat(f64::NEG_INFINITY);
        for x in xs {
            for y in ys {
                for d in depths {
                    let p = self.point(self.origin(x, y), d);
                    if !p.is_finite() {
                        return Err(Error::Unknown);
                    }
                    lo.x = lo.x.min(p.x);
                    lo.y = lo.y.min(p.y);
                    lo.z = lo.z.min(p.z);
                    hi.x = hi.x.max(p.x);
                    hi.y = hi.y.max(p.y);
                    hi.z = hi.z.max(p.z);
                }
            }
        }
        Aabb::from_points(lo.to_point(), hi.to_point())
    }
}

struct Ray {
    origin: Point3,
    index: usize,
}
struct Crossing {
    origin: Point3,
    index: usize,
    lo: f64,
    hi: f64,
}

fn field_error(e: BatchError) -> Error {
    match e {
        BatchError::Cancelled(_) => Error::Cancelled,
        BatchError::Exhausted(_) => Error::Limit,
        BatchError::Field(cause) => cause,
    }
}

/// Render rows top to bottom. Each pixel and each tile slab charge one unit
/// in addition to field work. Any hard error discards the whole frame.
/// A frame is limited to 4,194,304 pixels. This is a preview of a stable
/// field. It cannot certify absence of intersections or bound surface error.
pub fn render(
    plan: &Evaluator<'_>,
    camera: Camera,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Pixel>, Error> {
    let view = View::new(camera)?;
    let c = camera;
    let len = (c.width * c.height) as usize;
    charge(budget, stop, u64::from(c.width * c.height))?;
    let mut output = Vec::new();
    output.try_reserve_exact(len).map_err(|_| Error::Limit)?;
    output.resize(len, Pixel::NoHit);
    let mut rays = Vec::new();
    let mut crossings = Vec::new();
    let mut points = Vec::new();
    for y0 in (0..c.height).step_by(TILE as usize) {
        let y1 = (y0 + TILE).min(c.height);
        for x0 in (0..c.width).step_by(TILE as usize) {
            let x1 = (x0 + TILE).min(c.width);
            rays.clear();
            for y in y0..y1 {
                for x in x0..x1 {
                    rays.push(Ray {
                        origin: view.origin(x, y),
                        index: (y * c.width + x) as usize,
                    });
                }
            }
            for first in (0..c.steps).step_by(SLAB as usize) {
                charge(budget, stop, 1)?;
                let last = (first + SLAB).min(c.steps);
                let cell = view.bounds(
                    [x0, x1 - 1],
                    [y0, y1 - 1],
                    [view.depth(first), view.depth(last)],
                )?;
                // A local tape is valid only in this closed slab. Inconclusive
                // traces force sampling of the complete expression. Native
                // providers retain revision checks and variable query costs.
                let local = if plan.packed {
                    match plan.specialize_active(cell, budget, stop) {
                        Ok(None) => continue,
                        Ok(region) => region,
                        Err(Error::Unknown | Error::Unsupported) => None,
                        Err(e) => return Err(e),
                    }
                } else {
                    match plan.bounds_with(cell, budget, stop) {
                        Ok(r) if r.lo > 0. => continue,
                        Ok(_) | Err(Error::Unsupported | Error::Unknown) => None,
                        Err(e) => return Err(e),
                    }
                };
                let mut sample = |points: &[Point3]| {
                    match &local {
                        Some(region) => region.batch_with_budget(points, budget, stop),
                        None => plan.batch_with_budget(points, budget, stop),
                    }
                    .map_err(field_error)
                };
                points.clear();
                let begin = if first == 0 { 0 } else { first + 1 };
                for ray in &rays {
                    for step in begin..=last {
                        points.push(view.point(ray.origin, view.depth(step)));
                    }
                }
                let values = sample(&points)?;
                crossings.clear();
                let stride = (last - begin + 1) as usize;
                for (ray, samples) in rays.iter().zip(values.chunks_exact(stride)) {
                    let Some((j, &v)) = samples.iter().enumerate().find(|(_, v)| **v <= 0.) else {
                        continue;
                    };
                    let i = begin + j as u32;
                    if i == 0 && v < 0. {
                        *output.get_mut(ray.index).ok_or(Error::Defect)? = Pixel::Clipped;
                    } else {
                        let hi = view.depth(i);
                        let lo = if v == 0. { hi } else { view.depth(i - 1) };
                        crossings.push(Crossing {
                            origin: ray.origin,
                            index: ray.index,
                            lo,
                            hi,
                        });
                    }
                }
                if !crossings.is_empty() {
                    for _ in 0..REFINEMENTS {
                        points.clear();
                        points.extend(
                            crossings
                                .iter()
                                .map(|r| view.point(r.origin, r.lo.midpoint(r.hi))),
                        );
                        let values = sample(&points)?;
                        for (r, v) in crossings.iter_mut().zip(values) {
                            let mid = r.lo.midpoint(r.hi);
                            if v > 0. {
                                r.lo = mid;
                            } else {
                                r.hi = mid;
                            }
                        }
                    }
                    for r in &crossings {
                        let depth = r.lo.midpoint(r.hi);
                        let point = view.point(r.origin, depth);
                        let source: &dyn Field = match &local {
                            Some(region) => region,
                            None => plan,
                        };
                        let normal = match source.gradient_with(point.to_array(), budget, stop) {
                            Ok(g) => Vec3::from(g).normalized(),
                            Err(Error::Unknown | Error::Unsupported) => None,
                            Err(e) => return Err(e),
                        };
                        *output.get_mut(r.index).ok_or(Error::Defect)? = Pixel::Surface {
                            depth: Length::from_mm(depth),
                            normal,
                        };
                    }
                }
                rays.retain(|r| output.get(r.index) == Some(&Pixel::NoHit));
                if rays.is_empty() {
                    break;
                }
            }
        }
    }
    stop.check().map_err(|_| Error::Cancelled)?;
    Ok(output)
}

#[cfg(test)]
mod tests;
