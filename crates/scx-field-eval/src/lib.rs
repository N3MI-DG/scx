// Written for solidcorex.
//! Reference CPU evaluator for SCX field graphs.
//!
//! Compilation visits only reachable nodes. A shared child is evaluated once
//! per coordinate frame, since different instances can ask about different points.
//! Bounds describe field values, not necessarily Euclidean distance.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod budgeted;
#[cfg(test)]
mod conformance;
mod interference;
mod lanes;
pub use interference::{Interference, interference};
mod measure;
pub use measure::{VolumeReport, volume_enclosure};
mod scalar;
mod study;
pub use study::Study;
type Slots = BTreeMap<(Id, usize), usize>;
use scalar::Scalar;
use scx_field::{Aabb, BoxField, Error, Field, Graph, Id, Interval, Node, Provider, Sphere, Vec3};
use scx_num::interval::Ivl;
use std::collections::BTreeMap;

const MAX_OPS: usize = 131_072;
const MAX_BATCH: usize = 1 << 20;
type Matrix = [Vec3; 3];

#[derive(Clone, Copy)]
enum Op {
    Union,
    Intersection,
    Difference,
}

enum Instruction {
    Scalar(Scalar, Option<usize>, Option<usize>),
    Sphere(Sphere),
    Block(BoxField),
    External(u64, u64),
    Boolean(Op, usize, usize),
    Rotate(usize, Matrix),
}

struct Frame {
    parent: usize,
    rotation: Matrix,
    translation: Vec3,
}

/// A reusable plan. The provider is queried by revision at evaluation time.
pub struct Evaluator<'a> {
    packed: bool,
    tape: Vec<(usize, Instruction)>,
    frames: Vec<Frame>,
    provider: Option<&'a dyn Provider>,
}

impl<'a> Evaluator<'a> {
    /// Build a bounded plan without recursing on user-supplied graph depth.
    pub fn new(graph: &Graph, provider: Option<&'a dyn Provider>) -> Result<Self, Error> {
        Self::compile(graph, provider).map(|(plan, _)| plan)
    }

    fn compile(graph: &Graph, provider: Option<&'a dyn Provider>) -> Result<(Self, Slots), Error> {
        // A pending instruction points to child keys rather than tape offsets.
        enum Work {
            Visit(Id, usize),
            Expression(Id, usize, Scalar, Option<Id>, Option<Id>),
            Combine(Id, usize, Op, Id, Id),
            Rotate(Id, usize, Id, usize, Matrix),
        }
        use Work::{Combine, Rotate, Visit};
        if graph.nodes.len() > MAX_OPS {
            return Err(Error::Limit);
        }
        graph.validate()?;
        let mut tape = Vec::new();
        let mut frames = Vec::new();
        let mut slots = BTreeMap::<(Id, usize), usize>::new();
        let mut stack = vec![Visit(graph.root, 0)];
        while let Some(work) = stack.pop() {
            if tape.len() + stack.len() > MAX_OPS {
                return Err(Error::Limit);
            }
            let (id, frame, instruction) = match work {
                Visit(id, f) => {
                    if slots.contains_key(&(id, f)) {
                        continue;
                    }
                    let node = graph.nodes.get(id as usize).ok_or(Error::Invalid)?;
                    let instruction = match *node {
                        Node::Sphere { center, radius } => {
                            Instruction::Sphere(Sphere { center, radius })
                        }
                        Node::Box { center, half } => Instruction::Block(BoxField { center, half }),
                        Node::External { id, revision } => Instruction::External(id, revision),
                        Node::Rigid {
                            child,
                            rotation,
                            translation,
                        } => {
                            frames.push(Frame {
                                parent: f,
                                rotation,
                                translation,
                            });
                            let local = frames.len();
                            stack.push(Rotate(id, f, child, local, rotation));
                            stack.push(Visit(child, local));
                            continue;
                        }
                        Node::Union(a, b) | Node::Intersection(a, b) | Node::Difference(a, b) => {
                            let op = match node {
                                Node::Union(..) => Op::Union,
                                Node::Intersection(..) => Op::Intersection,
                                _ => Op::Difference,
                            };
                            stack.push(Combine(id, f, op, a, b));
                            stack.push(Visit(b, f));
                            stack.push(Visit(a, f));
                            continue;
                        }
                        _ => {
                            let (op, a, b) = Scalar::parse(*node)?;
                            stack.push(Work::Expression(id, f, op, a, b));
                            for child in [b, a].into_iter().flatten() {
                                stack.push(Visit(child, f));
                            }
                            continue;
                        }
                    };
                    (id, f, instruction)
                }
                Work::Expression(id, f, op, a, b) => {
                    let slot = |key| slots.get(&(key, f)).copied().ok_or(Error::Invalid);
                    (
                        id,
                        f,
                        Instruction::Scalar(op, a.map(slot).transpose()?, b.map(slot).transpose()?),
                    )
                }
                Combine(id, f, op, a, b) => (
                    id,
                    f,
                    Instruction::Boolean(
                        op,
                        *slots.get(&(a, f)).ok_or(Error::Invalid)?,
                        *slots.get(&(b, f)).ok_or(Error::Invalid)?,
                    ),
                ),
                Rotate(id, f, child, local, r) => (
                    id,
                    f,
                    Instruction::Rotate(*slots.get(&(child, local)).ok_or(Error::Invalid)?, r),
                ),
            };
            slots.insert((id, frame), tape.len());
            tape.push((frame, instruction));
        }
        Ok((
            Self {
                packed: !tape
                    .iter()
                    .any(|(_, op)| matches!(op, Instruction::External(..))),
                tape,
                frames,
                provider,
            },
            slots,
        ))
    }

    fn leaf<'b>(&'b self, ins: &'b Instruction) -> Result<&'b dyn Field, Error> {
        match ins {
            Instruction::Sphere(x) => Ok(x),
            Instruction::Block(x) => Ok(x),
            Instruction::External(id, rev) => {
                self.provider.ok_or(Error::Missing)?.resolve(*id, *rev)
            }
            _ => Err(Error::Invalid),
        }
    }

    fn evaluate(
        &self,
        point: Vec3,
        gradients: bool,
        scratch: &mut Scratch,
        cancel: &dyn Fn() -> bool,
    ) -> Result<Value, Error> {
        if !finite(point) {
            return Err(Error::Invalid);
        }
        scratch.points.clear();
        scratch.values.clear();
        scratch.points.push(point);
        for (i, f) in self.frames.iter().enumerate() {
            if i % 256 == 0 && cancel() {
                return Err(Error::Limit);
            }
            let p = at(&scratch.points, f.parent)?;
            let [x, y, z] = p;
            let [a, b, c] = f.translation;
            let v = [x - a, y - b, z - c];
            let q = transpose(f.rotation).map(|col| dot(col, v));
            if !finite(q) {
                return Err(Error::Unknown);
            }
            scratch.points.push(q);
        }
        for (i, (frame, ins)) in self.tape.iter().enumerate() {
            if i % 256 == 0 && cancel() {
                return Err(Error::Limit);
            }
            let result = match *ins {
                Instruction::Scalar(op, i, j) => op.eval(
                    at(&scratch.points, *frame)?,
                    &scratch.values,
                    i,
                    j,
                    gradients,
                )?,
                Instruction::Boolean(op, a, b) => {
                    merge(op, at(&scratch.values, a)?, at(&scratch.values, b)?)
                }
                Instruction::Rotate(a, r) => {
                    let mut v = at(&scratch.values, a)?;
                    v.grad = v.grad.map(|g| r.map(|row| dot(row, g)));
                    v
                }
                _ => {
                    let p = at(&scratch.points, *frame)?;
                    let field = self.leaf(ins)?;
                    let v = field.sample(p)?;
                    let grad = if gradients {
                        // A Boolean can ignore an unavailable derivative on its
                        // inactive branch. Hard failures abort before selection.
                        match field.gradient(p) {
                            g @ (Ok(_) | Err(Error::Unknown | Error::Unsupported)) => g,
                            Err(e) => return Err(e),
                        }
                    } else {
                        Err(Error::Unknown)
                    };
                    Value { v, grad }
                }
            };
            if !result.v.is_finite() {
                return Err(Error::Unknown);
            }
            scratch.values.push(result);
        }
        scratch.values.last().copied().ok_or(Error::Invalid)
    }

    /// Preserve input order, reuse scratch, and discard partial results on
    /// cancellation. Both cancellation and exhausted budgets return Limit.
    pub fn batch_cancellable(
        &self,
        ps: &[Vec3],
        cancel: impl Fn() -> bool,
    ) -> Result<Vec<f64>, Error> {
        if ps.len() > MAX_BATCH {
            return Err(Error::Limit);
        }
        self.ordered_batch(ps, |p| p, &cancel)
    }

    /// Indices of closed cells that might contain the specified level.
    /// Retain unknown or unsupported regions. Missing revisions, invalid
    /// data and resource exhaustion invalidate the entire result.
    pub fn candidate_cells(&self, cells: &[Aabb], level: f64) -> Result<Vec<usize>, Error> {
        if !level.is_finite() {
            return Err(Error::Invalid);
        }
        if cells.len() > MAX_BATCH {
            return Err(Error::Limit);
        }
        // An unsupported enclosure can short-circuit bounds before it sees
        // a later stale binding. Check all reachable references up front.
        if !self.packed {
            for (_, op) in &self.tape {
                if matches!(op, Instruction::External(..)) {
                    self.leaf(op)?;
                }
            }
        }
        let mut candidates = Vec::new();
        for (i, &cell) in cells.iter().enumerate() {
            match self.bounds(cell) {
                Ok(range) if range.lo > level || range.hi < level => {}
                Ok(_) | Err(Error::Unknown | Error::Unsupported) => candidates.push(i),
                Err(e) => return Err(e),
            }
        }
        Ok(candidates)
    }
}

#[derive(Default)]
struct Scratch {
    points: Vec<Vec3>,
    values: Vec<Value>,
}

#[derive(Clone, Copy)]
struct Value {
    v: f64,
    grad: Result<Vec3, Error>,
}

fn merge(op: Op, a: Value, mut b: Value) -> Value {
    if matches!(op, Op::Difference) {
        b.v = -b.v;
        b.grad = b.grad.map(|g| g.map(|v| -v));
    }
    if a.v == b.v {
        return Value {
            v: a.v,
            grad: if a.grad.as_ref().ok() == b.grad.as_ref().ok() {
                a.grad
            } else {
                Err(Error::Unknown)
            },
        };
    }
    if (a.v < b.v) == matches!(op, Op::Union) {
        a
    } else {
        b
    }
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn transpose([[a, b, c], [d, e, f], [g, h, i]]: Matrix) -> Matrix {
    [[a, d, g], [b, e, h], [c, f, i]]
}
fn at<T: Copy>(values: &[T], i: usize) -> Result<T, Error> {
    values.get(i).copied().ok_or(Error::Invalid)
}
fn finite(p: Vec3) -> bool {
    p.iter().all(|v| v.is_finite())
}

// Enclose the pullback R^T (p-t) in local coordinates. Each subtraction,
// multiplication and addition widens by one ULP under ordinary binary64
// rounding. Reject overflow instead of pruning from nonfinite bounds.
fn pullback(f: &Frame, b: Aabb) -> Result<Aabb, Error> {
    let mut out = Aabb {
        min: [0.; 3],
        max: [0.; 3],
    };
    for ((min, max), col) in out
        .min
        .iter_mut()
        .zip(&mut out.max)
        .zip(transpose(f.rotation))
    {
        let mut sum = Ivl::from(0.);
        for (((a, b), offset), c) in b.min.into_iter().zip(b.max).zip(f.translation).zip(col) {
            let shifted = Ivl::new(a, b).sub_ulp(Ivl::from(offset));
            sum = sum.add_ulp(shifted.mul_ulp(Ivl::from(c)));
        }
        *min = sum.lo;
        *max = sum.hi;
    }
    out.validate().map_err(|_| Error::Unknown)?;
    Ok(out)
}

impl Field for Evaluator<'_> {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        self.evaluate(p, false, &mut Scratch::default(), &|| false)
            .map(|x| x.v)
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        let g = self
            .evaluate(p, true, &mut Scratch::default(), &|| false)?
            .grad?;
        if finite(g) {
            Ok(g)
        } else {
            Err(Error::Unknown)
        }
    }
    fn batch(&self, ps: &[Vec3]) -> Result<Vec<f64>, Error> {
        self.batch_cancellable(ps, || false)
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        b.validate()?;
        let mut boxes = Vec::with_capacity(self.frames.len() + 1);
        boxes.push(b);
        for f in &self.frames {
            boxes.push(pullback(f, at(&boxes, f.parent)?)?);
        }
        let mut ranges = Vec::<Interval>::with_capacity(self.tape.len());
        for (frame, ins) in &self.tape {
            let range = match *ins {
                Instruction::Scalar(op, i, j) => op.range(at(&boxes, *frame)?, &ranges, i, j)?,
                Instruction::Boolean(op, i, j) => {
                    let a = at(&ranges, i)?;
                    let b = at(&ranges, j)?;
                    match op {
                        Op::Union => Interval {
                            lo: a.lo.min(b.lo),
                            hi: a.hi.min(b.hi),
                        },
                        Op::Intersection => Interval {
                            lo: a.lo.max(b.lo),
                            hi: a.hi.max(b.hi),
                        },
                        Op::Difference => Interval {
                            lo: a.lo.max(-b.hi),
                            hi: a.hi.max(-b.lo),
                        },
                    }
                }
                Instruction::Rotate(i, _) => at(&ranges, i)?,
                _ => self.leaf(ins)?.bounds(at(&boxes, *frame)?)?,
            };
            if !range.lo.is_finite() || !range.hi.is_finite() || range.lo > range.hi {
                return Err(Error::Unknown);
            }
            ranges.push(range);
        }
        ranges.last().copied().ok_or(Error::Invalid)
    }
}

#[cfg(test)]
mod tests;
