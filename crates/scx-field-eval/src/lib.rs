//! Reference CPU evaluator for SCX field graphs.
//!
//! Compilation visits only reachable nodes. A shared child is evaluated once
//! per coordinate frame, since different instances can ask about different points.
//! Bounds describe field values, not necessarily Euclidean distance.
#![forbid(unsafe_code)]

use scx_field::{Aabb, BoxField, Error, Field, Graph, Id, Interval, Node, Provider, Sphere, Vec3};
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
    tape: Vec<(usize, Instruction)>,
    frames: Vec<Frame>,
    provider: Option<&'a dyn Provider>,
}

impl<'a> Evaluator<'a> {
    /// Build a bounded plan without recursing on user-supplied graph depth.
    pub fn new(graph: &Graph, provider: Option<&'a dyn Provider>) -> Result<Self, Error> {
        // A pending instruction points to child keys rather than tape offsets.
        enum Work {
            Visit(Id, usize),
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
                    };
                    (id, f, instruction)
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
        Ok(Self {
            tape,
            frames,
            provider,
        })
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
                        field.gradient(p)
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
        let mut scratch = Scratch::default();
        ps.iter()
            .map(|&p| self.evaluate(p, false, &mut scratch, &cancel).map(|x| x.v))
            .collect()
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
        for (((a, b), offset), c) in b.min.into_iter().zip(b.max).zip(f.translation).zip(col) {
            if c == 0. {
                continue;
            }
            let lo = (a - offset).next_down();
            let hi = (b - offset).next_up();
            let (l, h) = if c < 0. { (hi, lo) } else { (lo, hi) };
            *min = (*min + (c * l).next_down()).next_down();
            *max = (*max + (c * h).next_up()).next_up();
        }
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
