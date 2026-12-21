// Written for solidcorex.
//! Straight-line specialization. Keep logical placement identity separate
//! from physical registers so sharing never changes admission or cutoff.
use super::{Error, Graph, Node, SampleWork, scalar, vec3};
use scx_field::Id;
use std::collections::{BTreeMap, btree_map::Entry};
use std::fmt::Write;

// The indirect queue multiplies this by a chunk of at most 65,536 points.
// The cap also bounds source generation for exponentially nested instances.
const MAX_INSTRUCTIONS: usize = 2048;

#[derive(Default)]
struct Program {
    frames: Vec<usize>,
    // Each right-hand side contains only a bounded number of already named
    // operands. Equal strings therefore mean identical f32 computations.
    registers: BTreeMap<String, usize>,
    body: String,
}

impl Program {
    fn emit(&mut self, expr: String) -> Result<usize, Error> {
        // r0 is the incoming point.
        let next = self.registers.len() + 1;
        match self.registers.entry(expr) {
            Entry::Occupied(e) => Ok(*e.get()),
            Entry::Vacant(e) => {
                writeln!(self.body, "    let r{next} = {};", e.key()).map_err(|_| Error::Limit)?;
                Ok(*e.insert(next))
            }
        }
    }
}

// The graph validator checks syntax and binary64 inputs. Also check GPU
// capability and f32 encodability on unused nodes before dropping them.
fn supported(node: Node) -> Result<(), Error> {
    let check = |x| super::checked_scalar(x).map(|_| ());
    match node {
        Node::Constant(x) => check(x),
        Node::Sphere { center, radius } => center.into_iter().chain([radius]).try_for_each(check),
        Node::Box { center, half } => center.into_iter().chain(half).try_for_each(check),
        Node::Rigid {
            rotation,
            translation,
            ..
        } => rotation
            .into_iter()
            .flatten()
            .chain(translation)
            .try_for_each(check),
        Node::External { .. } => Err(Error::Unsupported),
        _ => Ok(()),
    }
}

type Key = (Id, usize);

// All graph edges point to earlier node IDs. Sorting by ID first lets us
// emit children before parents even when they use different local points.
// Map each logical instruction to the frame in which it reads its operands.
fn discover(graph: &Graph, program: &mut Program) -> Result<BTreeMap<Key, usize>, Error> {
    let mut frames = vec![0];
    let mut plan = BTreeMap::new();
    let mut pending = vec![(graph.root, 0)];
    while let Some((id, frame)) = pending.pop() {
        if plan.contains_key(&(id, frame)) {
            continue;
        }
        if plan.len() == MAX_INSTRUCTIONS {
            return Err(Error::Limit);
        }
        let mut operand_frame = frame;
        match *graph.nodes.get(id as usize).ok_or(Error::Invalid)? {
            Node::Rigid {
                child,
                rotation: [x, y, z],
                translation,
            } => {
                // WGSL forms columns from the stored rows, giving Rᵀ(p − t).
                let parent = frames.get(frame).ok_or(Error::Defect)?;
                let expr = format!(
                    "mat3x3<f32>({}, {}, {}) * (r{parent} - {})",
                    vec3(x)?,
                    vec3(y)?,
                    vec3(z)?,
                    vec3(translation)?
                );
                operand_frame = frames.len();
                frames.push(program.emit(expr)?);
                pending.push((child, operand_frame));
            }
            Node::Add(a, b)
            | Node::Sub(a, b)
            | Node::Mul(a, b)
            | Node::Div(a, b)
            | Node::Union(a, b)
            | Node::Intersection(a, b)
            | Node::Difference(a, b) => {
                pending.extend([(a, frame), (b, frame)]);
            }
            Node::Neg(a) | Node::Abs(a) | Node::Sqrt(a) | Node::Sin(a) | Node::Cos(a) => {
                pending.push((a, frame));
            }
            Node::X
            | Node::Y
            | Node::Z
            | Node::Constant(_)
            | Node::Sphere { .. }
            | Node::Box { .. } => {}
            Node::External { .. } => return Err(Error::Unsupported),
        }
        plan.insert((id, frame), operand_frame);
    }
    program.frames = frames;
    Ok(plan)
}

pub(super) fn lower(graph: &Graph) -> Result<(String, SampleWork), Error> {
    if graph.nodes.len() > MAX_INSTRUCTIONS {
        return Err(Error::Limit);
    }
    graph.validate()?;
    graph.nodes.iter().copied().try_for_each(supported)?;
    let mut program = Program::default();
    let plan = discover(graph, &mut program)?;
    let work = SampleWork::new(u32::try_from(plan.len()).map_err(|_| Error::Limit)?)?;
    let mut slots = BTreeMap::new();
    for (key @ (id, frame), operand_frame) in plan {
        let p = program.frames.get(frame).ok_or(Error::Defect)?;
        let read = |child| {
            slots
                .get(&(child, operand_frame))
                .copied()
                .ok_or(Error::Defect)
        };
        let expr = match *graph.nodes.get(id as usize).ok_or(Error::Invalid)? {
            Node::X => format!("r{p}.x"),
            Node::Y => format!("r{p}.y"),
            Node::Z => format!("r{p}.z"),
            Node::Constant(x) => scalar(x)?,
            Node::Add(a, b) => format!("checked_add(r{}, r{})", read(a)?, read(b)?),
            Node::Sub(a, b) => format!("checked_add(r{}, -r{})", read(a)?, read(b)?),
            Node::Mul(a, b) => format!("checked_mul(r{}, r{})", read(a)?, read(b)?),
            Node::Div(a, b) => format!("checked_div(r{}, r{})", read(a)?, read(b)?),
            Node::Neg(a) => format!("-r{}", read(a)?),
            Node::Abs(a) => format!("abs(r{})", read(a)?),
            Node::Sqrt(a) => format!("checked_sqrt(r{})", read(a)?),
            Node::Sin(a) => format!("sin(trig_argument(r{}))", read(a)?),
            Node::Cos(a) => format!("cos(trig_argument(r{}))", read(a)?),
            Node::Sphere { center, radius } => format!(
                "scaled_length(r{p} - {}) - {}",
                vec3(center)?,
                scalar(radius)?
            ),
            Node::Box { center, half } => {
                format!("box_value(abs(r{p} - {}) - {})", vec3(center)?, vec3(half)?)
            }
            Node::Union(a, b) => format!("min(r{}, r{})", read(a)?, read(b)?),
            Node::Intersection(a, b) => format!("max(r{}, r{})", read(a)?, read(b)?),
            Node::Difference(a, b) => format!("max(r{}, -r{})", read(a)?, read(b)?),
            Node::Rigid { child, .. } => {
                let slot = read(child)?;
                slots.insert(key, slot);
                continue;
            }
            Node::External { .. } => return Err(Error::Unsupported),
        };
        slots.insert(key, program.emit(expr)?);
    }
    let root = slots.get(&(graph.root, 0)).ok_or(Error::Defect)?;
    writeln!(program.body, "    return r{root};").map_err(|_| Error::Limit)?;
    Ok((program.body, work))
}
