// Written for solidcorex. Apache-2.0.
//! What a case script declares: its parameters, the recipe of shapes it builds, what it
//! expects of them, and its sweeps and gate points. A script run builds only this
//! description; [`crate::run`] evaluates it, so declaring a case costs no kernel work.

use std::collections::{BTreeMap, BTreeSet};

/// A parameter's value at a point.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// A number.
    Num(f64),
    /// One of a choice's options.
    Text(String),
}

impl Value {
    /// The value as a point's key writes it: a number in its shortest round-trip form.
    #[must_use]
    pub fn text(&self) -> String {
        match self {
            Self::Num(x) => format!("{x:?}"),
            Self::Text(s) => s.clone(),
        }
    }
}

/// A point of a case: a value for some of its parameters (the rest take their defaults).
pub type Point = BTreeMap<String, Value>;

/// What a parameter may take.
#[derive(Debug, Clone, PartialEq)]
pub enum Range {
    /// A number in `[min, max]`, in `unit`.
    Number {
        /// The least value.
        min: f64,
        /// The greatest value.
        max: f64,
        /// The unit, as text ("mm", "deg").
        unit: String,
    },
    /// One of these options.
    Choice(Vec<String>),
}

/// A parameter a script declares with `param` or `choice`.
#[derive(Debug, Clone, PartialEq)]
pub struct Param {
    /// Its name.
    pub name: String,
    /// Its value when a point does not give one.
    pub default: Value,
    /// What it may take.
    pub range: Range,
}

impl Param {
    /// Whether `v` is a value this parameter may take.
    #[must_use]
    pub fn admits(&self, v: &Value) -> bool {
        match (&self.range, v) {
            (Range::Number { min, max, .. }, Value::Num(x)) => (*min..=*max).contains(x),
            (Range::Choice(options), Value::Text(s)) => options.contains(s),
            _ => false,
        }
    }
}

/// A placement: the origin, the z axis and a hint for the x axis (the frame's x is the hint
/// made square to z).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    /// The origin.
    pub origin: [f64; 3],
    /// The z axis.
    pub z: [f64; 3],
    /// The x axis hint.
    pub x: [f64; 3],
}

/// A Boolean.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// What is in either.
    Union,
    /// What is in the first and not the second.
    Subtract,
    /// What is in both.
    Intersect,
}

/// A blend's section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendKind {
    /// A round of the given radius.
    Round,
    /// An equal-distance chamfer.
    Chamfer,
}

/// One shape of the recipe. Operands are earlier nodes, by index.
#[derive(Debug, Clone, PartialEq)]
pub enum Node {
    /// A cylinder of `radius` about the place's z axis from `z = 0` to `z = height`.
    Cylinder {
        /// Its placement.
        at: Place,
        /// Its radius.
        radius: f64,
        /// Its height.
        height: f64,
    },
    /// A sphere of `radius` about the place's origin: its poles on the place's z axis, its
    /// seam the meridian through its x axis.
    Sphere {
        /// Its placement.
        at: Place,
        /// Its radius.
        radius: f64,
    },
    /// The box `[0, size]` in the place's coordinates.
    Block {
        /// Its placement.
        at: Place,
        /// Its sizes along x, y and z.
        size: [f64; 3],
    },
    /// A Boolean of two earlier shapes.
    Boolean {
        /// Which.
        op: Op,
        /// The body edited.
        a: usize,
        /// The tool.
        b: usize,
    },
    /// A blend of `body`'s edges chosen by origin: those between a face descended from a
    /// primitive of `from.0` and a face descended from a primitive of `from.1`.
    Blend {
        /// The body blended.
        body: usize,
        /// The two shapes whose descendants' common edges are blended.
        from: (usize, usize),
        /// Round or chamfer.
        kind: BlendKind,
        /// The radius or chamfer distance.
        size: f64,
    },
}

/// What a script expects of one shape.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Expect {
    /// The shape.
    pub node: usize,
    /// Whether the full check must find nothing and leave nothing undecided.
    pub clean: bool,
    /// The face count.
    pub faces: Option<usize>,
    /// The edge count.
    pub edges: Option<usize>,
    /// The vertex count.
    pub vertices: Option<usize>,
}

/// A grid sweep: every combination of each axis' values.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    /// Its name.
    pub name: String,
    /// The values of each parameter swept.
    pub axes: BTreeMap<String, Vec<Value>>,
}

impl Sweep {
    /// The points of the grid, the last axis (by name) varying fastest.
    #[must_use]
    pub fn points(&self) -> Vec<Point> {
        let mut out = vec![Point::new()];
        for (name, values) in &self.axes {
            out = out
                .into_iter()
                .flat_map(|p| {
                    values.iter().map(move |v| {
                        let mut q = p.clone();
                        q.insert(name.clone(), v.clone());
                        q
                    })
                })
                .collect();
        }
        out
    }
}

/// A case as one run of its script declared it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Case {
    /// Its name.
    pub name: String,
    /// What it builds.
    pub about: String,
    /// Its parameters, in the order declared.
    pub params: Vec<Param>,
    /// The values the run used, every parameter's.
    pub point: Point,
    /// The recipe.
    pub nodes: Vec<Node>,
    /// The expectations.
    pub expects: Vec<Expect>,
    /// The shape shown (the last `show`), else the last shape.
    pub show: Option<usize>,
    /// The sweeps.
    pub sweeps: Vec<Sweep>,
    /// The gate points.
    pub gates: Vec<Point>,
}

impl Case {
    /// The primitives (cylinders, spheres and boxes) in `node`'s tree.
    #[must_use]
    pub fn primitives(&self, node: usize) -> BTreeSet<usize> {
        let mut out = BTreeSet::new();
        let mut todo = vec![node];
        while let Some(n) = todo.pop() {
            match self.nodes.get(n) {
                Some(Node::Cylinder { .. } | Node::Sphere { .. } | Node::Block { .. }) => {
                    out.insert(n);
                }
                Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
                Some(Node::Blend { body, .. }) => todo.push(*body),
                None => {}
            }
        }
        out
    }

    /// The shape a report describes: the one shown, else the last.
    #[must_use]
    pub fn shown(&self) -> Option<usize> {
        self.show.or_else(|| self.nodes.len().checked_sub(1))
    }
}

#[cfg(test)]
mod tests {
    use super::{Sweep, Value};
    use std::collections::BTreeMap;

    #[test]
    fn a_grid_is_every_combination() {
        let mut axes = BTreeMap::new();
        axes.insert("a".to_string(), vec![Value::Num(1.0), Value::Num(2.0)]);
        axes.insert(
            "b".to_string(),
            vec![
                Value::Text("x".into()),
                Value::Text("y".into()),
                Value::Text("z".into()),
            ],
        );
        let s = Sweep {
            name: "g".into(),
            axes,
        };
        let p = s.points();
        assert_eq!(p.len(), 6);
        assert_eq!(
            p.get(1).and_then(|q| q.get("b")),
            Some(&Value::Text("y".into()))
        );
    }
}
