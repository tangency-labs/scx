// Written for solidcorex.
//! Split a sign query into reusable scalar fields and a postfix Boolean program.
//!
//! The split exposes competing surfaces at an extremum. A scalar field can
//! still contain a crease, for instance under a nonlinear function. Nothing
//! here certifies smoothness, a regular boundary or a distance bound.
use crate::{Error, Graph, GraphBuilder, Id, NODE_LIMIT, Node, charge};
use scx_num::budget::{Budget, Stop};
use std::collections::{BTreeMap, BTreeSet};

/// Limit on distinct scalar fields, including a complement's constant if needed.
pub const FIELD_LIMIT: usize = 64;
/// Limit on postfix instructions, counting every use of a shared field.
pub const OP_LIMIT: usize = 255;

/// One instruction. Binary operations pop the right operand first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    /// Push the signed sample of this field in [`Supports::fields`].
    Field(usize),
    /// Minimum of the operands.
    Union,
    /// Maximum of the operands.
    Intersection,
    /// Maximum of the left operand and the negated right operand.
    Difference,
}

/// A complete sign query. Each support is itself an ordinary portable graph.
#[derive(Clone, Debug, PartialEq)]
pub struct Supports {
    /// Evaluate each graph at the same point with the original provider bindings.
    pub fields: Vec<Graph>,
    /// Evaluate these instructions in order. Exactly one result remains.
    pub program: Vec<Op>,
}

/// Lower the reachable root of a validated field graph into sign supports.
///
/// For finite evaluations the result has the same interior, exterior and
/// zeros as the input in real arithmetic. In particular, difference uses
/// negation on **values**: negating a zero leaves a zero. A box at a Boolean
/// operand becomes six half spaces, but a box in arithmetic retains its
/// distance formula, and so does a box under a [`Node::Rigid`] or [`Node::Neg`].
/// Neither magnitudes nor gradients are promised to match.
///
/// Evaluate **all** supports and propagate errors before combining signs.
/// A lifted arithmetic operation can fail on a branch that would not win
/// in the original query. Such a failure is not evidence for either sign.
///
/// Errors include invalid input, cancellation and exhausted work. Expansion
/// also returns [`Error::Limit`] beyond [`FIELD_LIMIT`], [`OP_LIMIT`] or
/// [`NODE_LIMIT`] additional nodes or total emitted support nodes.
pub fn lower(graph: &Graph, budget: &mut Budget, stop: &Stop) -> Result<Supports, Error> {
    charge(budget, stop, graph.nodes.len() as u64)?;
    graph.validate()?;
    let mut pass = Pass {
        arena: Vec::with_capacity(graph.nodes.len()),
        budget,
        stop,
        out: Supports {
            fields: Vec::new(),
            program: Vec::new(),
        },
        seen: BTreeMap::new(),
        total: 0,
        background: None,
        input: graph.nodes.len(),
    };
    for &node in &graph.nodes {
        pass.push(node)?;
    }
    pass.expand(graph.root)?;
    Ok(pass.out)
}

// Descend through a monotone argument. The sign of its derivative decides
// whether minimum becomes maximum. Do not reassociate, cancel or rescale
// arithmetic, even for literal factors.
#[derive(Clone, Copy)]
struct Path {
    child: Id,
    right: bool,
    decreasing: bool,
}

#[derive(Clone, Copy)]
enum Route {
    Stop,
    Through(Path),
    Split,
}

struct Pass<'a> {
    arena: Vec<(Node, Route)>,
    budget: &'a mut Budget,
    stop: &'a Stop,
    out: Supports,
    seen: BTreeMap<Vec<u8>, (usize, bool)>,
    total: usize,
    background: Option<usize>,
    input: usize,
}

impl Pass<'_> {
    fn get(&self, id: Id) -> Result<(Node, Route), Error> {
        self.arena.get(id as usize).copied().ok_or(Error::Defect)
    }

    fn route(&self, node: Node) -> Result<Route, Error> {
        let through = |child, right, decreasing| -> Result<Route, Error> {
            Ok(if matches!(self.get(child)?.1, Route::Stop) {
                Route::Stop
            } else {
                Route::Through(Path {
                    child,
                    right,
                    decreasing,
                })
            })
        };
        let scale = |child, scalar, right| match self.get(scalar)?.0 {
            Node::Constant(k) if k != 0. => through(child, right, k < 0.),
            _ => Ok(Route::Stop),
        };
        match node {
            Node::Union(..) | Node::Intersection(..) | Node::Difference(..) | Node::Abs(_) => {
                Ok(Route::Split)
            }
            Node::Neg(a) => through(a, false, true),
            Node::Rigid { child, .. } => through(child, false, false),
            Node::Add(a, b) | Node::Sub(a, b) => {
                if matches!(self.get(a)?.1, Route::Stop) {
                    through(b, true, matches!(node, Node::Sub(..)))
                } else {
                    through(a, false, false)
                }
            }
            Node::Mul(a, b) if matches!(self.get(a)?.0, Node::Constant(_)) => scale(b, a, true),
            Node::Mul(a, b) | Node::Div(a, b) => scale(a, b, false),
            _ => Ok(Route::Stop),
        }
    }

    fn push(&mut self, node: Node) -> Result<Id, Error> {
        charge(self.budget, self.stop, 1)?;
        let count = self.arena.len();
        if count >= self.input + NODE_LIMIT {
            return Err(Error::Limit);
        }
        let route = self.route(node)?;
        self.arena.push((node, route));
        Id::try_from(count).map_err(|_| Error::Limit)
    }

    fn emit(&mut self, op: Op) -> Result<(), Error> {
        charge(self.budget, self.stop, 1)?;
        if self.out.program.len() >= OP_LIMIT {
            return Err(Error::Limit);
        }
        self.out.program.push(op);
        Ok(())
    }

    fn expand(&mut self, root: Id) -> Result<(), Error> {
        enum Task {
            Visit(Id),
            Combine(Op),
        }
        let mut todo = vec![Task::Visit(root)];
        while let Some(task) = todo.pop() {
            charge(self.budget, self.stop, 1)?;
            if todo.len() >= OP_LIMIT {
                return Err(Error::Limit);
            }
            match task {
                Task::Combine(op) => self.emit(op)?,
                Task::Visit(id) => match self.get(id)? {
                    (Node::Box { center, half }, _) => self.planes(center, half)?,
                    (_, Route::Stop) => self.leaf(id)?,
                    _ => {
                        let (a, b, op) = self.split(id)?;
                        todo.extend([Task::Combine(op), Task::Visit(b), Task::Visit(a)]);
                    }
                },
            }
        }
        Ok(())
    }

    fn split(&mut self, mut id: Id) -> Result<(Id, Id, Op), Error> {
        let mut path = Vec::new();
        while let (node, Route::Through(edge)) = self.get(id)? {
            charge(self.budget, self.stop, 1)?;
            path.push((node, edge));
            id = edge.child;
        }
        let (mut a, mut b, mut op) = match self.get(id)?.0 {
            Node::Union(a, b) => (a, b, Op::Union),
            Node::Intersection(a, b) => (a, b, Op::Intersection),
            Node::Difference(a, b) => (a, b, Op::Difference),
            Node::Abs(a) => (a, a, Op::Difference),
            _ => return Err(Error::Defect),
        };
        if !path.is_empty() && op == Op::Difference {
            b = self.push(Node::Neg(b))?;
            op = Op::Intersection;
        }
        for (node, edge) in path.into_iter().rev() {
            let wrap = |id| {
                map_inputs(node, |old, right| {
                    Ok(if right == edge.right { id } else { old })
                })
            };
            a = self.push(wrap(a)?)?;
            b = self.push(wrap(b)?)?;
            if edge.decreasing {
                op = if op == Op::Union {
                    Op::Intersection
                } else {
                    Op::Union
                };
            }
        }
        Ok((a, b, op))
    }

    // Replace a box only where its sign is observed. Form (p-c) before
    // subtracting h: folding c+h can lose h for a box far from the origin.
    fn planes(&mut self, center: [f64; 3], half: [f64; 3]) -> Result<(), Error> {
        let mut first = true;
        for ((axis, c), h) in [Node::X, Node::Y, Node::Z]
            .into_iter()
            .zip(center)
            .zip(half)
        {
            let coord = self.push(axis)?;
            let origin = self.push(Node::Constant(c))?;
            let delta = self.push(Node::Sub(coord, origin))?;
            let opposite = self.push(Node::Neg(delta))?;
            let extent = self.push(Node::Constant(h))?;
            for d in [delta, opposite] {
                let plane = self.push(Node::Sub(d, extent))?;
                self.leaf(plane)?;
                if !first {
                    self.emit(Op::Intersection)?;
                }
                first = false;
            }
        }
        Ok(())
    }

    // Retain reachable nodes in topological order. A shared subgraph stays
    // shared even under a transform, whose coordinate frame is explicit.
    fn compact(&mut self, id: Id) -> Result<Graph, Error> {
        let mut live = BTreeSet::new();
        let mut pending = vec![id];
        while let Some(k) = pending.pop() {
            charge(self.budget, self.stop, 1)?;
            if live.insert(k) {
                if live.len() > NODE_LIMIT {
                    return Err(Error::Limit);
                }
                map_inputs(self.get(k)?.0, |child, _| {
                    pending.push(child);
                    Ok(child)
                })?;
            }
        }
        let mut ids = BTreeMap::new();
        let mut out = GraphBuilder::new();
        for k in live {
            charge(self.budget, self.stop, 1)?;
            let node = map_inputs(self.get(k)?.0, |child, _| {
                ids.get(&child).copied().ok_or(Error::Defect)
            })?;
            ids.insert(k, out.push(node)?);
        }
        out.finish(ids.get(&id).copied().ok_or(Error::Defect)?)
    }

    fn register(&mut self, graph: Graph) -> Result<usize, Error> {
        let index = self.out.fields.len();
        self.total += graph.nodes.len();
        if index >= FIELD_LIMIT || self.total > NODE_LIMIT {
            return Err(Error::Limit);
        }
        self.out.fields.push(graph);
        Ok(index)
    }

    // A comparison and its reverse describe one zero set. Use the first
    // orientation as the field. Only complement a later use, by taking
    // the difference from an everywhere-negative field. In particular,
    // do not reverse a strict comparison at a zero.
    fn leaf(&mut self, id: Id) -> Result<(), Error> {
        let mut root = id;
        let mut negative = false;
        while let Node::Neg(child) = self.get(root)?.0 {
            charge(self.budget, self.stop, 1)?;
            negative = !negative;
            root = child;
        }
        let mut graph = self.compact(root)?;
        let original = *graph.nodes.last().ok_or(Error::Defect)?;
        let invert = negative;
        if let Node::Sub(a, b) = original
            && a > b
        {
            *graph.nodes.last_mut().ok_or(Error::Defect)? = Node::Sub(b, a);
            negative = !negative;
        }
        charge(self.budget, self.stop, graph.nodes.len() as u64)?;
        let key = graph.to_bytes()?;
        if let Some(&(index, first)) = self.seen.get(&key) {
            if negative != first {
                let background = if let Some(i) = self.background {
                    i
                } else {
                    let i = self.register(Graph {
                        nodes: vec![Node::Constant(-1.)],
                        root: 0,
                    })?;
                    self.background = Some(i);
                    i
                };
                self.emit(Op::Field(background))?;
                self.emit(Op::Field(index))?;
                return self.emit(Op::Difference);
            }
            return self.emit(Op::Field(index));
        }
        *graph.nodes.last_mut().ok_or(Error::Defect)? = original;
        if invert {
            graph.nodes.push(Node::Neg(graph.root));
            graph.root += 1;
        }
        let index = self.register(graph)?;
        self.seen.insert(key, (index, negative));
        self.emit(Op::Field(index))
    }
}

fn map_inputs(
    mut node: Node,
    mut f: impl FnMut(Id, bool) -> Result<Id, Error>,
) -> Result<Node, Error> {
    match &mut node {
        Node::Union(a, b)
        | Node::Intersection(a, b)
        | Node::Difference(a, b)
        | Node::Add(a, b)
        | Node::Sub(a, b)
        | Node::Mul(a, b)
        | Node::Div(a, b) => {
            *a = f(*a, false)?;
            *b = f(*b, true)?;
        }
        Node::Rigid { child: a, .. }
        | Node::Neg(a)
        | Node::Abs(a)
        | Node::Sqrt(a)
        | Node::Sin(a)
        | Node::Cos(a) => {
            *a = f(*a, false)?;
        }
        Node::Sphere { .. }
        | Node::Box { .. }
        | Node::External { .. }
        | Node::Constant(_)
        | Node::X
        | Node::Y
        | Node::Z => {}
    }
    Ok(node)
}

#[cfg(test)]
mod tests;
