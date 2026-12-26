// Written for solidcorex.
//! Reference CPU evaluator for SCX field graphs.
//!
//! Compilation visits only reachable nodes. A shared child is evaluated once
//! per coordinate frame, since different instances can ask about different points.
//! Bounds describe field values, not necessarily Euclidean distance.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod axis;
mod roots;
pub use roots::{EdgeRoots, isolate_axis_edge};
mod budgeted;
mod query;
mod regional;
pub mod render;
pub use query::{Answer, BatchQueryError, QueryError, Sample};
pub use regional::Regional;
#[cfg(test)]
mod conformance;
mod distance;
pub use distance::{DistanceWitness, ZeroDistance};
mod enclosure;
mod interference;
mod lanes;
pub use interference::{Interference, interference, interference_with_budget};
mod measure;
pub use measure::{VolumeReport, volume_enclosure, volume_enclosure_with_budget};
mod scalar;
mod study;
pub use study::Study;
type Slots = BTreeMap<(Id, usize), usize>;
use scalar::Scalar;
use scx_field::{Aabb, BoxField, Error, Field, Graph, Id, Interval, Node, Provider, Sphere, Vec3};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
type Meter<'a> = Option<(&'a mut Budget, &'a Stop)>;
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
    node: Id,
    parent: usize,
    rotation: Matrix,
    translation: Vec3,
}

/// A reusable plan. The provider is queried by revision at evaluation time.
pub struct Evaluator<'a> {
    packed: bool,
    continuous_when_defined: bool,
    tape: Vec<(usize, Instruction, Id)>,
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
        let mut continuous_when_defined = true;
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
                                node: id,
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
            continuous_when_defined &= instruction.continuous_when_defined();
            tape.push((frame, instruction, id));
        }
        Ok((
            Self {
                continuous_when_defined,
                packed: !tape
                    .iter()
                    .any(|(_, op, _)| matches!(op, Instruction::External(..))),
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
        mut meter: Meter,
    ) -> Result<Value, Error> {
        scratch.node = None;
        self.admit_point(point, &mut meter)?;
        self.evaluate_admitted(point, gradients, scratch, cancel, meter, None)
    }

    fn admit_point(&self, point: Vec3, meter: &mut Meter) -> Result<(), Error> {
        if !finite(point) {
            return Err(Error::Invalid);
        }
        if let Some((budget, stop)) = meter {
            scx_field::charge(budget, stop, self.tape.len() as u64)?;
        }
        Ok(())
    }

    // The typed batch binds external instructions once in tape order.
    // Restart the cursor even if the preceding point stopped at a singularity.
    fn evaluate_admitted(
        &self,
        point: Vec3,
        gradients: bool,
        scratch: &mut Scratch,
        cancel: &dyn Fn() -> bool,
        mut meter: Meter,
        bindings: Option<&[&dyn Field]>,
    ) -> Result<Value, Error> {
        let mut fields = bindings.map(<[_]>::iter);
        scratch.points.clear();
        scratch.values.clear();
        scratch.points.push(point);
        for (i, f) in self.frames.iter().enumerate() {
            if i % 32 == 0 && cancel() {
                return Err(Error::Cancelled);
            }
            scratch.node = Some(f.node);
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
        for (i, (frame, ins, id)) in self.tape.iter().enumerate() {
            if i % 32 == 0 && cancel() {
                return Err(Error::Cancelled);
            }
            scratch.node = Some(*id);
            let mut result = match *ins {
                Instruction::Scalar(op, i, j) => op.eval(
                    *id,
                    at(&scratch.points, *frame)?,
                    &scratch.values,
                    i,
                    j,
                    gradients,
                )?,
                Instruction::Boolean(op, a, b) => {
                    merge(*id, op, at(&scratch.values, a)?, at(&scratch.values, b)?)
                }
                Instruction::Rotate(a, r) => {
                    let mut v = at(&scratch.values, a)?;
                    v.grad = v.grad.map(|g| r.map(|row| dot(row, g)));
                    v
                }
                _ => {
                    let p = at(&scratch.points, *frame)?;
                    let field = match (&mut fields, ins) {
                        (Some(fields), Instruction::External(..)) => {
                            *fields.next().ok_or(Error::Defect)?
                        }
                        _ => self.leaf(ins)?,
                    };
                    let mut external = meter
                        .as_mut()
                        .filter(|_| matches!(ins, Instruction::External(..)));
                    let v = match &mut external {
                        Some((budget, stop)) => field.sample_with(p, budget, stop)?,
                        None => field.sample(p)?,
                    };
                    let grad = if gradients {
                        // A Boolean can ignore an unavailable derivative on its
                        // inactive branch. Hard failures abort before selection.
                        let derivative = match external {
                            Some((budget, stop)) => field.gradient_with(p, budget, stop),
                            None => field.gradient(p),
                        };
                        match derivative {
                            g @ (Ok(_) | Err(Error::Unknown | Error::Unsupported)) => g,
                            Err(e) => return Err(e),
                        }
                    } else {
                        Err(Error::Unknown)
                    };
                    Value {
                        v,
                        grad: grad.map_err(|cause| GradientError { node: *id, cause }),
                    }
                }
            };
            if !result.v.is_finite() {
                return Err(Error::Unknown);
            }
            // A finite value can have a nonfinite derivative. Retain its origin
            // until Boolean selection determines whether the branch contributes.
            if gradients && result.grad.is_ok_and(|g| !finite(g)) {
                result.grad = Err(GradientError::unknown(*id));
            }
            scratch.values.push(result);
        }
        scratch.values.last().copied().ok_or(Error::Invalid)
    }

    /// Preserve input order, reuse scratch, and discard partial results on
    /// cancellation. Cancellation returns `Error::Cancelled`.
    pub fn batch_cancellable(
        &self,
        ps: &[Vec3],
        cancel: impl Fn() -> bool,
    ) -> Result<Vec<f64>, Error> {
        if ps.len() > MAX_BATCH {
            return Err(Error::Limit);
        }
        let values = self.ordered_batch(ps, |p| p, &cancel)?;
        if cancel() {
            return Err(Error::Cancelled);
        }
        Ok(values)
    }

    /// Indices of closed cells that might contain the specified level.
    /// Retain unknown or unsupported regions. Missing revisions, invalid
    /// data and resource exhaustion invalidate the entire result.
    pub fn candidate_cells(&self, cells: &[Aabb], level: f64) -> Result<Vec<usize>, Error> {
        self.prune(cells, level, None)
    }

    /// Filter cells using the same budget for traversal, bounds and providers.
    pub fn candidate_cells_with_budget(
        &self,
        cells: &[Aabb],
        level: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<usize>, Error> {
        completed(self.prune(cells, level, Some((budget, stop))), stop)
    }

    fn prune(&self, cells: &[Aabb], level: f64, mut meter: Meter) -> Result<Vec<usize>, Error> {
        if !level.is_finite() {
            return Err(Error::Invalid);
        }
        if cells.len() > MAX_BATCH {
            return Err(Error::Limit);
        }
        // An empty cell list must still reject stale bindings.
        if cells.is_empty() && !self.packed {
            if let Some((budget, stop)) = &mut meter {
                scx_field::charge(budget, stop, self.tape.len() as u64)?;
            }
            self.resolve_externals(&meter)?;
        }
        let mut candidates = Vec::new();
        for (i, &cell) in cells.iter().enumerate() {
            let range = match &mut meter {
                Some((budget, stop)) => self.bounds_with(cell, budget, stop),
                None => self.bounds(cell),
            };
            match range {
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
    node: Option<Id>,
    points: Vec<Vec3>,
    values: Vec<Value>,
}

// Soft gradient failures travel with the selected tape value. Hard failures
// still abort evaluation immediately at the failing instruction.
#[derive(Clone, Copy)]
struct GradientError {
    node: Id,
    cause: Error,
}

impl GradientError {
    fn unknown(node: Id) -> Self {
        Self {
            node,
            cause: Error::Unknown,
        }
    }
}

// The Field interface exposes only the cause. Typed queries retain the node.
impl From<GradientError> for Error {
    fn from(error: GradientError) -> Self {
        error.cause
    }
}

#[derive(Clone, Copy)]
struct Value {
    v: f64,
    grad: Result<Vec3, GradientError>,
}

fn merge(id: Id, op: Op, a: Value, mut b: Value) -> Value {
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
                Err(GradientError::unknown(id))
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

impl Field for Evaluator<'_> {
    fn axis_regular_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<bool, Error> {
        completed(self.axis_regular(b, budget, stop), stop)
    }
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        self.evaluate(p, false, &mut Scratch::default(), &|| false, None)
            .map(|x| x.v)
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        self.evaluate(p, true, &mut Scratch::default(), &|| false, None)?
            .grad
            .map_err(Error::from)
    }
    fn batch(&self, ps: &[Vec3]) -> Result<Vec<f64>, Error> {
        self.batch_cancellable(ps, || false)
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        self.metered(p, false, &mut Scratch::default(), budget, stop)
            .map(|x| x.v)
    }
    fn gradient_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        self.metered(p, true, &mut Scratch::default(), budget, stop)?
            .grad
            .map_err(Error::from)
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        self.enclose(b, None)
    }
    fn bounds_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        completed(self.enclose(b, Some((budget, stop))), stop)
    }
}

impl Evaluator<'_> {
    fn metered(
        &self,
        p: Vec3,
        gradients: bool,
        scratch: &mut Scratch,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Value, Error> {
        completed(
            self.evaluate(
                p,
                gradients,
                scratch,
                &|| stop.is_set(),
                Some((budget, stop)),
            ),
            stop,
        )
    }
}

// Never publish a value or numerical uncertainty from a cancelled provider.
fn completed<T>(result: Result<T, Error>, stop: &Stop) -> Result<T, Error> {
    if matches!(result, Ok(_) | Err(Error::Unsupported | Error::Unknown)) && stop.is_set() {
        return Err(Error::Cancelled);
    }
    result
}

#[cfg(test)]
mod tests;
