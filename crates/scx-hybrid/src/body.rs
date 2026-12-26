// Written for solidcorex. Apache-2.0.
//! Recover a native body from material semantics, or explicitly fit a preview.
//! The two operations have different guarantees. Neither certifies that
//! a regularized solid has every isolated zero of a scalar expression.
mod recognize;
use crate::{Registry, Solid};
use recognize::{Round, recognize};
use scx_boolean::{BooleanOp, NoItems};
use scx_brep::{
    Brep, Document,
    op::{PlainCx, Report},
};
use scx_check::{Contacts, Proved};
use scx_field::{Error, Id, Node, Vec3, charge};
use scx_num::{
    budget::{Budget, Stop},
    eft::two_sum,
    frame::Frame,
    interval::{Ivl, norm3_upper},
    units::Length,
    vector3d::{Point3, Vec3 as Axis},
};
use std::collections::{BTreeMap, BTreeSet};

/// Failure before a checked, bounded material body could be returned.
#[derive(Debug)]
pub enum BodyError {
    /// Binding, unsupported field semantics, invalid limits, cancellation or work.
    Field(Error),
    /// A primitive could not be constructed.
    Make(Id, Box<scx_make::MakeError>),
    /// A native Boolean did not complete.
    Boolean(Id, Box<scx_boolean::BooleanError>),
    /// Closed manifold, orientation, volume or nesting check failed.
    Contract(Box<scx_check::ContractError>),
    /// The triangle preview could not be audited.
    Preview(scx_field_mesh::MeshError),
    /// Triangle import or reconstruction failed.
    Mesh(Box<scx_mesh::MeshError>),
    /// The requested two-sided distance to the triangles was not established.
    Fit(scx_mesh::Proof),
}

impl From<Error> for BodyError {
    fn from(e: Error) -> Self {
        Self::Field(e)
    }
}

/// A material body built directly from the reachable expression.
#[derive(Debug)]
pub struct NativeBody {
    /// Checked by the kernel under the manifold contact policy.
    pub checked: Proved,
    /// Operation reports in graph order. Entity IDs refer to the corresponding step.
    pub operations: Vec<(Id, Report<NoItems>)>,
}

fn check(
    body: &Brep,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proved, BodyError> {
    charge(budget, stop, 1)?;
    if body.faces().len() == 0 || body.outside().is_solid() {
        return Err(Error::Refused.into());
    }
    let mut plain = PlainCx::with_budget(budget.remaining());
    let checked = scx_check::contract_with_budget(
        body,
        &mut plain.cx_stopping(&doc, stop),
        Contacts::Manifold,
        budget,
    )
    .map_err(|e| BodyError::Contract(Box::new(e)))?;
    charge(budget, stop, 0)?;
    Ok(checked)
}

fn at(point: Vec3) -> Result<Frame, Error> {
    Frame::from_axes(Point3::from(point), Axis::X, Axis::Z).map_err(|_| Error::Invalid)
}

fn operands(node: Node) -> Option<(Id, Id, BooleanOp)> {
    match node {
        Node::Union(a, b) => Some((a, b, BooleanOp::Union)),
        Node::Intersection(a, b) => Some((a, b, BooleanOp::Intersect)),
        Node::Difference(a, b) => Some((a, b, BooleanOp::Subtract)),
        _ => None,
    }
}

impl Solid {
    /// Replay boxes, spheres, canonical cylinder and ring torus formulas,
    /// raw native snapshots and regularized Booleans
    /// in millimetres at the document resolution. A native operand must use
    /// that resolution. The kernel constructs shared trim edges. General
    /// formulas, placements and offsets require a separate modeling decision.
    /// A result carries material topology, not a distance-function identity.
    pub fn native_body(
        &self,
        registry: &Registry,
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NativeBody, BodyError> {
        let graph = self.graph();
        charge(budget, stop, graph.nodes.len() as u64)?;
        // Visit parents before children. A recognized subexpression acts as
        // one primitive. A shared descendant can still be needed elsewhere.
        let mut pending = BTreeSet::from([graph.root]);
        let mut last = BTreeMap::new();
        let mut steps = Vec::new();
        while let Some(key) = pending.pop_last() {
            charge(budget, stop, 0)?;
            let node = *graph.nodes.get(key as usize).ok_or(Error::Defect)?;
            let round = recognize(graph, key);
            steps.push((key, node, round));
            if round.is_some() {
                continue;
            }
            match node {
                Node::External { id, revision } => {
                    registry.raw(id, revision)?;
                    if registry.brep(id, revision)?.body().resolution() != doc.resolution() {
                        return Err(Error::Refused.into());
                    }
                }
                Node::Sphere { .. } | Node::Box { .. } => (),
                other => {
                    let (a, b, _) = operands(other).ok_or(Error::Unsupported)?;
                    for child in [a, b] {
                        pending.insert(child);
                        last.entry(child).or_insert(key);
                    }
                }
            }
        }
        let mut bodies = BTreeMap::new();
        let mut operations = Vec::new();
        for (key, node, round) in steps.into_iter().rev() {
            charge(budget, stop, 1)?;
            let make = |err| BodyError::Make(key, Box::new(err));
            if let Some(shape) = round {
                let body = match shape {
                    Round::Cylinder { radius, half } => {
                        let frame = at([0., 0., -half])?;
                        PlainCx::metered(budget, doc, stop, |cx| {
                            scx_make::cylinder(
                                &frame,
                                Length::from_mm(radius),
                                Length::from_mm(2. * half),
                                cx,
                            )
                        })
                        .map_err(make)?
                        .body
                    }
                    Round::Torus { major, minor } => {
                        PlainCx::metered(budget, doc, stop, |cx| {
                            scx_make::torus(
                                &Frame::WORLD,
                                Length::from_mm(major),
                                Length::from_mm(minor),
                                cx,
                            )
                        })
                        .map_err(make)?
                        .body
                    }
                };
                bodies.insert(key, body);
                continue;
            }
            let body = match node {
                Node::Sphere { center, radius } => {
                    let frame = at(center)?;
                    PlainCx::metered(budget, doc, stop, |cx| {
                        scx_make::sphere(&frame, Length::from_mm(radius), cx)
                    })
                    .map_err(make)?
                    .body
                }
                Node::Box { center, half } => {
                    let [x, y, z] = center;
                    let [a, b, c] = half;
                    let corner = [x - a, y - b, z - c];
                    let size = half.map(|x| Length::from_mm(x * 2.));
                    if !corner
                        .into_iter()
                        .zip(center)
                        .zip(size)
                        .all(|((lo, mid), len)| {
                            let hi = lo + len.mm();
                            lo.is_finite() && hi.is_finite() && lo < mid && mid < hi
                        })
                    {
                        return Err(Error::Invalid.into());
                    }
                    // The far end is constructed as lo + 2h. TwoSum
                    // retains the residual for each rounded addition.
                    // The far corner inherits both residuals.
                    let error = |mid: f64, h: f64| {
                        let (lo, near) = two_sum(mid, -h);
                        let (_, step) = two_sum(lo, 2. * h);
                        near.abs()
                            .max(Ivl::from(near).add_ulp(Ivl::from(step)).mag())
                    };
                    let drift = norm3_upper([error(x, a), error(y, b), error(z, c)]);
                    if drift > doc.resolution().zone().mm() {
                        return Err(Error::Invalid.into());
                    }
                    let frame = at(corner)?;
                    PlainCx::metered(budget, doc, stop, |cx| scx_make::block(&frame, size, cx))
                        .map_err(make)?
                        .body
                }
                Node::External { id, revision } => registry.brep(id, revision)?.body().clone(),
                other => {
                    let (a, b, op) = operands(other).ok_or(Error::Unsupported)?;
                    let left = bodies.get(&a).ok_or(Error::Defect)?;
                    let right = bodies.get(&b).ok_or(Error::Defect)?;
                    // Successful reports include the merge. Failed selections
                    // carry that same work in the operation's fresh scratch.
                    let mut unreported = 0;
                    let done = PlainCx::metered(budget, doc, stop, |cx| {
                        let made = scx_boolean::boolean(left, right, op, cx);
                        unreported = cx.scratch.unreported();
                        made
                    })
                    .map_err(|e| {
                        // An exhausted step already marked this budget as overrun.
                        if budget.used() <= budget.limit() {
                            budget.record(unreported);
                        }
                        BodyError::Boolean(key, Box::new(e))
                    })?;
                    charge_completed(budget, stop, done.report.work)?;
                    operations.push((key, done.report));
                    for child in [a, b] {
                        if last.get(&child) == Some(&key) {
                            bodies.remove(&child);
                        }
                    }
                    done.body
                }
            };
            bodies.insert(key, body);
        }
        let body = bodies.get(&graph.root).ok_or(Error::Defect)?;
        Ok(NativeBody {
            checked: check(body, *doc, budget, stop)?,
            operations,
        })
    }
}

// The operation already spent this work. Cancellation can prevent
// publication of the result, but it cannot refund the operation.
fn charge_completed(budget: &mut Budget, stop: &Stop, work: u64) -> Result<(), Error> {
    budget.record(work);
    charge(budget, stop, 0)
}

#[test]
fn completed_work_survives_late_cancellation() {
    let mut budget = Budget::new(10);
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        charge_completed(&mut budget, &stop, 8),
        Err(Error::Cancelled)
    );
    assert_eq!(budget.remaining(), 2);
    assert_eq!(
        charge_completed(&mut budget, &Stop::new(), 3),
        Err(Error::Limit)
    );
    assert_eq!(budget.used(), 11);
}

mod fit;
pub use fit::{BoundedBody, PreviewBody, fit_bounded, fit_preview};
