// Written for solidcorex.
//! Kernel-facing point queries. Scalar values may be dimensionless.
use super::{Budget, Error, Evaluator, Id, Scratch, Stop, finite};
use scx_num::{
    error::ErrorKind,
    vector3d::{Point3, Vec3},
};
use std::fmt;

/// A numerical answer carries no certification guarantee.
#[derive(Debug, Copy, Clone, PartialEq)]
pub enum Answer<T> {
    /// The numerical query returned a finite value.
    Value(T),
    /// A singularity, ambiguous branch or numerical limitation prevented a decision.
    Undecided {
        /// Graph node at which evaluation stopped, when available.
        node: Option<Id>,
    },
}

/// Failure with the originating graph location where known.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct QueryError {
    /// Node in the compiled source graph. Admission can fail before traversal.
    pub node: Option<Id>,
    /// Specific failure returned by the field or its provider.
    pub cause: Error,
}

impl QueryError {
    /// Classification suitable for deciding how the caller should respond.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        self.cause.kind()
    }
}

impl fmt::Display for QueryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "field query failed because {}", self.cause)
    }
}
impl std::error::Error for QueryError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.cause)
    }
}

impl Evaluator<'_> {
    /// Sample a scalar expression at a kernel point in millimetres.
    pub fn value_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Answer<f64>, QueryError> {
        let mut scratch = Scratch::default();
        let result = self
            .metered([p.x, p.y, p.z], false, &mut scratch, budget, stop)
            .map(|v| v.v);
        answer(result, scratch.node)
    }

    /// Spatial derivative in the parent frame, undecided at nonsmooth ties.
    pub fn gradient_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Answer<Vec3>, QueryError> {
        let mut scratch = Scratch::default();
        let result = self
            .metered([p.x, p.y, p.z], true, &mut scratch, budget, stop)
            .and_then(|v| v.grad)
            .and_then(|g| {
                if !finite(g) {
                    return Err(Error::Unknown);
                }
                Ok(Vec3::new(g[0], g[1], g[2]))
            });
        answer(result, scratch.node)
    }
}

fn answer<T>(result: Result<T, Error>, node: Option<Id>) -> Result<Answer<T>, QueryError> {
    match result {
        Ok(v) => Ok(Answer::Value(v)),
        Err(Error::Unknown) => Ok(Answer::Undecided { node }),
        Err(cause) => Err(QueryError { node, cause }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{Graph, Node};
    #[test]
    fn localize_uncertainty_and_missing_revisions() -> Result<(), Error> {
        let p = Point3::new(0., 0., 0.);
        let stop = Stop::new();
        let mut budget = Budget::new(8);
        let plan = Evaluator::new(
            &Graph {
                nodes: vec![Node::X, Node::Div(0, 0), Node::Neg(1)],
                root: 2,
            },
            None,
        )?;
        assert_eq!(
            plan.value_at(p, &mut budget, &stop),
            Ok(Answer::Undecided { node: Some(1) })
        );
        let plan = Evaluator::new(
            &Graph {
                nodes: vec![Node::External { id: 2, revision: 1 }, Node::Neg(0)],
                root: 1,
            },
            None,
        )?;
        assert_eq!(
            plan.gradient_at(p, &mut budget, &stop),
            Err(QueryError {
                node: Some(0),
                cause: Error::Missing
            })
        );
        stop.set();
        assert_eq!(
            plan.value_at(p, &mut budget, &stop),
            Err(QueryError {
                node: None,
                cause: Error::Cancelled
            })
        );
        Ok(())
    }
}
