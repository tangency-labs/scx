// Written for solidcorex.
//! Kernel-facing point queries. Scalar values may be dimensionless.
use super::{Budget, Error, Evaluator, Id, Scratch, Stop};
use scx_num::{
    error::ErrorKind,
    vector3d::{Point3, Vec3},
};
use std::fmt;

mod batch;
pub use batch::{BatchQueryError, Sample};

/// A numerical answer carries no certification guarantee.
#[derive(Debug, Copy, Clone, PartialEq)]
pub enum Answer<T> {
    /// The numerical query returned a finite value.
    Value(T),
    /// A singularity, ambiguous branch or numerical limitation prevented a decision.
    Undecided {
        /// Source graph node responsible for the uncertainty, when available.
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
    /// The reported node follows the selected derivative through transforms
    /// and arithmetic. For two unavailable operands, arithmetic reports the left.
    pub fn gradient_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Answer<Vec3>, QueryError> {
        let mut scratch = Scratch::default();
        let value = match self.metered([p.x, p.y, p.z], true, &mut scratch, budget, stop) {
            Ok(value) => value,
            Err(cause) => return answer(Err(cause), scratch.node),
        };
        gradient(value)
    }
}

fn gradient(value: super::Value) -> Result<Answer<Vec3>, QueryError> {
    match value.grad {
        Ok([x, y, z]) => Ok(Answer::Value(Vec3::new(x, y, z))),
        Err(e) => answer(Err(e.cause), Some(e.node)),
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

    #[test]
    fn active_tie_keeps_its_origin_through_a_transform_and_arithmetic() -> Result<(), Error> {
        let plan = Evaluator::new(
            &Graph {
                nodes: vec![
                    Node::X,
                    Node::Y,
                    Node::Union(0, 1),
                    Node::Rigid {
                        child: 2,
                        rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
                        translation: [4., 5., 0.],
                    },
                    Node::Z,
                    Node::Neg(3),
                    Node::Add(4, 5),
                    Node::Constant(1.),
                    Node::Union(6, 7),
                ],
                root: 8,
            },
            None,
        )?;
        let mut budget = Budget::new(18);
        let stop = Stop::new();
        // Both probes are on the local x=y tie. Only the first selects it.
        assert_eq!(
            plan.gradient_at(Point3::new(4., 5., 0.), &mut budget, &stop),
            Ok(Answer::Undecided { node: Some(2) })
        );
        assert_eq!(budget.used(), 9);
        assert_eq!(
            plan.gradient_at(Point3::new(4., 5., 2.), &mut budget, &stop),
            Ok(Answer::Value(Vec3::new(0., 0., 0.)))
        );
        assert_eq!(budget.used(), 18);
        assert_eq!(
            plan.gradient_at(Point3::new(4., 5., 0.), &mut budget, &stop),
            Err(QueryError {
                node: None,
                cause: Error::Limit
            })
        );
        Ok(())
    }

    #[test]
    fn localize_only_the_selected_derivative_failure() -> Result<(), Error> {
        // The first evaluated branch has a kink, but the difference selects
        // the negated second operand, whose derivative overflows at node 5.
        let plan = Evaluator::new(
            &Graph {
                nodes: vec![
                    Node::X,
                    Node::Abs(0),
                    Node::Constant(f64::MAX),
                    Node::Mul(0, 2),
                    Node::Constant(2.),
                    Node::Mul(3, 4),
                    Node::Constant(1.),
                    Node::Sub(5, 6),
                    Node::Difference(1, 7),
                ],
                root: 8,
            },
            None,
        )?;
        assert_eq!(
            plan.gradient_at(Point3::new(0., 0., 0.), &mut Budget::new(9), &Stop::new()),
            Ok(Answer::Undecided { node: Some(5) })
        );
        Ok(())
    }

    #[test]
    fn provider_gradient_origin_and_failure_precedence() -> Result<(), Error> {
        use scx_field::{Field, Provider};
        struct Asset(Error);
        impl Provider for Asset {
            fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
                Ok(self)
            }
        }
        impl Field for Asset {
            fn sample(&self, _: [f64; 3]) -> Result<f64, Error> {
                Ok(1.)
            }
            fn sample_with(
                &self,
                p: [f64; 3],
                budget: &mut Budget,
                stop: &Stop,
            ) -> Result<f64, Error> {
                scx_field::charge(budget, stop, 2)?;
                self.sample(p)
            }
            fn gradient_with(
                &self,
                _: [f64; 3],
                budget: &mut Budget,
                stop: &Stop,
            ) -> Result<[f64; 3], Error> {
                scx_field::charge(budget, stop, 3)?;
                Err(self.0)
            }
        }
        let graph = Graph {
            nodes: vec![
                Node::X,
                Node::Abs(0),
                Node::External { id: 7, revision: 1 },
                Node::Union(1, 2),
            ],
            root: 3,
        };
        let query = |x, cause| -> Result<_, Error> {
            let asset = Asset(cause);
            let plan = Evaluator::new(&graph, Some(&asset))?;
            let mut budget = Budget::new(9);
            let result = plan.gradient_at(Point3::new(x, 0., 0.), &mut budget, &Stop::new());
            assert_eq!(budget.used(), 9);
            Ok(result)
        };
        // At x=0 the provider is inactive. Its soft error cannot displace
        // the kink in abs(x), but a hard provider failure still aborts.
        assert_eq!(
            query(0., Error::Unknown)?,
            Ok(Answer::Undecided { node: Some(1) })
        );
        assert_eq!(
            query(2., Error::Unknown)?,
            Ok(Answer::Undecided { node: Some(2) })
        );
        for (x, cause) in [(0., Error::Defect), (2., Error::Unsupported)] {
            assert_eq!(
                query(x, cause)?,
                Err(QueryError {
                    node: Some(2),
                    cause
                })
            );
        }
        Ok(())
    }
}
