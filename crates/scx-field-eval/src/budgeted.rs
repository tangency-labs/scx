// Written for solidcorex.
//! Caller-controlled admission for scalar and packed field samples.
use super::{Evaluator, MAX_BATCH, Scratch};
use scx_field::{BatchError, Error, SampleWork};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};

impl Evaluator<'_> {
    /// Cost of one point on the compiled tape. External searches have
    /// data-dependent cost and require incremental admission.
    pub fn sample_work(&self) -> Result<SampleWork, Error> {
        if !self.packed {
            return Err(Error::Unsupported);
        }
        SampleWork::new(u32::try_from(self.tape.len()).map_err(|_| Error::Limit)?)
    }

    /// Evaluate in binary64. Provider plans charge one point and its searches
    /// at a time in input order. Self-contained plans reserve all points once
    /// before sampling, poll inside the tape and discard interrupted results.
    /// A one-point slice uses the scalar path. See [`SampleWork::admit`].
    pub fn batch_with_budget(
        &self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, BatchError> {
        if points.len() > MAX_BATCH {
            return Err(BatchError::Field(Error::Limit));
        }
        if !self.packed {
            stop.check().map_err(BatchError::Cancelled)?;
            let mut scratch = Scratch::default();
            let mut values = Vec::new();
            for p in points {
                let value = self
                    .metered([p.x, p.y, p.z], false, &mut scratch, budget, stop)
                    .map_err(|e| match e {
                        Error::Cancelled => BatchError::Cancelled(scx_num::budget::Stopped),
                        Error::Limit if budget.used() > budget.limit() => {
                            BatchError::Exhausted(scx_num::budget::Exhausted {
                                limit: budget.limit(),
                            })
                        }
                        _ => BatchError::Field(e),
                    })?;
                values.push(value.v);
            }
            return Ok(values);
        }
        self.sample_work()
            .map_err(BatchError::Field)?
            .admit(points.len(), budget, stop)?;
        let values = self.ordered_batch(points, |p| [p.x, p.y, p.z], &|| stop.is_set());
        stop.check().map_err(BatchError::Cancelled)?;
        values.map_err(BatchError::Field)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{Field, Graph, Node};

    #[test]
    fn scalar_packets_and_tails_charge_the_same_tape() -> Result<(), Error> {
        let graph = Graph {
            nodes: vec![Node::Y, Node::X, Node::Mul(1, 1), Node::Add(2, 1)],
            root: 3,
        };
        let eval = Evaluator::new(&graph, None)?;
        let stop = Stop::new();
        let mut budget = Budget::new(3 * 18);
        let points: Vec<_> = (0..17).map(|i| Point3::new(f64::from(i), 0., 0.)).collect();
        let expected = (0..17)
            .map(|i| eval.sample([f64::from(i), 0., 0.]))
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(
            eval.batch_with_budget(points.get(..1).ok_or(Error::Invalid)?, &mut budget, &stop),
            Ok(vec![0.])
        );
        assert_eq!(
            eval.batch_with_budget(&points, &mut budget, &stop),
            Ok(expected)
        );
        assert_eq!(budget.used(), 54);
        assert!(matches!(
            eval.batch_with_budget(&points, &mut budget, &stop),
            Err(BatchError::Exhausted(_))
        ));
        assert_eq!(budget.used(), 57);
        stop.set();
        assert!(matches!(
            eval.batch_with_budget(&points, &mut budget, &stop),
            Err(BatchError::Cancelled(_))
        ));
        assert_eq!(budget.used(), 57);
        Ok(())
    }

    #[test]
    fn admitted_errors_keep_the_reservation() -> Result<(), Error> {
        let eval = Evaluator::new(
            &Graph {
                nodes: vec![Node::X],
                root: 0,
            },
            None,
        )?;
        let mut budget = Budget::new(9);
        let points = [Point3::new(f64::NAN, 0., 0.); 9];
        assert_eq!(
            eval.batch_with_budget(&points, &mut budget, &Stop::new()),
            Err(BatchError::Field(Error::Invalid))
        );
        assert_eq!(budget.used(), 9);
        let external = Evaluator::new(
            &Graph {
                nodes: vec![Node::External { id: 1, revision: 1 }],
                root: 0,
            },
            None,
        )?;
        assert_eq!(external.sample_work(), Err(Error::Unsupported));
        Ok(())
    }
}

#[cfg(test)]
mod provider_tests {
    use super::*;
    use scx_field::{Aabb, Field, Graph, Interval, Node, Provider, Vec3};

    struct Interrupt(Error);
    impl Provider for Interrupt {
        fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
            Ok(self)
        }
    }
    impl Field for Interrupt {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn sample_with(&self, _: Vec3, _: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            stop.set();
            Err(self.0)
        }
        fn bounds_with(&self, _: Aabb, _: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
            stop.set();
            Err(self.0)
        }
    }

    #[test]
    fn provider_stop_overrides_uncertainty_and_preserves_defect() -> Result<(), Error> {
        let g = Graph {
            nodes: vec![Node::External { id: 1, revision: 1 }],
            root: 0,
        };
        for cause in [Error::Unknown, Error::Unsupported, Error::Defect] {
            let provider = Interrupt(cause);
            let e = Evaluator::new(&g, Some(&provider))?;
            let mut budget = Budget::new(2);
            let cell = Aabb {
                min: [0.; 3],
                max: [1.; 3],
            };
            let (batch, point) = if cause == Error::Defect {
                (BatchError::Field(cause), cause)
            } else {
                (
                    BatchError::Cancelled(scx_num::budget::Stopped),
                    Error::Cancelled,
                )
            };
            assert_eq!(
                e.batch_with_budget(&[Point3::new(0., 0., 0.)], &mut budget, &Stop::new()),
                Err(batch)
            );
            assert_eq!(
                e.candidate_cells_with_budget(&[cell], 0., &mut budget, &Stop::new()),
                Err(point)
            );
            assert_eq!(budget.used(), 2);
            // Evidence and roots answer a stop the same way.
            assert_eq!(
                e.axis_regular_with(cell, &mut Budget::unlimited(), &Stop::new()),
                Err(point)
            );
            let edge = Aabb {
                min: [0.; 3],
                max: [1., 0., 0.],
            };
            assert_eq!(
                crate::isolate_axis_edge(&e, edge, &mut Budget::unlimited(), &Stop::new()),
                Err(point)
            );
        }
        Ok(())
    }
}
