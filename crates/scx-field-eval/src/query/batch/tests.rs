// Written for solidcorex. Apache-2.0.
use super::*;
use scx_field::{Field, Graph, Node, Provider, charge};
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering::Relaxed};

// Only metered calls are available. The provider can advance its revision
// between requests to the same evaluator.
#[derive(Default)]
struct Asset {
    stale: AtomicBool,
    resolutions: AtomicU32,
}

impl Provider for Asset {
    fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
        self.resolutions.fetch_add(1, Relaxed);
        match (id, revision) {
            (4, 2) if !self.stale.load(Relaxed) => Ok(self),
            (5, 1) => Ok(&scx_field::Sphere {
                center: [0.; 3],
                radius: 1.,
            }),
            _ => Err(Error::Missing),
        }
    }
}

impl Field for Asset {
    fn sample(&self, _: [f64; 3]) -> Result<f64, Error> {
        Err(Error::Defect)
    }

    fn sample_with(
        &self,
        [x, _, _]: [f64; 3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Error> {
        charge(budget, stop, 2)?;
        match x {
            -2. => Err(Error::Unknown),
            10. => Err(Error::Refused),
            11. => {
                stop.set();
                Err(Error::Unknown)
            }
            12. => {
                stop.set();
                Err(Error::Defect)
            }
            _ => Ok(x),
        }
    }

    fn gradient_with(
        &self,
        [x, _, _]: [f64; 3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[f64; 3], Error> {
        charge(budget, stop, 3)?;
        match x {
            0. => Err(Error::Unknown),
            9. => Err(Error::Unsupported),
            _ => Ok([1., 0., 0.]),
        }
    }
}

const LEAF: Node = Node::External { id: 4, revision: 2 };

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.)
}

#[test]
fn shared_placed_leaf_matches_individual_queries() -> Result<(), Box<dyn std::error::Error>> {
    let asset = Asset::default();
    let plan = Evaluator::new(
        &Graph {
            nodes: vec![
                LEAF,
                Node::Rigid {
                    child: 0,
                    rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
                    translation: [2., 1., 0.],
                },
                Node::Union(0, 1),
                Node::Add(2, 2),
                Node::External {
                    id: 99,
                    revision: 1,
                }, // unreachable
            ],
            root: 3,
        },
        Some(&asset),
    )?;
    let points = [
        p(-2., 4.),
        p(0., 5.),
        p(1., 2.),
        p(4., -1.),
        p(4., 0.),
        p(1., 4.),
    ];
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let samples = plan.samples_at(&points, &mut work, &stop)?;
    let sample = |value, gradient| Answer::Value(Sample { value, gradient });
    let unknown = Answer::Undecided { node: Some(0) };
    assert_eq!(
        samples,
        [
            unknown,
            sample(0., Answer::Undecided { node: Some(0) }),
            sample(2., Answer::Undecided { node: Some(2) }),
            unknown,
            sample(-2., Answer::Value(Vec3::new(0., 2., 0.))),
            sample(2., Answer::Value(Vec3::new(2., 0., 0.))),
        ]
    );
    // 6 tapes of length 5, 11 samples and 9 gradients.
    assert_eq!(work.used(), 79);
    assert_eq!(asset.resolutions.swap(0, Relaxed), 2);
    let values = plan.values_at(&points, &mut work, &stop)?;
    assert_eq!(work.used(), 79 + 52);
    assert_eq!(asset.resolutions.swap(0, Relaxed), 2);
    let mut scalar = Budget::unlimited();
    for ((point, sample), value) in points.into_iter().zip(samples).zip(values) {
        assert_eq!(plan.value_at(point, &mut scalar, &stop)?, value);
        let gradient = plan.gradient_at(point, &mut scalar, &stop)?;
        match sample {
            Answer::Value(s) => {
                assert_eq!(value, Answer::Value(s.value));
                assert_eq!(gradient, s.gradient);
            }
            Answer::Undecided { node } => {
                assert_eq!(value, Answer::Undecided { node });
                assert_eq!(gradient, Answer::Undecided { node });
            }
        }
    }
    assert_eq!(scalar.used(), work.used());
    assert_eq!(asset.resolutions.load(Relaxed), 22);
    Ok(())
}

#[test]
fn restart_after_partial_tape_with_two_bindings() -> Result<(), Box<dyn std::error::Error>> {
    let asset = Asset::default();
    let plan = Evaluator::new(
        &Graph {
            nodes: vec![
                Node::Y,
                LEAF,
                Node::Add(0, 1),
                Node::External { id: 5, revision: 1 },
                Node::Sub(2, 3),
            ],
            root: 4,
        },
        Some(&asset),
    )?;
    // At x = -2 the Y slot has been written and only the first binding
    // consumed. The next point must start with fresh slots and both fields.
    let first = p(3., 4.);
    let points = [first, p(-2., 6.), p(1., 0.), first];
    let stop = Stop::new();
    // Each completed point costs 5 tape units plus 2 + 1 for the values
    // and, when requested, 3 + 1 for the gradients. The early exit costs 7.
    let mut value_work = Budget::new(8 + 7 + 8 + 8);
    let mut sample_work = Budget::new(12 + 7 + 12 + 12);
    let values = plan.values_at(&points, &mut value_work, &stop)?;
    let samples = plan.samples_at(&points, &mut sample_work, &stop)?;
    assert_eq!(
        values,
        [
            Answer::Value(3.),
            Answer::Undecided { node: Some(1) },
            Answer::Value(1.),
            Answer::Value(3.),
        ]
    );
    assert_eq!(samples.len(), points.len());
    assert_eq!(value_work.remaining(), 0);
    assert_eq!(sample_work.remaining(), 0);
    assert_eq!(asset.resolutions.swap(0, Relaxed), 4);

    let mut scalar_values = Budget::unlimited();
    let mut scalar_gradients = Budget::unlimited();
    for ((point, value), sample) in points.into_iter().zip(values).zip(samples) {
        let v = plan.value_at(point, &mut scalar_values, &stop)?;
        let g = plan.gradient_at(point, &mut scalar_gradients, &stop)?;
        assert_eq!(value, v);
        match v {
            Answer::Value(value) => {
                assert!(matches!(g, Answer::Value(_)));
                assert_eq!(sample, Answer::Value(Sample { value, gradient: g }));
            }
            Answer::Undecided { node } => {
                assert_eq!(g, Answer::Undecided { node });
                assert_eq!(sample, Answer::Undecided { node });
            }
        }
    }
    assert_eq!(scalar_values.used(), value_work.used());
    assert_eq!(scalar_gradients.used(), sample_work.used());
    assert_eq!(asset.resolutions.swap(0, Relaxed), 14);

    // A repeated probe costs the same as the first one despite the
    // up-front lookups. Both batches resolve exactly two instructions.
    for (probes, count) in [(&[first][..], 1), (&[first, first][..], 2)] {
        let mut work = Budget::new(count * 12);
        plan.samples_at(probes, &mut work, &stop)?;
        assert_eq!(work.used(), count * 12);
        assert_eq!(asset.resolutions.swap(0, Relaxed), 2);
    }
    Ok(())
}

#[test]
fn recheck_stale_binding_before_singularity_even_for_empty_batches() -> Result<(), Error> {
    let asset = Asset::default();
    let plan = Evaluator::new(
        &Graph {
            nodes: vec![Node::X, Node::Div(0, 0), LEAF, Node::Add(1, 2)],
            root: 3,
        },
        Some(&asset),
    )?;
    let stop = Stop::new();
    let mut work = Budget::new(12);
    let point = [p(0., 0.)];
    assert_eq!(
        plan.values_at(&point, &mut work, &stop),
        Ok(vec![Answer::Undecided { node: Some(1) }])
    );
    asset.stale.store(true, Relaxed);
    for points in [&point[..], &[]] {
        assert_eq!(
            plan.values_at(points, &mut work, &stop),
            Err(BatchQueryError {
                point: None,
                error: QueryError {
                    node: Some(2),
                    cause: Error::Missing
                },
            })
        );
    }
    assert_eq!(work.used(), 12);
    assert_eq!(
        plan.values_at(&point, &mut work, &stop)
            .err()
            .map(BatchQueryError::kind),
        Some(ErrorKind::Exhausted)
    );
    assert_eq!(asset.resolutions.load(Relaxed), 3);
    Ok(())
}

#[test]
fn failures_discard_the_prefix_and_keep_index_cause_and_work() -> Result<(), Error> {
    let asset = Asset::default();
    let plan = Evaluator::new(
        &Graph {
            nodes: vec![LEAF],
            root: 0,
        },
        Some(&asset),
    )?;
    for (x, limit, cause, node, used) in [
        (9., 30, Error::Unsupported, Some(0), 15),
        (10., 30, Error::Refused, Some(0), 12),
        (11., 30, Error::Cancelled, Some(0), 12),
        (12., 30, Error::Defect, Some(0), 12),
        (f64::NAN, 30, Error::Invalid, None, 9),
        (1., 9, Error::Limit, None, 10),
        (1., 14, Error::Limit, Some(0), 15),
    ] {
        let mut work = Budget::new(limit);
        let points = [p(1., 0.), p(-2., 0.), p(x, 0.), p(3., 0.)];
        assert_eq!(
            plan.samples_at(&points, &mut work, &Stop::new()),
            Err(BatchQueryError {
                point: Some(2),
                error: QueryError { node, cause },
            })
        );
        assert_eq!(work.used(), used);
    }
    let stop = Stop::new();
    stop.set();
    let mut work = Budget::unlimited();
    assert_eq!(
        plan.values_at(&[], &mut work, &stop),
        Err(BatchQueryError::request(Error::Cancelled))
    );
    assert_eq!(work.used(), 0);
    Ok(())
}

#[test]
fn stop_during_last_resolution_preempts_uncertainty_but_keeps_defects() -> Result<(), Error> {
    struct Interrupt<'a>(&'a Stop, Error);
    impl Provider for Interrupt<'_> {
        fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
            self.0.set();
            Err(self.1)
        }
    }
    for (cause, expected) in [
        (Error::Unknown, Error::Cancelled),
        (Error::Defect, Error::Defect),
    ] {
        let stop = Stop::new();
        let asset = Interrupt(&stop, cause);
        let plan = Evaluator::new(
            &Graph {
                nodes: vec![LEAF],
                root: 0,
            },
            Some(&asset),
        )?;
        let mut work = Budget::new(1);
        assert_eq!(
            plan.values_at(&[], &mut work, &stop)
                .err()
                .map(|e| e.error.cause),
            Some(expected)
        );
        assert_eq!(work.used(), 1);
    }
    Ok(())
}
