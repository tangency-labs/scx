// Written for solidcorex.
use super::*;
fn sphere() -> Node {
    Node::Sphere {
        center: [0.; 3],
        radius: 2.,
    }
}
fn graph(nodes: Vec<Node>) -> Graph {
    Graph {
        root: (nodes.len() - 1) as Id,
        nodes,
    }
}

#[test]
fn subtraction_order_and_nonsmooth_gradients() -> Result<(), Error> {
    let g = graph(vec![
        sphere(),
        Node::Box {
            center: [0.; 3],
            half: [1.; 3],
        },
        Node::Difference(0, 1),
    ]);
    let e = Evaluator::new(&g, None)?;
    let ps = [[1.25, 0., 0.], [0.; 3], [1.5, 0., 0.], [1.75, 0., 0.]];
    let batch = e.batch(&ps)?;
    assert_eq!(batch, [-0.25, 1., -0.5, -0.25]);
    for (&p, v) in ps.iter().zip(batch) {
        assert_eq!(e.sample(p), Ok(v));
    }
    assert_eq!(e.gradient(ps[0]), Ok([-1., 0., 0.]));
    assert_eq!(e.gradient(ps[2]), Err(Error::Unknown));
    assert_eq!(e.gradient(ps[3]), Ok([1., 0., 0.]));
    assert_eq!(e.batch_cancellable(&ps, || true), Err(Error::Cancelled));
    assert_eq!(e.sample([f64::NAN; 3]), Err(Error::Invalid));
    Ok(())
}

#[test]
fn shared_node_in_multiple_coordinate_frames() -> Result<(), Error> {
    let g = graph(vec![
        Node::Box {
            center: [0.; 3],
            half: [1., 2., 3.],
        },
        Node::Rigid {
            child: 0,
            rotation: [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
            translation: [10., 0., 0.],
        },
        Node::Union(0, 1),
    ]);
    let e = Evaluator::new(&g, None)?;
    assert_eq!(e.sample([10., 1., 0.]), Ok(0.));
    assert_eq!(e.sample([0.; 3]), Ok(-1.));
    assert_eq!(e.gradient([12., 0., 0.]), Ok([1., 0., 0.]));
    let r = e.bounds(Aabb {
        min: [7., -2., -1.],
        max: [13., 2., 1.],
    })?;
    assert!(r.lo <= -1. && r.hi >= 2f64.sqrt());
    Ok(())
}

#[test]
fn sphere_interior_extremum_and_shared_subexpression() -> Result<(), Error> {
    let g = graph(vec![sphere(), Node::Intersection(0, 0)]);
    let e = Evaluator::new(&g, None)?;
    assert_eq!(e.tape.len(), 2);
    let r = e.bounds(Aabb {
        min: [-3.; 3],
        max: [3.; 3],
    })?;
    assert!(r.lo <= -2. && r.hi >= 27f64.sqrt() - 2.);
    Ok(())
}

#[test]
fn check_external_revision_per_call() -> Result<(), Error> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct Asset(Sphere, AtomicUsize);
    impl Provider for Asset {
        fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
            if id == 7 && revision == self.1.load(Ordering::Relaxed) as u64 {
                Ok(&self.0)
            } else {
                Err(Error::Missing)
            }
        }
    }
    let g = graph(vec![Node::External { id: 7, revision: 5 }]);
    let e = Evaluator::new(&g, None)?;
    assert_eq!(e.sample([0.; 3]), Err(Error::Missing));
    let asset = Asset(
        Sphere {
            center: [0.; 3],
            radius: 2.,
        },
        AtomicUsize::new(5),
    );
    let e = Evaluator::new(&g, Some(&asset))?;
    assert_eq!(e.sample([0.; 3]), Ok(-2.));
    asset.1.store(6, Ordering::Relaxed);
    assert_eq!(e.sample([0.; 3]), Err(Error::Missing));
    Ok(())
}

#[test]
fn bound_difference_across_rigid_motion() -> Result<(), Error> {
    let g = graph(vec![
        sphere(),
        Node::Box {
            center: [0.; 3],
            half: [1., 2., 3.],
        },
        Node::Rigid {
            child: 1,
            rotation: [[0.6, -0.8, 0.], [0.8, 0.6, 0.], [0., 0., 1.]],
            translation: [2., -1., 0.],
        },
        Node::Difference(0, 2),
    ]);
    let e = Evaluator::new(&g, None)?;
    for k in -8..=8 {
        let x = f64::from(k) / 4.;
        let range = e.bounds(Aabb {
            min: [x, -0.25, -0.125],
            max: [x + 0.5, 0.25, 0.125],
        })?;
        for i in 0..=16 {
            let p = [x + f64::from(i) / 32., 0., 0.];
            let v = e.sample(p)?;
            assert!(range.lo <= v && v <= range.hi);
        }
    }
    Ok(())
}

#[test]
fn packet_and_tail_match_scalar_bits() -> Result<(), Error> {
    let g = graph(vec![
        sphere(),
        Node::Box {
            center: [1., 0., -2.],
            half: [1., 2., 3.],
        },
        Node::Rigid {
            child: 1,
            rotation: [[0.6, -0.8, 0.], [0.8, 0.6, 0.], [0., 0., 1.]],
            translation: [2., -1., 0.],
        },
        Node::Difference(0, 2),
        Node::Union(1, 3),
        Node::Intersection(0, 4),
    ]);
    let e = Evaluator::new(&g, None)?;
    let mut points = vec![
        [0.; 3],
        [2., 0., 0.],
        [1., 0., -2.],
        [1e200, -1e200, 0.],
        [1e-290; 3],
    ];
    points.extend((-200..200).map(|i| {
        let t = f64::from(i) / 29.;
        [t, t / 7., -t / 3.]
    }));
    for (&p, v) in points.iter().zip(e.batch(&points)?) {
        assert_eq!(e.sample(p)?.to_bits(), v.to_bits());
    }
    assert_eq!(e.batch_cancellable(&points, || true), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn packet_failure_preserves_first_error() -> Result<(), Error> {
    let e = Evaluator::new(&graph(vec![sphere()]), None)?;
    let mut points = [[0.; 3]; 8];
    points[1] = [f64::MAX; 3];
    points[2] = [f64::NAN; 3];
    assert_eq!(e.batch(&points), Err(Error::Unknown));
    points.swap(1, 2);
    assert_eq!(e.batch(&points), Err(Error::Invalid));
    Ok(())
}

#[test]
fn prune_only_strictly_disjoint_ranges() -> Result<(), Error> {
    let e = Evaluator::new(&graph(vec![sphere()]), None)?;
    let cells = [
        Aabb {
            min: [-1.; 3],
            max: [1.; 3],
        },
        Aabb {
            min: [2., 0., 0.],
            max: [3.; 3],
        },
        Aabb {
            min: [4.; 3],
            max: [5.; 3],
        },
        Aabb {
            min: [-5.; 3],
            max: [5.; 3],
        },
        Aabb {
            min: [1e200; 3],
            max: [f64::MAX; 3],
        },
    ];
    assert_eq!(e.candidate_cells(&cells, 0.)?, [1, 3, 4]);
    assert_eq!(e.candidate_cells(&cells, -1.)?, [0, 3, 4]);
    assert_eq!(e.candidate_cells(&cells, f64::NAN), Err(Error::Invalid));
    Ok(())
}

#[test]
fn unsupported_bound_cannot_hide_stale_sibling() -> Result<(), Error> {
    struct Assets;
    impl Field for Assets {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Unknown)
        }
    }
    impl Provider for Assets {
        fn resolve(&self, _: u64, revision: u64) -> Result<&dyn Field, Error> {
            if revision == 1 {
                Ok(self)
            } else {
                Err(Error::Missing)
            }
        }
    }
    let g = graph(vec![
        Node::External { id: 4, revision: 1 },
        Node::External { id: 4, revision: 2 },
        Node::Union(0, 1),
    ]);
    let e = Evaluator::new(&g, Some(&Assets))?;
    let b = Aabb {
        min: [0.; 3],
        max: [1.; 3],
    };
    assert_eq!(
        e.bounds_with(b, &mut Budget::new(3), &Stop::new()),
        Err(Error::Missing)
    );
    assert_eq!(e.candidate_cells(&[b], 0.), Err(Error::Missing));
    assert_eq!(e.candidate_cells(&[], 0.), Err(Error::Missing));
    Ok(())
}

#[test]
fn expression_chain_rule_and_scalar_batches() -> Result<(), Error> {
    use Node::{Abs, Add, Constant, Cos, Div, Mul, Neg, Sin, Sqrt, Sub, X, Y, Z};
    // sqrt(x*x) + sin(y) - cos(z) + abs(-x) / 2
    let g = graph(vec![
        X,
        Y,
        Z,
        Mul(0, 0),
        Sqrt(3),
        Sin(1),
        Cos(2),
        Add(4, 5),
        Sub(7, 6),
        Neg(0),
        Abs(9),
        Constant(2.),
        Div(10, 11),
        Add(8, 12),
    ]);
    let e = Evaluator::new(&g, None)?;
    assert!(e.packed);
    assert_eq!(e.sample([2., 0., 0.])?, 2.);
    assert_eq!(e.gradient([2., 0., 0.])?, [1.5, 1., 0.]);
    assert_eq!(e.gradient([0.; 3]), Err(Error::Unknown));
    let r = e.bounds(Aabb {
        min: [-2.; 3],
        max: [2.; 3],
    })?;
    let points: Vec<_> = (-16..=16).map(|i| [f64::from(i) / 8.; 3]).collect();
    for (&p, v) in points.iter().zip(e.batch(&points)?) {
        assert_eq!(e.sample(p)?.to_bits(), v.to_bits());
        assert!(r.lo <= v && v <= r.hi);
    }
    Ok(())
}

#[test]
fn expression_domain_errors_prevent_pruning() -> Result<(), Error> {
    let b = Aabb {
        min: [-1.; 3],
        max: [1.; 3],
    };
    for (node, p) in [(Node::Div(1, 0), [0.; 3]), (Node::Sqrt(0), [-1.; 3])] {
        let e = Evaluator::new(&graph(vec![Node::X, Node::Constant(1.), node]), None)?;
        assert_eq!(e.sample(p), Err(Error::Unknown));
        assert_eq!(e.bounds(b), Err(Error::Unknown));
        assert_eq!(e.candidate_cells(&[b], 5.)?, [0]);
    }
    Ok(())
}

#[test]
fn packet_expression_rejects_hidden_domain_failures() -> Result<(), Error> {
    for (bad, x) in [
        (Node::Div(1, 0), 0.),
        (Node::Sqrt(0), -1.),
        (Node::Mul(0, 0), f64::MAX),
    ] {
        let g = graph(vec![Node::X, Node::Constant(1.), bad, Node::Union(1, 2)]);
        let e = Evaluator::new(&g, None)?;
        let mut points = [[1.; 3]; 8];
        points[6] = [x; 3];
        assert_eq!(e.batch(&points), Err(Error::Unknown));
        assert_eq!(e.gradient([x; 3]), Err(Error::Unknown));
    }
    Ok(())
}

#[test]
fn repeated_angle_packet_respects_signed_zero() -> Result<(), Error> {
    let e = Evaluator::new(&graph(vec![Node::X, Node::Sin(0)]), None)?;
    let mut ps = [[-0.; 3]; 16];
    ps[10] = [0.; 3];
    for (&p, v) in ps.iter().zip(e.batch(&ps)?) {
        assert_eq!(e.sample(p)?.to_bits(), v.to_bits());
    }
    Ok(())
}

#[test]
fn provider_gradient_failures_survive_union_selection_and_ties() -> Result<(), Error> {
    struct Asset(Error);
    impl Provider for Asset {
        fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
            match (id, revision) {
                (7, 1) => Ok(self),
                _ => Err(Error::Missing),
            }
        }
    }
    impl Field for Asset {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Ok(2.)
        }
        fn gradient(&self, _: Vec3) -> Result<Vec3, Error> {
            Err(self.0)
        }
    }
    let g = graph(vec![
        Node::Sphere {
            center: [0.; 3],
            radius: 1.,
        },
        Node::External { id: 7, revision: 1 },
        Node::Union(0, 1),
    ]);
    for error in [
        Error::Limit,
        Error::Missing,
        Error::Invalid,
        Error::Cancelled,
        Error::Defect,
        Error::Refused,
    ] {
        let asset = Asset(error);
        let e = Evaluator::new(&g, Some(&asset))?;
        assert_eq!(e.sample([3., 0., 0.]), Ok(2.));
        for x in [2., 3., 4.] {
            assert_eq!(e.gradient([x, 0., 0.]), Err(error));
        }
    }
    for error in [Error::Unknown, Error::Unsupported] {
        let asset = Asset(error);
        let e = Evaluator::new(&g, Some(&asset))?;
        assert_eq!(e.gradient([2., 0., 0.]), Ok([1., 0., 0.]));
        assert_eq!(e.gradient([3., 0., 0.]), Err(Error::Unknown));
        assert_eq!(e.gradient([4., 0., 0.]), Err(error));
    }
    Ok(())
}

#[test]
fn rigid_queries_use_the_stored_transpose_even_at_roundoff() -> Result<(), Error> {
    // In a nearly orthonormal frame, inversion and transpose can still give
    // visibly different results far from the origin. The inverse gives x=0.
    let residual = 4. * f64::EPSILON;
    let g = graph(vec![
        Node::X,
        Node::Rigid {
            child: 0,
            rotation: [[1., 0., 0.], [residual, 1., 0.], [0., 0., 1.]],
            translation: [3., 0., 0.],
        },
    ]);
    let eval = Evaluator::new(&g, None)?;
    let p = [3., 1. / residual, 0.];
    assert_eq!(eval.sample(p)?, 1.);
    assert_eq!(eval.batch(&[p; 9])?, [1.; 9]);
    assert_eq!(eval.gradient(p)?, [1., residual, 0.]);
    let range = eval.bounds(Aabb { min: p, max: p })?;
    assert!(range.lo > 0. && range.lo <= 1. && range.hi >= 1.);
    Ok(())
}

// Review probe (zzJB 2, zzOC): a provider's hard gradient failure survives
// every Boolean in either operand order with fixed node storage, on both
// sides of each tie, on the plain and the metered path; a provider that sees
// the stop during its search never publishes a value or an undecided answer.
#[test]
fn provider_failures_survive_either_order_and_a_stop() -> Result<(), Error> {
    use scx_num::vector3d::Point3;
    struct Asset {
        gradient: Result<Vec3, Error>,
        stop_on_sample: bool,
    }
    impl Provider for Asset {
        fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
            match (id, revision) {
                (7, 1) => Ok(self),
                _ => Err(Error::Missing),
            }
        }
    }
    impl Field for Asset {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Ok(2.)
        }
        fn gradient(&self, _: Vec3) -> Result<Vec3, Error> {
            self.gradient
        }
        fn sample_with(&self, _: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 1)?;
            if self.stop_on_sample {
                stop.set();
            }
            Ok(2.)
        }
        fn gradient_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
            scx_field::charge(budget, stop, 1)?;
            self.gradient(p)
        }
    }
    // Sphere of radius 5 (node 0), provider 2 (node 1). Union and
    // intersection tie at x = 7, difference (either order) at x = 3; the
    // points cross both sides of every tie.
    let sphere = Node::Sphere {
        center: [0.; 3],
        radius: 5.,
    };
    let external = Node::External { id: 7, revision: 1 };
    let points = [2., 3., 4., 6., 7., 8.].map(|x| [x, 0., 0.]);
    let ops: [fn(Id, Id) -> Node; 3] = [Node::Union, Node::Intersection, Node::Difference];
    for op in ops {
        for (a, b) in [(0, 1), (1, 0)] {
            let g = graph(vec![sphere, external, op(a, b)]);
            for error in [
                Error::Limit,
                Error::Cancelled,
                Error::Defect,
                Error::Refused,
            ] {
                let asset = Asset {
                    gradient: Err(error),
                    stop_on_sample: false,
                };
                let e = Evaluator::new(&g, Some(&asset))?;
                for p in points {
                    assert_eq!(e.gradient(p), Err(error), "{:?} {p:?}", op(a, b));
                    let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
                    let got = e.gradient_at(Point3::new(p[0], p[1], p[2]), &mut budget, &stop);
                    assert_eq!(got.map_err(|q| q.cause), Err(error), "{:?} {p:?}", op(a, b));
                }
            }
            let asset = Asset {
                gradient: Ok([1., 0., 0.]),
                stop_on_sample: true,
            };
            let e = Evaluator::new(&g, Some(&asset))?;
            for p in points {
                let p = Point3::new(p[0], p[1], p[2]);
                let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
                let got = e.value_at(p, &mut budget, &stop).map_err(|q| q.cause);
                assert_eq!(got, Err(Error::Cancelled), "{:?} {p:?}", op(a, b));
                let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
                let got = e.gradient_at(p, &mut budget, &stop).map_err(|q| q.cause);
                assert_eq!(got, Err(Error::Cancelled), "{:?} {p:?}", op(a, b));
            }
        }
    }
    Ok(())
}

// Review probe (zzOC): a missing revision fails pruning even where the frame
// pullback overflows to Unknown; a live provider there keeps the cell.
#[test]
fn stale_reference_fails_pruning_past_an_overflowing_pullback() -> Result<(), Error> {
    struct Gone;
    impl Provider for Gone {
        fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
            Err(Error::Missing)
        }
    }
    struct Live;
    impl Provider for Live {
        fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
            match (id, revision) {
                (7, 1) => Ok(self),
                _ => Err(Error::Missing),
            }
        }
    }
    impl Field for Live {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Ok(0.)
        }
    }
    let g = graph(vec![
        Node::External { id: 7, revision: 1 },
        Node::Rigid {
            child: 0,
            rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            translation: [-1e308, 0., 0.],
        },
    ]);
    let cell = |x: f64| {
        [Aabb {
            min: [x, 0., 0.],
            max: [x, 0., 0.],
        }]
    };
    let gone = Evaluator::new(&g, Some(&Gone))?;
    let live = Evaluator::new(&g, Some(&Live))?;
    for x in [0., 1e308] {
        assert_eq!(
            gone.candidate_cells(&cell(x), 0.),
            Err(Error::Missing),
            "{x}"
        );
        let (mut budget, stop) = (Budget::new(200), Stop::new());
        let got = gone.candidate_cells_with_budget(&cell(x), 0., &mut budget, &stop);
        assert_eq!(got, Err(Error::Missing), "{x}");
    }
    // Control: the pullback of x = 1e308 overflows, so the live cell stays.
    assert_eq!(live.candidate_cells(&cell(1e308), 0.), Ok(vec![0]));
    let (mut budget, stop) = (Budget::new(200), Stop::new());
    let got = live.candidate_cells_with_budget(&cell(1e308), 0., &mut budget, &stop);
    assert_eq!(got, Ok(vec![0]));
    Ok(())
}

// PR #234 (bherbruck): a soft resolution failure on one reference cannot
// hide a missing revision on a later one, with or without cells.
#[test]
fn uncertain_resolution_cannot_hide_stale_revision() -> Result<(), Error> {
    struct Asset;
    impl Provider for Asset {
        fn resolve(&self, _: u64, revision: u64) -> Result<&dyn Field, Error> {
            match revision {
                2 => Err(Error::Unknown),
                _ => Err(Error::Missing),
            }
        }
    }
    let g = graph(vec![
        Node::External { id: 7, revision: 2 },
        Node::External { id: 8, revision: 3 },
        Node::Union(0, 1),
    ]);
    let plan = Evaluator::new(&g, Some(&Asset))?;
    let cell = [Aabb {
        min: [0.; 3],
        max: [1.; 3],
    }];
    assert_eq!(plan.candidate_cells(&[], 0.), Err(Error::Missing));
    assert_eq!(plan.candidate_cells(&cell, 0.), Err(Error::Missing));
    let (mut budget, stop) = (Budget::new(200), Stop::new());
    let got = plan.candidate_cells_with_budget(&cell, 0., &mut budget, &stop);
    assert_eq!(got, Err(Error::Missing));
    Ok(())
}

// Review probe (zzJB rigid): R = diag(1 + 4e-13, 1, 1) is not a rigid motion
// and is refused at compile; a placement inside the kernel's axis tolerance
// keeps the documented pullback child(R^T (p - t)), and its bounds enclose it.
#[test]
fn rigid_rejects_a_scaled_axis_and_bounds_hold_the_pullback() -> Result<(), Error> {
    let scaled = graph(vec![
        Node::Sphere {
            center: [0.; 3],
            radius: 1.,
        },
        Node::Rigid {
            child: 0,
            rotation: [[1. + 4e-13, 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            translation: [0.; 3],
        },
    ]);
    assert_eq!(Evaluator::new(&scaled, None).err(), Some(Error::Invalid));
    let s = 1. + 2. * f64::EPSILON;
    let near = graph(vec![
        Node::Sphere {
            center: [0.; 3],
            radius: 1.,
        },
        Node::Rigid {
            child: 0,
            rotation: [[s, 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            translation: [0.; 3],
        },
    ]);
    let e = Evaluator::new(&near, None)?;
    for p in [[s, 0., 0.], [1., 0., 0.], [1e6, 0., 0.]] {
        let v = e.sample(p)?;
        let r = e.bounds(Aabb { min: p, max: p })?;
        assert!(r.lo <= v && v <= r.hi, "{p:?}: {v} not in {r:?}");
        let cells = e.candidate_cells(&[Aabb { min: p, max: p }], v)?;
        assert_eq!(cells, [0], "{p:?}");
    }
    Ok(())
}
