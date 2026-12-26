// Written for solidcorex. Apache-2.0.
use field_opt::{external_plate, grid::Grid};
use scx_field::{Aabb, Error, Field, Graph, GraphBuilder, Interval, Metric, Node, Provider, Vec3};
use scx_field_eval::Evaluator;
use scx_num::budget::{Budget, Stop};

fn bytes(values: &[f64]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn fixture() -> Grid {
    Grid::decode((7, 4), 2, 2, &bytes(&[1., 0.5, 0.25, 0.])).unwrap()
}

#[test]
fn reference_requires_exact_binding_and_valid_data() {
    let g = fixture();
    let p = [0.5, 0.5, 3.];
    let external = external_plate(7, 4).unwrap();
    let graph = Graph::from_bytes(&external.to_bytes().unwrap()).unwrap();
    assert_eq!(graph, external);
    assert_eq!(graph.nodes.len(), 9);
    assert_eq!(
        Evaluator::new(&graph, None).unwrap().sample(p),
        Err(Error::Missing)
    );
    assert!(matches!(g.resolve(7, 3), Err(Error::Missing)));
    assert!(matches!(g.resolve(6, 4), Err(Error::Missing)));
    let stale = external_plate(7, 5).unwrap();
    let stale = Evaluator::new(&stale, Some(&g)).unwrap();
    assert_eq!(stale.bounds(Aabb { min: p, max: p }), Err(Error::Missing));
    let field = Evaluator::new(&graph, Some(&g)).unwrap();
    assert_eq!(field.sample(p), Ok(-0.5));
    assert_eq!(field.metric(), Metric::General);
    assert_eq!(g.metric(), Metric::General);
    assert_eq!(field.gradient(p), Err(Error::Unknown));
    assert_eq!(field.sample([0.5, 0.5, 7.]), Ok(1.));
    for data in [
        vec![],
        vec![0u8; 9],
        bytes(&[f64::NAN]),
        bytes(&[f64::INFINITY]),
        bytes(&[-2e6]),
    ] {
        assert!(matches!(
            Grid::decode((7, 4), 1, 1, &data),
            Err(Error::Invalid)
        ));
    }
    assert!(matches!(
        Grid::decode((7, 4), usize::MAX, 2, &[]),
        Err(Error::Limit)
    ));
    assert!(matches!(
        Grid::decode((7, 4), 0, 1, &[]),
        Err(Error::Invalid)
    ));
    assert_eq!(g.sample([0., 0., f64::NAN]), Err(Error::Invalid));
    assert_eq!(
        g.bounds(Aabb {
            min: [1.; 3],
            max: [0.; 3]
        }),
        Err(Error::Invalid)
    );
}

#[test]
fn metered_queries_charge_and_observe_stop() {
    let g = fixture();
    let p = [1., 1., 3.];
    let cell = Aabb { min: p, max: p };
    let stop = Stop::new();
    let mut work = Budget::new(5);
    assert_eq!(g.sample_with(p, &mut work, &stop), Ok(0.4375));
    assert_eq!(work.used(), 5);
    assert_eq!(
        g.gradient_with(p, &mut Budget::new(4), &stop),
        Err(Error::Limit)
    );
    let mut work = Budget::unlimited();
    let r = g.bounds_with(cell, &mut work, &stop).unwrap();
    assert!(work.used() >= 4);
    assert_eq!(
        g.bounds_with(cell, &mut Budget::new(work.used() - 1), &stop),
        Err(Error::Limit)
    );
    assert_eq!(
        g.bounds_with(cell, &mut Budget::new(work.used()), &stop),
        Ok(r)
    );
    // Aligned 4 x 4 including the ghost ring needs only the root summary.
    let whole = Aabb {
        min: [-1.; 3],
        max: [3.; 3],
    };
    assert!(g.bounds_with(whole, &mut Budget::new(2), &stop).is_ok());
    let graph = external_plate(7, 4).unwrap();
    let eval = Evaluator::new(&graph, Some(&g)).unwrap();
    assert_eq!(
        eval.sample_with(p, &mut Budget::new(13), &stop),
        Err(Error::Limit)
    );
    assert!(eval.sample_with(p, &mut Budget::new(14), &stop).is_ok());
    stop.set();
    let mut empty = Budget::new(0);
    assert_eq!(g.sample_with(p, &mut empty, &stop), Err(Error::Cancelled));
    assert_eq!(g.gradient_with(p, &mut empty, &stop), Err(Error::Cancelled));
    assert_eq!(
        g.bounds_with(cell, &mut empty, &stop),
        Err(Error::Cancelled)
    );
}

#[test]
fn bilinear_gradient_and_ghost_creases() {
    let g = fixture();
    assert_eq!(g.gradient([1., 1., 0.]), Ok([-0.375, -0.625, 0.]));
    for t in [-0.5, 0.5, 1.5, 2.5] {
        for p in [[1., t, 0.], [t, 1., 0.]] {
            assert_eq!(g.gradient(p), Err(Error::Unknown));
        }
    }
    assert_eq!(g.gradient([0.5_f64.next_down(), 1., 0.]).unwrap()[0], 0.625);
    assert_eq!(g.gradient([0.5_f64.next_up(), 1., 0.]).unwrap()[0], -0.375);
    assert_eq!(g.sample([0., 0., 0.]), Ok(0.25));
    assert_eq!(g.sample([-1., 0., 0.]), Ok(0.));
    assert_eq!(g.gradient([1., f64::MAX, 0.]), Ok([0.; 3]));
}

#[test]
fn bounds_cover_full_hat_sum_over_odd_and_singleton_grids() {
    for (nx, ny) in [(1, 1), (1, 9), (9, 1), (7, 5), (31, 18)] {
        let samples: Vec<_> = (0..nx * ny)
            .map(|i| ((17 * i + 4) % 37) as f64 / 18. - 1.)
            .collect();
        let g = Grid::decode((0, 1), nx, ny, &bytes(&samples)).unwrap();
        let hat = |t: f64, i: usize| (1. - (t - (i as f64 + 0.5)).abs()).max(0.);
        let probe = |p: Vec3, r: Interval| {
            let expected: f64 = samples
                .chunks_exact(nx)
                .enumerate()
                .map(|(j, row)| {
                    let line: f64 = row.iter().enumerate().map(|(i, v)| hat(p[0], i) * v).sum();
                    hat(p[1], j) * line
                })
                .sum();
            assert_eq!(g.sample(p).unwrap(), expected);
            assert!(
                r.lo <= expected && expected <= r.hi,
                "{p:?} -> {expected} in {r:?}"
            );
        };
        for k in 0..128 {
            let x = (k * 41 % (nx + 3)) as f64 - 1.5;
            let y = (k * 47 % (ny + 3)) as f64 - 1.5;
            let min = [x.next_down(), y.next_up(), 0.];
            let max = [
                x + (k % 7) as f64 * 0.43,
                y.next_up() + (k % 5) as f64 * 0.57,
                0.,
            ];
            let bounds = g.bounds(Aabb { min, max }).unwrap();
            // Bilinear extrema occur at vertices after splitting the box
            // on all centre lines. Include those interior vertices too.
            let knots = |axis: usize| {
                [min[axis], (min[axis] + max[axis]) * 0.5, max[axis]]
                    .into_iter()
                    .chain(
                        (0..=nx.max(ny) + 1)
                            .map(|i| i as f64 - 0.5)
                            .filter(move |&v| v >= min[axis] && v <= max[axis]),
                    )
            };
            for a in knots(0) {
                for b in knots(1) {
                    probe([a, b, 0.], bounds);
                }
            }
        }
    }
}

#[test]
fn signed_surface_probe_map_checks_flat_tool_clearance() {
    // A second use. Synthetic measured heights in mm, some below datum.
    // Positive z - height means the tool is above the represented surface.
    let heights = [
        0., 0.25, 0., -0.25, -0.125, 0.125, 0.5, 0., -0.125, -0.25, 0., 0.25, 0., -0.375, -0.25,
    ];
    let scan = Grid::decode((81, 2), 5, 3, &bytes(&heights)).unwrap();
    let mut b = GraphBuilder::new();
    let z = b.z().unwrap();
    let h = b
        .push(Node::External {
            id: 81,
            revision: 2,
        })
        .unwrap();
    let clearance = b.sub(z, h).unwrap();
    let graph = b.finish(clearance).unwrap();
    let eval = Evaluator::new(&graph, Some(&scan)).unwrap();
    let tool = Aabb {
        min: [2.5, 0.5, 0.375],
        max: [4.5, 2.5, 0.375],
    };
    let r = eval.bounds(tool).unwrap();
    assert!(r.lo > 0.374 && r.hi < 0.751);
    assert_eq!(eval.sample([1.5, 1.5, 0.375]), Ok(-0.125));
    assert_eq!(eval.gradient([1., 1., 0.375]), Ok([-0.3125, -0.1875, 1.]));
}

#[test]
fn a_reopened_graph_rejects_a_swapped_grid_or_another_shape() {
    let original = bytes(&[0.125, 0.5, 1., 0.25, 0., 0.75]);
    let saved = Grid::from_asset(7, 3, 2, &original).unwrap();
    let g = external_plate(7, saved.revision()).unwrap();
    let g = Graph::from_bytes(&g.to_bytes().unwrap()).unwrap();
    let reopened = Grid::from_asset(7, 3, 2, &original).unwrap();
    let sample = |grid: &Grid| Evaluator::new(&g, Some(grid)).unwrap().sample([1., 1., 3.]);
    assert_eq!(sample(&reopened), sample(&saved));
    assert!(sample(&reopened).is_ok());
    let mut changed = original.clone();
    changed[0] ^= 1;
    for other in [
        Grid::from_asset(7, 3, 2, &changed).unwrap(),
        Grid::from_asset(7, 2, 3, &original).unwrap(),
    ] {
        assert_ne!(other.revision(), saved.revision());
        assert_eq!(sample(&other), Err(Error::Missing));
    }
}
