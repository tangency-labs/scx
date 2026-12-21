// Written for solidcorex.
//! Run with cargo run --release -p scx-field-eval --example bench
//! Includes allocation of output buffers, excludes compilation and input generation.
use scx_field::{BatchError, Field, Graph, Node};
use scx_field_eval::Evaluator;
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};
use std::{hint::black_box, time::Instant};

#[allow(
    clippy::disallowed_types,
    reason = "Benchmark timings only. Field results never depend on wall time."
)]
fn main() -> Result<(), BatchError> {
    let graph = Graph {
        nodes: vec![
            Node::Box {
                center: [0.; 3],
                half: [12.; 3],
            },
            Node::Sphere {
                center: [10.; 3],
                radius: 8.,
            },
            Node::Difference(0, 1),
        ],
        root: 2,
    };
    let eval = Evaluator::new(&graph, None)?;
    for n in [1, 64, 256, 1024, 4096, 8192, 16384, 32768, 65536] {
        let points: Vec<_> = (0..n)
            .map(|i| {
                [
                    f64::from(i % 32) - 16.,
                    f64::from((i / 32) % 32) - 16.,
                    f64::from(i / 1024) - 32.,
                ]
            })
            .collect();
        let batch = eval.batch(&points)?;
        for (&p, &v) in points.iter().zip(&batch) {
            assert_eq!(v, eval.sample(p)?);
        }
        let repeats = 262144 / n;
        let start = Instant::now();
        for _ in 0..repeats {
            for &p in &points {
                black_box(eval.sample(black_box(p))?);
            }
        }
        let scalar = start.elapsed();
        let start = Instant::now();
        for _ in 0..repeats {
            black_box(eval.batch(black_box(&points))?);
        }
        let batch = start.elapsed();
        let typed: Vec<_> = points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        let mut budget = Budget::new(3 * 262144);
        let stop = Stop::new();
        let start = Instant::now();
        for _ in 0..repeats {
            black_box(eval.batch_with_budget(black_box(&typed), &mut budget, &stop)?);
        }
        let metered = start.elapsed();
        assert_eq!(budget.remaining(), 0);
        println!(
            "n={n} scalar={:.1} ns/point batch={:.1} ns/point budgeted={:.1} ns/point",
            scalar.as_nanos() as f64 / 262144.,
            batch.as_nanos() as f64 / 262144.,
            metered.as_nanos() as f64 / 262144.
        );
    }
    Ok(())
}
