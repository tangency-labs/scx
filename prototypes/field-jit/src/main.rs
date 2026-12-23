// Written for solidcorex. Apache-2.0.
//! Benchmark a graph from a local SCXF file, including native IPC costs.
#![forbid(unsafe_code)]
use field_jit::Native;
use scx_field::{Graph, Node};
use scx_field_eval::Evaluator;
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};
use std::{env, error::Error, fs::File, hint::black_box, io::Read, path::PathBuf, time::Instant};

fn graph() -> Result<Graph, Box<dyn Error>> {
    if let Some(path) = env::args_os().nth(1) {
        let mut bytes = Vec::new();
        File::open(path)?
            .take(8 * 1024 * 1024 + 1)
            .read_to_end(&mut bytes)?;
        return Ok(Graph::from_bytes(&bytes)?);
    }
    Ok(Graph {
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
    })
}

#[allow(
    clippy::disallowed_types,
    reason = "Benchmark measurements only. Results are independent of time."
)]
fn main() -> Result<(), Box<dyn Error>> {
    let graph = graph()?;
    let libs =
        env::var_os("SCX_JIT_LIBS").map_or_else(|| PathBuf::from("target/release"), PathBuf::from);
    let reference = Evaluator::new(&graph, None)?;
    let start = Instant::now();
    let mut native = Native::compile(&graph, &libs)?;
    println!(
        "compile_ms={:.3} units_per_point={}",
        start.elapsed().as_secs_f64() * 1000.,
        native.sample_work().units()
    );
    assert_eq!(reference.sample_work()?, native.sample_work());
    let stop = Stop::new();
    for n in [256, 65536] {
        let points: Vec<_> = (0..n)
            .map(|i| {
                Point3::new(
                    f64::from(i % 32) - 16.,
                    f64::from(i / 32 % 32) - 16.,
                    f64::from(i / 1024) - 32.,
                )
            })
            .collect();
        let mut budget = Budget::unlimited();
        let expected = reference.batch_with_budget(&points, &mut budget, &stop)?;
        let outputs = native.batch(&points, &mut budget, &stop)?;
        assert_eq!(expected.len(), outputs.len());
        for (a, b) in expected.iter().zip(outputs) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        let mut cpu = Vec::new();
        let mut jit = Vec::new();
        for i in 0..18 {
            let start = Instant::now();
            if matches!(i % 4, 0 | 3) {
                black_box(reference.batch_with_budget(&points, &mut budget, &stop)?);
                cpu.push(start.elapsed());
            } else {
                black_box(native.batch(&points, &mut budget, &stop)?);
                jit.push(start.elapsed());
            }
        }
        cpu.sort();
        jit.sort();
        println!(
            "points={n} packed_us={:.2} native_us={:.2} bitwise_match=true",
            cpu[4].as_secs_f64() * 1e6,
            jit[4].as_secs_f64() * 1e6
        );
    }
    Ok(())
}
