# Box difference comparison with Fidget

Median ns per point for the public query APIs and maximum sampled absolute
difference in field value between Fidget and SCX.

| Points | SCX scalar | SCX batch | Fidget VM slice | Max difference (mm) |
|---:|---:|---:|---:|---:|
| 1 | 291.9 | 410.4 | 450.2 | 8.50e-7 |
| 256 | 386.4 | 59.1 | 127.1 | 9.36e-7 |
| 65,536 | 380.7 | 59.9 | 198.9 | 9.44e-7 |

SCX scalar was fastest for one point. The packet path had the lowest median
for both larger batches. All scalar and batch SCX results matched bitwise.
There were zero observed inside/outside disagreements with Fidget. These
sampled differences give no bound on the error near a general zero set.

## Method

An independent Rust host compares the public SCX APIs at `9d4bd9989` (plus lint attributes) with the
[0.6.0 Fidget core VM](https://docs.rs/fidget-core/0.6.0/fidget_core/).
The host uses the published MPL-2.0 library as a separate benchmark dependency.
No upstream implementation was copied. SCX does not depend on Fidget.

Both compile once and query the same integer grid from `examples/bench.rs`.
Subtract a sphere of radius 8 centred at (10,10,10) from a cube of half-width
12 centred at the origin, in mm. Use the first N points of the grid, so the
smaller cases have less spatial variation and lie outside the solid. Compute
the same max of box distance and negated sphere distance. This is a field,
with no general guarantee of Euclidean distance to the result.

* SCX uses f64 primitive instructions, normalized norms and interleaved XYZ.
  Scalar calls include per-point scratch allocation. Batch calls allocate
  output and scratch per call and process eight-point packets where possible.
* Fidget uses a reusable f32 float-slice evaluator over a tape of elementary
  arithmetic operations with separate XYZ slices, direct sums of squares
  and borrowed output. The comparison excludes JIT, trace simplification,
  interval pruning, meshing and device operations.
* Each run processes 262,144 points per implementation. Rotate order between
  rounds, discard the first round, take the median of nine wall-clock times.
  Exclude input conversion, compilation and correctness checks. Validate all
  SCX batch outputs against scalar bits and compare finite VM samples against
  SCX scalar. A sign mismatch compares the predicates value < 0.
* Rust 1.100.0, default release profile, x86_64 Linux cloud machine reporting
  Intel Xeon Platinum 8573C. Concurrent builds shared a four-CPU quota.
  These are workload and API observations. Scheduling noise, allocation,
  precision, data layout and different primitive costs preclude conclusions
  about the relative speed of the underlying algorithms in isolation.

## Reproduce

Create a separate Cargo project outside SCX. Adjust the local paths in this
manifest, save the host as `src/main.rs`, then run `cargo run --release` from
that project. The SCX workspace lockfile does not cover this external host.

```toml
[package]
name="comparison"
version="0.0.0"
edition="2024"
[dependencies]
fidget-core="=0.6.0"
scx-field={path="/workspace/scx/crates/scx-field"}
scx-field-eval={path="/workspace/scx/crates/scx-field-eval"}
```

```rust
use fidget_core::{context::Tree, shape::EzShape, vm::VmShape};
use scx_field::{Field, Graph, Node};
use scx_field_eval::Evaluator;
use std::{hint::black_box, time::Instant};
fn main() {
    let [x, y, z] = [Tree::x(), Tree::y(), Tree::z()];
    let [a, b, c] = [x.abs() - 12., y.abs() - 12., z.abs() - 12.];
    let cuboid = (a.max(0.).square() + b.max(0.).square() + c.max(0.).square()).sqrt()
        + a.max(b).max(c).min(0.);
    let s = ((x - 10.).square() + (y - 10.).square() + (z - 10.).square()).sqrt() - 8.;
    let f = VmShape::from_tree(&cuboid.max(-s));
    let tape = f.ez_float_slice_tape();
    let mut vm = VmShape::new_float_slice_eval();
    let scx = Evaluator::new(
        &Graph {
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
        },
        None,
    )
    .unwrap();
    for n in [1usize, 256, 65536] {
        let pts: Vec<_> = (0..n)
            .map(|i| {
                [
                    (i % 32) as f64 - 16.,
                    (i / 32 % 32) as f64 - 16.,
                    (i / 1024) as f64 - 32.,
                ]
            })
            .collect();
        let [u, v, w] = [0, 1, 2].map(|i| pts.iter().map(|p| p[i] as f32).collect::<Vec<_>>());
        let vals = scx.batch(&pts).unwrap();
        let cmp = vm.eval(&tape, &u, &v, &w).unwrap();
        assert_eq!(cmp.len(), n);
        let mut err = 0.0_f64;
        let mut disagreement = 0;
        for ((&p, &d), &t) in pts.iter().zip(&vals).zip(cmp.iter()) {
            assert_eq!(d.to_bits(), scx.sample(p).unwrap().to_bits());
            assert!(t.is_finite());
            err = err.max((f64::from(t) - d).abs());
            disagreement += usize::from((d < 0.) != (t < 0.));
        }
        let mut times: [Vec<f64>; 3] = Default::default();
        for round in 0..10 {
            for j in 0..3 {
                let k = (round + j) % 3;
                let start = Instant::now();
                for _ in 0..262144 / n {
                    match k {
                        0 => {
                            for &p in &pts {
                                black_box(scx.sample(black_box(p)).unwrap());
                            }
                        }
                        1 => {
                            black_box(scx.batch(black_box(&pts)).unwrap());
                        }
                        _ => {
                            black_box(
                                vm.eval(&tape, black_box(&u), black_box(&v), black_box(&w))
                                    .unwrap(),
                            );
                        }
                    }
                }
                if round != 0 {
                    times[k].push(start.elapsed().as_nanos() as f64 / 262144.);
                }
            }
        }
        println!(
            "n={n} err={err} signs={disagreement} median={:?}",
            times.map(|mut v| {
                v.sort_by(f64::total_cmp);
                v[4]
            })
        );
    }
}
```
