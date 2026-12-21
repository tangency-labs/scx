// Written for solidcorex.
//! Median and p95 API latency on a saved self-contained field.
use scx_field::{Aabb, Error, Field, Graph};
use scx_field_eval::Evaluator;
use std::{hint::black_box, time::Instant};

#[allow(
    clippy::disallowed_types,
    reason = "Only the benchmark uses the wall clock."
)]
fn measure<T>(name: &str, n: u32, mut f: impl FnMut() -> Result<T, Error>) -> Result<(), Error> {
    for _ in 0..5 {
        drop(black_box(f()?));
    }
    let mut times = [0.; 101];
    for time in &mut times {
        let start = Instant::now();
        for _ in 0..n {
            drop(black_box(f()?));
        }
        *time = start.elapsed().as_secs_f64() * 1e3 / f64::from(n);
    }
    times.sort_by(f64::total_cmp);
    println!("{name},{n},{:.7},{:.7}", times[50], times[95]);
    Ok(())
}
fn main() -> Result<(), Error> {
    let bytes = std::fs::read(std::env::args_os().nth(1).ok_or(Error::Invalid)?)
        .map_err(|_| Error::Missing)?;
    let graph = Graph::from_bytes(&bytes)?;
    let e = Evaluator::new(&graph, None)?;
    let p = [60., 22., 1.];
    println!("operation,repetitions_per_sample,median_ms,p95_ms");
    measure("decode", 100, || Graph::from_bytes(black_box(&bytes)))?;
    measure("compile", 100, || Evaluator::new(black_box(&graph), None))?;
    measure("value", 100, || e.sample(black_box(p)))?;
    measure("gradient", 100, || e.gradient(black_box(p)))?;
    measure("bounds", 100, || {
        e.bounds(black_box(Aabb {
            min: p,
            max: [61., 23., 2.],
        }))
    })?;
    for count in [8, 256, 4096, 65536] {
        let ps: Vec<_> = (0..count)
            .map(|i| {
                [
                    f64::from(i % 100),
                    f64::from(i % 159) - 79.,
                    f64::from(i % 13) - 6.,
                ]
            })
            .collect();
        let data = e.batch(&ps)?;
        for (point, value) in ps.iter().zip(data) {
            if e.sample(*point)?.to_bits() != value.to_bits() {
                return Err(Error::Invalid);
            }
        }
        measure(
            &format!("batch_{count}"),
            if count < 256 { 100 } else { 1 },
            || e.batch(black_box(&ps)),
        )?;
    }
    Ok(())
}
