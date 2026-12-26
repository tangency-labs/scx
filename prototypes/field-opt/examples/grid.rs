// Written for solidcorex. Apache-2.0.
//! Compare metered SCX queries through both serialized graphs on the same
//! final state. Run after field-opt, with its output directory as argument.
use field_opt::{HEIGHT, WIDTH, external_plate, grid::Grid};
use scx_field::{Aabb, Error, Field, Graph};
use scx_field_eval::Evaluator;
use scx_num::budget::{Budget, Stop};
use std::{
    fs,
    hint::black_box,
    io::{Read, Seek, SeekFrom},
    path::PathBuf,
    time::Instant,
};

const ID: u64 = 1;
const BYTES: usize = WIDTH * HEIGHT * 8;

#[allow(
    clippy::disallowed_types,
    reason = "Benchmark timings only. No field result depends on wall time."
)]
fn compare(n: usize, mut query: impl FnMut(usize) -> Result<(), Error>) -> Result<[f64; 2], Error> {
    let mut runs = [[0.; 2]; 7];
    // Warm both paths before alternating their order between runs.
    query(0)?;
    query(1)?;
    for (i, run) in runs.iter_mut().enumerate() {
        for j in [i % 2, 1 - i % 2] {
            // Repeat the much shorter grid pass to keep each timed interval
            // in the millisecond range. Every pass replays identical inputs.
            let repeats = if j == 0 { 1 } else { 64 };
            let start = Instant::now();
            for _ in 0..repeats {
                query(j)?;
            }
            run[j] = start.elapsed().as_secs_f64() * 1e9 / (repeats * n) as f64;
        }
    }
    Ok([0, 1].map(|j| {
        let mut x = runs.map(|run| run[j]);
        x.sort_by(f64::total_cmp);
        x[3]
    }))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = PathBuf::from(
        std::env::args_os()
            .nth(1)
            .ok_or("usage: grid OUTPUT_DIRECTORY")?,
    );
    let mut raw = fs::File::open(dir.join("density.f64le"))?;
    if raw.metadata()?.len() != 100 * BYTES as u64 {
        return Err(Error::Invalid.into());
    }
    raw.seek(SeekFrom::End(-(BYTES as i64)))?;
    let mut bytes = vec![0; BYTES];
    raw.read_exact(&mut bytes)?;

    let revision = Grid::from_asset(ID, WIDTH, HEIGHT, &bytes)?.revision();
    let compact = external_plate(ID, revision)?.to_bytes()?;
    let original = fs::read(dir.join("density.scfg"))?;
    let hats = Graph::from_bytes(&original)?;
    fs::write(dir.join("density-grid.f64le"), bytes)?;
    fs::write(dir.join("density-external.scfg"), &compact)?;
    let grid = Grid::from_asset(
        ID,
        WIDTH,
        HEIGHT,
        &fs::read(dir.join("density-grid.f64le"))?,
    )?;
    let reference = Graph::from_bytes(&fs::read(dir.join("density-external.scfg"))?)?;
    let graphs = [
        Evaluator::new(&hats, None)?,
        Evaluator::new(&reference, Some(&grid))?,
    ];
    let stop = Stop::new();
    let mut seed = 817u32;
    let mut random = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        f64::from(seed) / 4294967296.
    };
    // The same 128 centres for every width. Largest footprints stay inside.
    let centers: Vec<_> = (0..128)
        .map(|_| [16. + 82. * random(), 16. + 52. * random(), 3.])
        .collect();
    let points: Vec<_> = (0..512)
        .map(|_| [-1. + 116. * random(), -1. + 86. * random(), 3.])
        .collect();
    for &p in &points {
        let first = graphs[0].sample(p)?;
        let second = graphs[1].sample(p)?;
        assert_eq!(first.to_bits(), second.to_bits(), "point {p:?}");
    }
    println!(
        "hat nodes {} bytes {} | external nodes {} bytes {} + {} sample bytes",
        hats.nodes.len(),
        original.len(),
        reference.nodes.len(),
        compact.len(),
        BYTES
    );
    let mut work = [0; 2];
    let sample = compare(points.len(), |j| {
        let mut budget = Budget::unlimited();
        for &p in &points {
            black_box(graphs[j].sample_with(black_box(p), &mut budget, &stop)?);
        }
        work[j] = budget.used();
        Ok(())
    })?;
    println!(
        "{} points: median ns/query {sample:.1?} mean units {:?}",
        points.len(),
        work.map(|w| w as f64 / points.len() as f64)
    );
    for cube in [false, true] {
        for size in [1., 8., 32.] {
            let h = size / 2.;
            let boxes: Vec<_> = centers
                .iter()
                .map(|&[x, y, z]| {
                    let d = if cube { h } else { 0. };
                    Aabb {
                        min: [x - h, y - h, z - d],
                        max: [x + h, y + h, z + d],
                    }
                })
                .collect();
            let mut width = [0.; 2];
            let mut mixed = [0; 2];
            for j in 0..2 {
                for (&cell, &center) in boxes.iter().zip(&centers) {
                    let range = graphs[j].bounds(cell)?;
                    let value = graphs[0].sample(center)?;
                    assert!(range.lo <= value && value <= range.hi);
                    width[j] += range.hi - range.lo;
                    mixed[j] += usize::from(range.lo <= 0. && range.hi >= 0.);
                }
                width[j] /= boxes.len() as f64;
            }
            let time = compare(boxes.len(), |j| {
                let mut budget = Budget::unlimited();
                for &b in &boxes {
                    black_box(graphs[j].bounds_with(black_box(b), &mut budget, &stop)?);
                }
                work[j] = budget.used();
                Ok(())
            })?;
            println!(
                "{} {size:2} mm: mean width {width:.6?} mixed {mixed:?} median ns/query {time:.1?} mean units {:.2?}",
                if cube { "cube" } else { "slice" },
                work.map(|w| w as f64 / boxes.len() as f64)
            );
        }
    }
    Ok(())
}
