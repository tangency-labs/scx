// Written for solidcorex.
//! Run with `cargo run --release -p scx-field-mesh --example mesh_bench`
use scx_field::{Aabb, Sphere};
use scx_field_mesh::{MeshError, Settings, mesh};
use std::{hint::black_box, time::Instant};

#[allow(
    clippy::disallowed_types,
    reason = "Only the benchmark reports elapsed wall time."
)]
fn main() -> Result<(), MeshError> {
    let sphere = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let space = Aabb {
        min: [-1.5; 3],
        max: [1.5; 3],
    };
    for tolerance in [0.36, 0.18] {
        let settings = Settings {
            tolerance,
            max_cells: 100_000,
        };
        let m = mesh(&sphere, space, settings)?;
        assert!(m.is_closed_preview());
        let bound = m.surface_distance_bound(&sphere)?;
        let mut timings = [std::time::Duration::ZERO; 11];
        for t in &mut timings {
            let start = Instant::now();
            let result = mesh(black_box(&sphere), space, settings)?;
            *t = start.elapsed();
            black_box(result);
        }
        timings.sort_unstable();
        println!(
            "tol_mm={tolerance} triangles={} visited={} one_way_bound_mm={bound:.6} median={:?}",
            m.triangles.len(),
            m.visited_cells,
            timings[5]
        );
    }
    Ok(())
}
