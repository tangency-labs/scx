# From a load case to an implicit plate

A fixed, deterministic topology optimization experiment. It runs on the CPU,
uses only local SCX crates, and sits outside the kernel workspace. From here
with the repository toolchain installed, use a new output directory.

```sh
cargo test --locked --release -- --include-ignored
cargo run --locked --release -- out
```

The run writes three files, replacing files with those names in the directory.

- `history.csv` gives the evaluated state index, SIMP exponent, physical
  mean on retained cells, weighted compliance in N mm and largest proposed
  change to a design variable.
- `density.f64le` holds 100 grids of 84 rows by 114 columns, little-endian
  doubles, x fastest. The first sample is at (0.5, 0.5) mm. Excluded cells
  read as zero. A row advances in positive y.
- `density.scfg` is the final analyzed density at level 0.5, interpolated
  bilinearly between centers and intersected with 0 ≤ z ≤ 6 mm. It has
  negative interior and general scalar semantics. Use the CPU evaluator.
  Even the bore boundaries follow the grid. This graph makes no minimum
  feature, connectivity, or manufacturing guarantees.

## Compare the same plate with a grid provider

After the run above, in this directory:

```sh
cargo run --locked --release --example grid -- out
```

The example uses the last frame in `out/density.f64le`. It writes or
replaces two files and reopens them through the existing CPU evaluator.

- `density-external.scfg` keeps the contour and both caps in the graph.
  Only the density sum becomes an external reference.
- `density-grid.f64le` supplies its 114 × 84 row-major doubles. The example
  host binds asset 1 using a revision computed from the sample convention,
  dimensions and exact bytes. It recomputes the revision on opening the
  file, so a same-length substitution can return `Missing`. Keep both
  files together. Regenerate older pairs that used the frame number.
  The graph carries no path, dimensions or samples. A different asset
  needs its own host binding and a changed asset needs a new revision.

The example checks point agreement and prints metered timings, mean bound
widths and zero-containing interval counts. Each pair is in expanded graph,
grid provider order. It tests squares at z = 3 mm and cubes with the same
centers. The comparison excludes asset loading and graph compilation.

The load, geometry and material are fixed in the source. The [research
note](../../docs/research/116-idler-density.md) gives the model assumptions,
comparison and limitations.
