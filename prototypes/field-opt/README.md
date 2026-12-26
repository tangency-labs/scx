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

The load, geometry and material are fixed in the source. The [research
note](../../docs/research/116-idler-density.md) gives the model assumptions,
comparison and limitations.
