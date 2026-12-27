# scx-iges

Imports and exports IGES 5.3 solids and sheets, through the geometry and topology code of
[scx-step](../scx-step/README.md).

## What it handles

- Export of solids as manifold solid B-reps (entity 186), with their voids, and of sheets as shells
  (514), on analytic surfaces and rational B-splines.
- Import of B-rep solids and shells with their topology, and of trimmed surfaces (144, 143 and bare
  128), which are sewn into shells.

## Main entry points

- `import`: IGES text to bodies. It takes the STEP reader's `ReadOptions` and returns its `Import`.
- `read`: text to a `File`, its directory and parameter data.
- `to_step`: a `File` restated as a STEP exchange, with a `Translated` report. A file whose length
  unit is unknown is refused by name (`UnresolvedUnit`).
- `to_step_with_scale`: the same, with the caller's millimetres per unit for such a file.
- `write_bodies`: bodies to IGES text, in millimetres.
- `IgesError` and `Malformed`: name the fields, directory entry or line at fault.

Compressed and binary IGES files are refused.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-p21](../scx-p21/README.md),
  [scx-brep](../scx-brep/README.md) and [scx-step](../scx-step/README.md).
- No other crate here depends on it; applications use it directly.
