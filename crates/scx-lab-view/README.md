# scx-lab-view

The viewer for the case lab: change a case's parameters with sliders and see the part built, in a
window or in the browser.

## What it handles

- The published cases of [scx-lab](../scx-lab/README.md), under either proof mode.
- The part in 3-D, with faces coloured by the kind of surface, and faces and edges picked by id.
- A section view: the part cut open by a plane set with a slider. The hatching is where the
  material is; what is not hatched is empty.
- The lab's report beside it: outcome, findings, warnings and unmet expectations.
- The same case built on solidcore, side by side (feature `pin`, on by default).
- An editor for a case's script.

## Running it

The crate is a workspace of its own. Without solidcore, in a window:

```sh
cargo run --release --manifest-path crates/scx-lab-view/Cargo.toml --bin scx-lab-view --no-default-features
```

With the default features it links solidcore, so run `cargo xtask link-pin` first. For the browser,
build it with [trunk](https://trunkrs.dev) from this directory; `Trunk.toml` and `index.html` are
set up for that.

`lab-worker` is the browser's background worker. `lab-preview` draws small pictures of cases to
files.

## Main entry points

- `app`: the window. `job`: what the worker runs. `scene`, `render`, `camera`: the 3-D view. `section`: cutting it.
- `report`, `points`, `picker`, `editor`: the panels.

It is built on egui, eframe and wgpu.

## How it fits

- Builds on [scx-base](../scx-base/README.md), [scx-num](../scx-num/README.md),
  [scx-nurbs](../scx-nurbs/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-brep](../scx-brep/README.md), [scx-record](../scx-record/README.md),
  [scx-tess](../scx-tess/README.md), [scx-lab](../scx-lab/README.md) and
  [scx-lab-pin](../scx-lab-pin/README.md).
- Nothing depends on it.
