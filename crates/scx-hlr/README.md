# scx-hlr

Drawing views: which edges and outlines of a set of bodies are visible from a direction, and which
are hidden.

## What it handles

- Scenes of one or more bodies, each placed by a rigid frame.
- Silhouettes of planes, cylinders, cones, spheres and tori in closed form, and of freeform faces
  traced to a certified tolerance.
- Every drawn edge and silhouette cut into visible and hidden spans.
- Outlines: the parts of an edge between a face turned to the viewer and one turned away.
- Curves projected along a direction onto a plane, and the rim of a tool as it is swept.

## Main entry points

- `View`: the direction of sight and the screen's axes.
- `prepare`: makes a `Scene`.
- `Scene::hidden_lines`: a `Drawing` of lines and spans, each with a `Visibility`.
- `Scene::silhouettes`, `Scene::outlines`, `silhouettes`, `outline`, `trace_silhouettes`.
- `plane_projection`, `crossings_along`, `sweep_rim`.

`examples/drawing_perf.rs` measures one view of several parts:

```sh
cargo run --release -p scx-hlr --example drawing_perf
```

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md) and [scx-bodyq](../scx-bodyq/README.md).
- Used by [scx-make](../scx-make/README.md).

## More

- [Public items](../../docs/api/scx-hlr.md). This page is generated and may lag behind the source.
