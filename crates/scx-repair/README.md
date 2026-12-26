# scx-repair

Mends bodies: heals small defects, sews gaps, patches holes, and puts spline faces back on analytic
surfaces. Every edit it makes is certified.

## What it handles

- Short edges, slivers, empty curve pieces, cusps and faulty loops.
- Open edges sewn within a gap you give. The gap is recorded as the edge's accuracy.
- Holes filled with a plane or a patch, tangent to the faces round them where that is asked.
- Edges that stand off their faces, given the accuracy that covers the certified gap.
- NURBS faces that are proved to be planes, cylinders, cones, spheres or tori, rebuilt as those.

## Main entry points

- `heal`, with a list of `Item`s from `items`.
- `sew`, `patch_holes`, `patch_loop`, `patch_on_face`, `hold_gaps`, `heal_cusps`, `heal_loops`.
- `rebuild_analytic`: returns `Rebuild`, which says what happened to each face.
- `repair`: a list of `Step`s run in order.
- `RepairError`: the cause for each item. `OnItemFailure` says whether to go on after one.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-forms](../scx-forms/README.md), [scx-brep](../scx-brep/README.md),
  [scx-check](../scx-check/README.md), [scx-stitch](../scx-stitch/README.md) and
  [scx-make](../scx-make/README.md).
- Used by [scx-blend](../scx-blend/README.md), [scx-step](../scx-step/README.md),
  [scx-surfacing](../scx-surfacing/README.md) and [scx-rig](../scx-rig/README.md).

## More

- [Public items](../../docs/api/scx-repair.md). This page is generated and may lag behind the
  source.
- [Partial success](../../docs/01-architecture.md#52-partial-success).
- [When a raise is legitimate](../../docs/09-tolerances.md#6-when-a-raise-is-legitimate-judged).
