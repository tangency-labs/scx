# scx-forms-clearance

Proves that a smooth surface shaped by a control cage stays clear of a body.

## What it handles

- The limit surface over chosen faces of a cage, against the faces of a finished body.
- An offset that the surface must keep from the body.
- How far to raise chosen control points so that the surface clears.

## Main entry points

- `clearance`: answers `Answer::Kept`, `Answer::Broken` or `Answer::Unproven`, with the least
  distance measured.
- `raise`: the smallest raises that help. This is a guide; prove the result with `clearance`.
- `target`: the body as a tree of certified pieces.
- `separate` and `round`: the planes between two hulls, and hulls of round faces.
- `ClearanceError`.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-surface](../scx-surface/README.md),
  [scx-forms-model](../scx-forms-model/README.md), [scx-brep](../scx-brep/README.md) and
  [scx-bodyq](../scx-bodyq/README.md).
- No other crate here depends on it; applications use it directly.
