# scx-check

Proves that a body is sound, and lists what is wrong with one that is not.

## What it handles

- The body contract: a manifold, closed body whose shells face outward and nest correctly.
- Certified gaps between edges, faces and vertices against the accuracy the body records.
- Faces that cross or touch where they should not, loops that cross, faces that fold, and radius
  failures on curves.
- Checking only what an edit could have changed.

## Main entry points

- `contract`: returns `Proved`, the only way to get one. `contract_since` proves an edit of a body
  already proved.
- `Featured`: a proved body with its changes and report, which the feature crates return.
- `check` and `check_since`: return `Findings`, each a finding or a named `Undecided`.
- `Scope`: how much to check. `Scope::Full` includes every pair of faces; `Scope::Feature` leaves
  the pairs out, for a check after each edit.
- `Contacts`: whether a body may touch itself along an edge or at a vertex.
- `largest_gap`, `faces_cross`, `loops_cross`.

An operation does not check its own result against the contract. The caller does, or the feature
crate.

## Flat corners on sheets

The surface test finds natural corners where both partial derivatives exceed
the section tolerance in length and are parallel within half a degree. For a
NURBS sheet the body check reports the first such corner that isn't proved
outside the face: the trim shows it outside, and every edge passes it by more
than its records leave open. This includes a corner on the boundary, since the
sheet still lacks a regular normal there. The exception for a sharp edge fading
into a setback corner (PF5177) still applies.

Splitting a sheet can therefore give different findings on two faces that share
the same surface. Only the surface test is cached. The check against each face's
trim runs after the cache lookup.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-record](../scx-record/README.md),
  [scx-mass](../scx-mass/README.md) and [scx-bodyq](../scx-bodyq/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-check.md). This page is generated and may lag behind the source.
- [Operations: properties, not dumps](../../docs/02-testing.md#5-operations-properties-not-dumps).
