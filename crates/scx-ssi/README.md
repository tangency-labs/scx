# scx-ssi

Where two surfaces meet: closed forms first, then a general marcher for the pairs that have none.

## What it handles

- Any two surfaces over their extents.
- Exact curves for the pairs of analytic surfaces that have a closed form, and the plane section of
  every analytic kind.
- Traced branches, with their nodes and isolated touches, for the other pairs. Each traced branch
  carries its curves in both parameter planes.
- The curve whose images in two views are known, found where their extrusions meet.

## Main entry points

- `intersect`: both methods in order. It returns an `Answer`.
- `analytic::intersect` and `analytic::section_by_plane`: the closed forms.
- `general::intersect`: the marcher, which returns `general::Traced`.
- `views`: a curve from two views.
- `SsiError`: a typed refusal, for example for a singular meeting.

A closed-form answer is final, an empty one included. It carries the curves in space; the caller
gets their pcurves from `pcurve_of` in [scx-surface](../scx-surface/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md) and [scx-surface](../scx-surface/README.md).
- Used by [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-boolean](../scx-boolean/README.md), [scx-hlr](../scx-hlr/README.md),
  [scx-local](../scx-local/README.md), [scx-taper](../scx-taper/README.md),
  [scx-blend](../scx-blend/README.md), [scx-offset](../scx-offset/README.md) and
  [scx-step](../scx-step/README.md).

## More

- [Public items](../../docs/api/scx-ssi.md). This page is generated and may lag behind the source.
