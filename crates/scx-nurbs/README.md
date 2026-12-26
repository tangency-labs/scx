# scx-nurbs

Knot vectors, B-spline bases, Bézier helpers and NURBS curves as plain data.

## What it handles

- Curves in any dimension, polynomial or rational, checked once when they are built.
- Evaluation and derivatives, with a chosen side at a break.
- Edits that return a new curve: knot insertion and removal, splitting, trimming, joining, reversal,
  degree elevation and reduction, and extension past an end. Edits that approximate (removal and
  reduction) stay within a certified bound.
- Fitting: interpolation with end conditions, and least squares.
- Shape tests: whether a curve is a line, planar, or a circular or elliptical arc.
- Arc length, deviation between curves, and a tree of spans for fast searches.
- Several curves on one knot vector, edited together. Surface nets and skinning use these.

## Main entry points

- `KnotVector`, `Basis`, `BasisDerivs`.
- `NurbsCurve`: `NurbsCurve::trimmed`, `NurbsCurve::joined`, `NurbsCurve::remove_knots`,
  `NurbsCurve::reduce_degree`, `NurbsCurve::derivative_curve`, `NurbsCurve::span_tree`.
- `CompatibleCurves`: curves sharing a knot vector.
- `fit`, `bezier`, `conic`, `length`, `deviation`, `extend_by`: the modules for each subject.
- `NurbsError`: why a curve cannot be built or evaluated.

The highest degree is `MAX_DEGREE`.

## How it fits

- Builds on [scx-num](../scx-num/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-nurbs.md). This page is generated and may lag behind the source.
- [Parameter domains](../../docs/07-conventions.md#3-parameter-domains).
