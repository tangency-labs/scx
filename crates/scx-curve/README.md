# scx-curve

Analytic curves in space and in the plane as plain data, and the enums that hold any curve the
kernel uses.

## What it handles

- Lines, circles, ellipses, parabolas and hyperbolas, in 3-D and 2-D, and NURBS curves beside them.
- The curves that appear in a surface's parameter plane, such as a line in angle and height or a
  plane's oblique section of a cylinder.
- Points, derivatives and tangent directions, in floating point and in intervals from the same code.
- Nearest points in closed form for the analytic kinds.
- Restriction, reversal and transformation, each returning a new curve.
- Exact NURBS forms, offsets in a plane, helices, arc length, and the least and greatest distance
  between two curves.
- Checks on a curve's shape, such as sharp ends and corners that are not smooth.
- Proofs that a NURBS curve lies on a circle, turns one way about an axis and sweeps an angle.

## Main entry points

- `Line`, `Circle`, `Ellipse`, `Parabola`, `Hyperbola`, and `Line2`, `Circle2`, `Ellipse2`,
  `Parabola2`, `Hyperbola2`.
- `Curve` and `Curve2`: any of these or a NURBS curve.
- `Curve::eval_many`, `Curve::restrict`, `Curve::reversed`, `Curve::transformed`.
- `Foot`, `Closest` and `Inversion`: the answers to a nearest-point question.
- `nurbs_form`, `offset_hermite`, `helix`, `proximity`.
- `certificate`: `on_circle`, `turn_about_axis`, `arc_sweep` and their verdict, `Proof`.
- `CurveError`: why a curve cannot be built or edited.

Angles are in radians, and a circle's parameter is its angle from the frame's x axis.

For a trimmed ellipse, `Curve::invert_within` says whether the nearest point of the
whole ellipse is on the arc. Pass that result to `Curve::foot_within_metered` for
the nearest point on the arc. When the whole ellipse's nearest point lies outside,
one extra unit covers checking the second local minimum against both ends.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md) and
  [scx-algo](../scx-algo/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-curve.md). This page is generated and may lag behind the source.
- [Curve and surface kinds](../../docs/01-architecture.md#73-curve-and-surface-kinds).
