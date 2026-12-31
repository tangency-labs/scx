# scx-num

The numbers under the kernel: vectors, transforms, intervals, exact predicates, units and work
budgets. It depends only on `scx-base` and names no curve, surface or body.

## What it handles

- 2-D and 3-D points and vectors, small and general matrices, frames, rigid and affine maps, and
  extents (bounding boxes) in one, two and three dimensions.
- Interval arithmetic rounded outward, interval vectors, Taylor models and series. These are what
  the layers above build certificates on.
- Exact predicates for orientation in the plane and in space and for the in-circle test, exact sums
  and rationals of bounded size.
- [`scx-fmath`](../scx-fmath/README.md)'s elementary functions (`fmath`) and error-free
  transformations (`eft`), re-exported while the crates above move to `scx_fmath`.
- Typed lengths and tolerances, work budgets and stop flags.
- Certificates: a claim, its bound, and how the bound was found.

## Main entry points

- `vector3d::{Point3, Vec3, UnitVec3}`, `vector2d::Point2`, `frame::Frame`, `transform::Affine`.
- `units::{Length, Accuracy, Resolution}` and `coincident`, the one rule for when two things count
  as one.
- `budget::{Budget, Stop}`, which every iterating routine takes.
- `cert::{Cert, Basis, Recorded, Owed, Proofs}`. `Proofs::Prove`, the default, proves every recorded
  bound. `Proofs::Sample` lets named places decide by samples, and records what is still owed a
  proof.
- `interval::Ivl`, `taylor_model`, `predicates`, `expansion`, `fmath`.
- `error::{NumError, ErrorKind}`: the kinds of error the whole kernel uses.

Lengths are in millimetres and angles in radians throughout the kernel.

## How it fits

Builds on [`scx-base`](../scx-base/README.md) and [`scx-fmath`](../scx-fmath/README.md) alone.

Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-num.md). This page is generated and may lag behind the source.
- [Conventions](../../docs/07-conventions.md): units, angles, frames, numbers and determinism.
- [Tolerances](../../docs/09-tolerances.md): accuracy, resolution and certificates.
