# scx-frames

Structural frames: members swept along lines and arcs, with their ends cut to fit, and the plates
that join them.

## What it handles

- A section swept along a chain of lines and arcs.
- Ends cut square, by a plane, by a mitre, or coped to fit round tubes.
- Straight members trimmed or extended to another member or to a plane.
- Gussets across a joint, and plates laid over several members.
- A section's corners, and what an end plate needs from the wall behind it.

## Main entry points

- `Member`, `End`, and `member`, which builds the body.
- `order` and `reversed`: put a path's pieces in order.
- `axis`, `extent`, `trim`, with `Target`.
- `cope`, `fit`, `Tube`, `Mate`, `Template`.
- `gusset`, `corners`, `joint_plate`, `joint_lines`, `end_plate`: the modules for each part.
- `FramesError`.

`member` does not check its result against the body contract. The caller runs `contract` from
[scx-check](../scx-check/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-make](../scx-make/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-frames.md). This page is generated and may lag behind the
  source.
