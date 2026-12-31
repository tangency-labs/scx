# scx-record

The kernel's own file format for bodies and their geometry, in binary and in text. It works on bytes
and strings and opens no files.

## What it handles

- Whole bodies, and every curve and surface kind a body holds.
- Two encodings of the same record. Both keep every bit, so binary to text and back gives the same
  bytes.
- One spelling per value. A record that is spelled any other way is refused.
- Format versions: a record from a newer version is refused as unsupported.

## Records of older versions

Every later scx release will read scx's own binary and text records written by published releases
from format 37 (scx 0.1.0) onward, preserving their recorded meaning. If a documented safety limit
prevents reading, or the meaning cannot be preserved, scx will refuse the record and name the
reason. Dropping support for an old format is not such an exception.

Ids are part of the recorded meaning: a body reads back with the ids its regions, shells, faces,
edges and vertices had, deleted slots included, whichever of these formats it was saved in. An id is
only valid within that one body's record; it is not a name across edits.

One limit already applies: 0.1.0 could write surfaces nested 33 deep, for example 32 rounds each on
the one before. This version reads 32 and refuses more (`ReadCause::TooDeep`).

## Main entry points

- `encode` and `decode`: a body to bytes and back.
- `write_text` and `read_text`: a body to text and back.
- `Record`, `Sink`, `Source`: the traits a new record type uses.
- `Writer`, `Reader`, `TextWriter`, `TextReader`: the two encodings.
- `FORMAT_VERSION`, `Limits`, `ReadError`, `WriteError`.

A decoded body goes through the same finishing checks as any other. A body whose shells were never
proved to face outward reads back with `Brep::sides_hold` false; check it before relying on the
sides.

To cache bodies between runs, key the cache by [scx-epoch](../scx-epoch/README.md). Bodies saved by
solidcore are read by [scx-import-sc](../scx-import-sc/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md) and [scx-brep](../scx-brep/README.md).
- Used by [scx-mass](../scx-mass/README.md), [scx-check](../scx-check/README.md),
  [scx-fates](../scx-fates/README.md), [scx-prismatic](../scx-prismatic/README.md),
  [scx-gears](../scx-gears/README.md), [scx-fabrication](../scx-fabrication/README.md),
  [scx-rig](../scx-rig/README.md), [scx-epoch](../scx-epoch/README.md),
  [scx-lab](../scx-lab/README.md), [scx-lab-pin](../scx-lab-pin/README.md) and
  [scx-lab-view](../scx-lab-view/README.md).

## More

- [Public items](../../docs/api/scx-record.md). This page is generated and may lag behind the
  source.
