# scx-p21

Reads and writes STEP files at the level of their text: the exchange structure of ISO 10303-21
("Part 21"), with the geometry entities of Part 42, units and product structure as plain data. It
builds no bodies.

## What it handles

- Parsing a file's text into entities, and writing them back so that they read as the same exchange.
- Files with several data sections, and, when asked, files that end early.
- The curves, surfaces and topology entities of Part 42.
- Units, and products with their assembly structure.
- Which application protocol a file declares: AP203, AP214, or AP242 and its edition.
- Limits on size and memory, and progress reporting with cancellation.

## Main entry points

- `parse`, `parse_with`, `parse_as`: text to an `Exchange`.
- `write` and `write_into`: an `Exchange` to text.
- `Writer`: builds a data section entity by entity and shares identical ones.
- `Exchange`, `Instance`, `Record`, `Param`, `Header`: the parsed file.
- `part42`, `units`, `product`, `protocol`: typed views of the entities.
- `Limits`, `Progress`, `P21Error`, `Warning`.

[scx-step](../scx-step/README.md) turns the entities into solids and sheets.

## How it fits

- Builds on [scx-num](../scx-num/README.md).
- Used by [scx-step](../scx-step/README.md), [scx-iges](../scx-iges/README.md),
  [scx-cadir](../scx-cadir/README.md), [scx-rig](../scx-rig/README.md) and
  [scx-fuzz](../scx-fuzz/README.md).

## More

- [Public items](../../docs/api/scx-p21.md). This page is generated and may lag behind the source.
