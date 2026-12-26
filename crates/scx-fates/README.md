# scx-fates

Says what became of each face, edge and vertex over a chain of edits. This is what lets an
application keep hold of "that face" while a part changes.

## What it handles

- One edit: whether an entity was kept, changed, split, merged or deleted.
- A chain of edits, followed forward from a name or back to its origin.
- The role a face plays in the body that made it, such as a wall or a cap.
- A history written as bytes or text and read back.

## Main entry points

- `Fate`: what one edit did to one entity.
- `Step`: one edit, from the `Changes` an operation returns.
- `History`: `History::push`, `History::follow`, `History::origins`, `History::fold`.
- `Roles` and `Role`.
- `History::to_bytes`, `History::from_bytes`, `History::to_text`, `History::from_text`.
- `FateError`, `LoadError`.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-brep](../scx-brep/README.md) and
  [scx-record](../scx-record/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-fates.md). This page is generated and may lag behind the source.
- [Changes, provenance and attributes](../../docs/01-architecture.md#26-changes-provenance-and-attributes).
- [Ids and identity](../../docs/07-conventions.md#8-ids-and-identity).
