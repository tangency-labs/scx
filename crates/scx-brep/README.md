# scx-brep

The body itself: a boundary representation of regions, shells, faces, edges and vertices, with the
geometry held by value. Every operation in the kernel reads and returns this type.

## What it handles

- Solids, sheets, wires and mixed bodies, with several regions and with edges shared by more than
  two faces.
- Two forms of a body. `Brep` is finished and never changes. `Draft` is the editable form, and
  `Draft::finish` checks it and turns it back into a `Brep`.
- Cheap copies: an edit shares every record it does not touch.
- Reading a body through views (`Face`, `Edge`, `Loop`, `Use` and so on) and through derived data
  such as boxes and box trees.
- A record of what each edit changed, and carrying an application's own data across it.
- Copying and moving bodies, and putting several into one.

## Main entry points

- `Brep`, `Draft`, `Document` (which holds the resolution).
- `FaceId`, `EdgeId`, `VertexId`, `ShellId`, `RegionId`, and `Entity` for any of them.
- `Changes`, `Origin`, `carry`: what became of each entity.
- `op::Cx`: what every operation takes: the document, the settings, scratch space, a stop flag and a
  trace sink. `op::PlainCx` makes one with the defaults.
- `op::Settings`, `op::Done`, `op::Warning`.
- `Unfinished`: why a draft does not finish.

An id names an entity of one body. It stays the same across an edit that keeps the entity.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md) and
  [scx-surface](../scx-surface/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-brep.md). This page is generated and may lag behind the source.
- [Body model](../../docs/01-architecture.md#2-body-model) and
  [the calling convention](../../docs/01-architecture.md#63-the-calling-convention).
- [Glossary](../../docs/08-glossary.md): fins, uses, loops and shells.
- [Typical flow](../../docs/11-api.md#the-typical-flow) of an operation.
