# scx-base

solidcorex base layer: shared non-numeric helpers used across the workspace. It depends on nothing
in the workspace and nothing outside the standard library, and it is available to layer 0
(`scx-num`).

## What goes in

To keep this crate small and predictable, anything placed here must meet four rules:

- No geometry, tolerances or numerics.
- Depends on nothing else in the workspace.
- Needed by several unrelated crates.
- Settled behaviour, documented, with its own thorough tests.

## What it handles

- `budget`: the work budget of an iterating routine (`Budget`), its stop flag (`Stop`) and what
  each ends it with (`Exhausted`, `Stopped`).
- `error`: the five error kinds (`ErrorKind`) and the source-chain formatter (`chain`).
- `hash`: the one fixed hash (`mix`, `finalize`, `FixedHasher`, `FixedState`) and the seeded
  deterministic random generator (`Rng`).
- `union_find`: disjoint sets of indices (`root`, `join`) in a slice.

## How it fits

Builds on nothing: the standard library is its only dependency. Listed at the top of `layers.txt`
and in `[base]`, below `scx-num`, so every crate in the workspace can reach it.

## More

- [Architecture](../../docs/01-architecture.md)
- [Conventions](../../docs/07-conventions.md): determinism and fixed hashing.
