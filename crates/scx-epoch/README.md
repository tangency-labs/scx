# scx-epoch

The key for a cache of scx bodies. If the key has changed, the cached bodies may differ from what
this build would compute, so evaluate the design again.

## What it handles

- The version of the record format that [scx-record](../scx-record/README.md) writes.
- The results epoch: a digest, worked out at build time, of the source of every kernel crate, the
  manifests, the lock file and the toolchain. Comments and spacing do not change it.

## Main entry points

- `KEY`: this build's `CacheKey`.
- `CacheKey::format` and `CacheKey::epoch`.
- `EPOCH`: the digest alone.

Two builds with the same epoch come from the same kernel source. Different epochs have no order, and
say nothing of whether two results match. No kernel crate depends on this one.

## How it fits

- Builds on [scx-record](../scx-record/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Determinism and parallelism](../../docs/01-architecture.md#8-determinism-and-parallelism).
