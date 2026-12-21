# scx-field

The v1 prototype defines the shared graph and query interface for SCX issue [#167](https://github.com/tangency-labs/scx/issues/167). The only dependency is scx-num. The public wire types use binary64 arrays. Enclosures use scaled scx-num interval arithmetic.

Run `cargo test -p scx-field` from the SCX workspace.

## Semantics

- Coordinates are millimetres. Negative samples are interior, positive samples exterior. Only a signed-distance field gives distance magnitude by definition. The pointwise Boolean operators preserve sign semantics but can introduce degenerate zero sets. A zero alone does not prove a regular boundary or watertight solid.
- `Field::bounds` returns an enclosure over a closed box. Unknown bounds cannot exclude geometry. Fixture enclosures assume IEEE binary64 with gradual underflow, correctly rounded square root and ordinary nearest rounding. Overflows produce uncertainty. These are reference implementations without independent formal verification.
- A rigid node evaluates `child(Rᵀ(p − t))` at parent point `p`. The stored row-major matrix `R` and translation `t` define that expression. The gradient in the parent frame is `R` times the local gradient. Bounds enclose the same transpose pullback.
- The columns of `R` give the local axes in parent coordinates. Validation uses `scx_num::affine_fit::proper_axes` with the kernel frame tolerance `δ = 8 × f64::EPSILON`. Squared lengths must be within δ of one, pairwise dot products within δ of zero and the determinant at least 1 − δ. Validation preserves the stored coefficients. For exactly orthogonal `R`, the pullback inverts the placement `q ↦ Rq + t`. Rounding can break this identity, so a validated placement alone cannot certify distance preservation.
- An external node refers to one asset and revision. The application binds the graph to its asset namespace. The resolver is responsible for checking identity, availability and revision. A graph round trip preserves the reference alone.

## Prototype wire format

SCXF v1 and v2 are prototype encodings with no stability guarantee.
Both versions use the four-byte magic `SCFG` (SCX field graph). The file extension remains `.scxf`. Earlier experimental files with the `SCXF` prefix must be regenerated from their source graphs. That prefix belongs to scx-prismatic and is rejected by the field decoder.

All multibyte fields are little endian. The header consists of ASCII `SCFG`, a single version byte (1 or 2), a u32 node count (1–65536) and u32 root index. Append records in graph order. Each record has a one-byte tag followed by its payload, without padding. IDs are zero-based u32 indices pointing to earlier records. A vector is three f64 components in X,Y,Z order.

| Tag | Operation | Payload in order |
| --- | --- | --- |
| 1 | Sphere | centre vector, f64 radius |
| 2 | Box | centre vector, half-length vector |
| 3 | Union | left ID, right ID |
| 4 | Intersection | left ID, right ID |
| 5 | Difference | left ID, right ID |
| 6 | Rigid | child ID, three rotation row vectors, translation vector |
| 7 | External | u64 asset ID, u64 revision |

Readers reject trailing bytes, forward references, malformed parameters and unsupported versions or tags. Keep graph resource limits separate from evaluation budgets. A valid DAG can still require large amounts of work when queried at multiple transforms.

## SCXF v2 scalar expressions

Version byte 2 adds these tags to the v1 layout. Writers use v1 for graphs
with only the original tags. External keys retain all 64 bits. JavaScript
writers should use BigInt and explicit little-endian DataView access.

| Tag | Operation | Payload |
| --- | --- | --- |
| 8, 9, 10 | local X, Y, Z in mm | none |
| 11 | finite constant | f64 |
| 12, 13, 14, 15 | add, subtract, multiply, divide | left and right u32 IDs |
| 16, 17, 18, 19, 20 | negate, absolute value, square root, sine, cosine | child u32 ID |

Angles are radians. Authors must maintain consistent units. A formula can
have an arbitrary scale, so its value alone does not give a step distance.
A divisor of zero, negative radicand or arithmetic overflow yields an
unknown sample. Do not infer a crossing across a discontinuity. The CPU
evaluator differentiates spatial coordinates and can decline a derivative
at cusps. Use GraphBuilder for checked Rust authoring or see the
[local query protocol](../scx-field-eval/PROTOCOL.md) for Python and other
binary pipe clients.

## Modeling with scalar coordinates

Start with `GraphBuilder::coordinates`. Apply `twist_z` to change the
query coordinates before constructing a feature. Use `radial` with a
section formula to make a surface of revolution or `extrude` to add
axial caps. The `torus`, `smooth_union`, `gyroid` and `shell` helpers
also expand into ordinary v2 nodes. A failed feature leaves the builder
unchanged. These helpers preserve the portable format and work within
each backend's documented numerical and resource limits.

For example, build a periodic sheet inside a stock box.

```rust
use scx_field::{GraphBuilder, Node};
let mut g = GraphBuilder::new();
let xyz = g.coordinates()?;
let wave = g.gyroid(xyz, 8.)?;
let sheet = g.shell(wave, 0.15)?;
let stock = g.push(Node::Box { center: [0.; 3], half: [10.; 3] })?;
let root = g.intersection(sheet, stock)?;
let graph = g.finish(root)?;
```

The 8 mm period is geometric. The band width is dimensionless and does
not imply a constant wall thickness. Compare the actual wall dimensions
to manufacturing requirements separately.
