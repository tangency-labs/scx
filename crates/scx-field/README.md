# scx-field

Fields: solids described by a formula instead of by faces. A field gives a number at every point,
negative inside the solid and positive outside. This crate holds the graph that describes a field,
the interface for querying one, and the file format.

## What it handles

- Graphs of spheres, boxes, coordinates, constants and arithmetic, joined by union, intersection and
  difference, and placed by rigid motions.
- References to outside geometry by asset and revision.
- Helpers that expand into ordinary nodes: cylinders of revolution, extrusions, tori, twists, shells,
  smooth unions and gyroids.
- Saving and reading a graph as bytes, with every node checked.

## Main entry points

- `GraphBuilder`: makes a checked `Graph`, node by node.
- `Graph::validate`, `Graph::to_bytes`, `Graph::from_bytes`.
- `Field`: the trait for values, gradients and bounds over a box.
- `Provider`: resolves references to outside geometry.
- `Node`, `Aabb`, `Interval`, `SampleWork`, `Error`.
- `branch::lower` exposes the competing zero surfaces of a sign expression.

A cylinder of radius 1 about the z axis, built from its formula:

```rust
use scx_field::GraphBuilder;

let mut b = GraphBuilder::new();
let x = b.x()?;
let y = b.y()?;
let xx = b.mul(x, x)?;
let yy = b.mul(y, y)?;
let squared = b.add(xx, yy)?;
let radial = b.sqrt(squared)?;
let radius = b.constant(1.0)?;
let surface = b.sub(radial, radius)?;
let graph = b.finish(surface)?;
assert_eq!(graph.root, surface);
```

## How it fits

- Builds on [scx-num](../scx-num/README.md).
- Used by [scx-field-eval](../scx-field-eval/README.md),
  [scx-field-mesh](../scx-field-mesh/README.md), [scx-field-gpu](../scx-field-gpu/README.md) and
  [scx-hybrid](../scx-hybrid/README.md).

## Semantics

- Coordinates are millimetres. Negative samples are interior, positive samples exterior. Only a signed-distance field gives distance magnitude by definition. The pointwise Boolean operators preserve sign semantics but can introduce degenerate zero sets. A zero alone does not prove a regular boundary or watertight solid.
- `Field::bounds` returns an enclosure over a closed box. Unknown bounds cannot exclude geometry. Fixture enclosures assume IEEE binary64 with gradual underflow, correctly rounded square root and ordinary nearest rounding. Overflows produce uncertainty.
- A rigid node evaluates `child(Rᵀ(p − t))` at parent point `p`. The stored row-major matrix `R` and translation `t` define that expression. The gradient in the parent frame is `R` times the local gradient. Bounds enclose the same transpose pullback.
- The columns of `R` give the local axes in parent coordinates. Validation uses `scx_num::affine_fit::proper_axes` with the kernel frame tolerance `δ = 8 × f64::EPSILON`. Squared lengths must be within δ of one, pairwise dot products within δ of zero and the determinant at least 1 − δ. Validation preserves the stored coefficients. For exactly orthogonal `R`, the pullback inverts the placement `q ↦ Rq + t`. Rounding can break this identity, so a validated placement alone cannot certify distance preservation.
- An external node refers to one asset and revision. The application binds the graph to its asset namespace. The resolver is responsible for checking identity, availability and revision. A graph round trip preserves the reference alone.

## Sign supports

A mesher interested in where two branches meet can use `branch::lower`. It returns ordinary
graphs for the scalar supports and a postfix program combining them. Evaluate all the graphs
with the same point and bindings. Propagate any failure before interpreting the program.
Each field instruction pushes one signed sample. Each binary instruction removes the right
operand, then the left, and pushes their minimum, maximum or difference (maximum with the
negative right operand). A zero stays zero under negation, including where two supports tie.

For example, the zero surfaces of `x - max(y, z)` come from `x - y` and `x - z`. The program
takes their minimum because subtraction reverses the order of the second operands. The same
rule handles division by a negative literal. Multiplication by a variable and other operations
of unknown monotonicity stay intact. Splitting preserves arithmetic order within each branch.
It may expose overflow in a branch that previously lost a comparison.

The program represents signs only. A box in a Boolean operand splits into six planes, while
a box used in arithmetic, moved by a rigid node or negated keeps its distance formula. Reverse comparisons can reuse a field
by taking its difference from an everywhere-negative field. Neither a unique normal nor a
regular surface is guaranteed, and the original graph remains the source for distance queries.

The pass charges the caller's budget for graph validation, each appended or visited node,
support keys and postfix instructions. It polls the caller's stop flag and limits the program to
255 instructions, the number of fields to 64 and each of the additional scratch nodes and
combined output nodes to 65,536. Exhaustion returns no partial program.

## Wire format

The SCXF format has two versions, and may still change. Both use the four-byte magic `SCFG`. The usual file extension is `.scxf`.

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

## Modelling with scalar coordinates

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
