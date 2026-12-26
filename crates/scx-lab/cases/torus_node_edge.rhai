// Written for solidcorex. Apache-2.0.
// Row PF7767. A ring (torus R 7, r 2) and a block whose side y = 5 touches the ring's inner equator
// at N = (0, 5, 0): the side's section is a figure eight with its node at N. The block's top (z = top)
// or its left side (x = x0) passes through N, or up to 1e-6 mm beside it, so the side's face holds two
// of the node's four arms. The section general::intersect answered held one of the two.
//
// Derived, by Gauss-Legendre over (x, z) of 7 - max(5, sqrt((7 - sqrt(4 - z^2))^2 - x^2)), the part of
// the block inside the ring (mm3): top 0: 0.6368715467 (x0 -0.4), 0.3184357733 (x0 0); top 0.2:
// 0.6395771068 and 0.3197885534. The block less the ring is the rest of (0.4 - x0) * 2 * 0.4.

describe("torus_node_edge", "A block whose side touches a ring's inner equator, an edge of the side at the touch");
let top = param("top", 0.0, #{ min: -1.0, max: 1.0, unit: "mm" });
let x0  = param("x0", -0.4, #{ min: -1.0, max: 0.3, unit: "mm" });
let op  = choice("op", "intersect", ["intersect", "subtract", "union"]);
let ring = torus(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]), 7.0, 2.0);
let b = box(frame([x0, 5.0, top - 0.4], [0.0, 0.0, 1.0]), 0.4 - x0, 2.0, 0.4);
let out = if op == "intersect" { intersect(ring, b) } else if op == "subtract" { subtract(b, ring) } else { union(ring, b) };
expect(out, #{ check: "clean" });
show(out);
