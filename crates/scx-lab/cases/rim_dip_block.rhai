// Written for solidcorex. Apache-2.0.
// A loft whose base rim dips in between two corners, against a block whose face holds those
// corners (PF7363).
//
// The loft runs from the square of half-size 10 on z = 0, its -y side an arc dipping in by
// `dip`, to the square of half-size `wide` on z = 20. The block's face is the plane y = -10,
// through the two corners the arc runs between; the block lies past it (`side` far) or before
// it (near). The plane leaves the wall over the arc at one corner and meets it again at the
// other, `20 dip / (wide - 10 + dip)` up between them: scx read that crossing as none where
// the block was far, and every operation failed (`classify_seeds`).
//
//   lean  turns the top's -y side, so the wall over the arc twists.
//   op    body the loft alone; cut the loft less the block; wedge the block less the loft;
//         common and union.
//
// Truth: at wide 13, lean 0 the loft holds 10610.666168812 at dip 0.2 and 10346.161405269 at
// dip 2, and before the plane 692.019051924 and 521.075110717 of it (a cubic in the height,
// integrated exactly, by Simpson's rule along the arc: scx-make's `loft_dip_block`). A loft
// narrower at the top (wide under 10) lies past the plane whole and touches it at the two
// corners alone: the near block then shares no volume with it.

describe("rim_dip_block", "Loft whose base side dips in between its corners, against a block's face through the two corners");

let dip  = param("dip", 0.2, #{ min: 0.0, max: 4.0, unit: "mm" });
let wide = param("wide", 13.0, #{ min: 5.0, max: 20.0, unit: "mm" });
let lean = param("lean", 0.0, #{ min: -3.0, max: 3.0, unit: "mm" });
let side = choice("side", "far", ["far", "near"]);
let op   = choice("op", "cut", ["cut", "wedge", "common", "union", "body"]);

const A = 10.0;     // the base's half-size
let up = [0.0, 0.0, 1.0];
let base = arcs([[-A, -A], [A, -A], [A, A], [-A, A]], [dip, 0.0, 0.0, 0.0], #{});
let top = arcs([[-wide, -wide - lean], [wide, -wide + lean], [wide, wide], [-wide, wide]], [0.0, 0.0, 0.0, 0.0], #{});
let body = loft(frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]), base,
                frame([0.0, 0.0, 20.0], up, [1.0, 0.0, 0.0]), top);
let block = if side == "far" { box(frame([-40.0, -A, -5.0], up), 80.0, 40.0, 40.0) }
            else { box(frame([-40.0, -40.0, -5.0], up), 80.0, 30.0, 40.0) };
let out = if op == "cut" { subtract(body, block) } else if op == "wedge" { subtract(block, body) }
          else if op == "common" { intersect(body, block) } else if op == "union" { union(body, block) }
          else { body };
show(out);
