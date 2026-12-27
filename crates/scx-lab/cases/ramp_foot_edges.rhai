// Written for solidcorex. Apache-2.0.
// A user's design (2026-12-26, "ramp narrows to point") from its plain values (PF9558, PF9589): a block
// 60 x 20 x 20 with a quarter-round ramp of radius 20 cut out of its end x = 60, so the ramp runs out flat
// at the bottom edge there. On the side y = 0 the bottom edge and the ramp's edge touch, tangent, at (60, 0, 0),
// and the side narrows to a point between them. Those two edges are rounded `r`, in one blend or alone.
//
// What the sliders change: the two rounds take r of the side each, so they run into each other
// where the side is narrower than that, from x = 60 - sqrt(20^2 - (20 - w)^2) on, w about 2 r; the
// meeting moves back along the block as r grows. One edge alone runs out at the point.

describe("ramp_foot_edges", "A block whose end is a round ramp that runs out flat: the side narrows to a point between two edges that touch there, both rounded");

let r     = param("r", 2.0, #{ min: 0.1, max: 12.0, unit: "mm" });
let edges = choice("edges", "ramp", ["bottom", "ramp", "both"]);

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let block = box(frame([0.0, 0.0, 0.0], up, x), 60.0, 20.0, 20.0);
let rod = cylinder(frame([60.0, -5.0, 20.0], [0.0, 1.0, 0.0], x), 20.0, 30.0);
let body = subtract(block, rod);
expect(body, #{ check: "clean", faces: 6, volume: [24000.0 - 2000.0 * pi(), 0.00001] });
show(body);
let bottom = between(face(block, "-y"), face(block, "-z"));
let slope = between(face(block, "-y"), face(rod, "side"));
let out = round(body, if edges == "bottom" { [bottom] } else if edges == "ramp" { [slope] } else { [bottom, slope] }, r);
expect(out, #{ check: "clean" });
show(out);
gate(#{});
