// Written for solidcorex. Apache-2.0.
// A slab 60 x 30 x 10 (z -10..0) with a step `h` high on it, its riser `g` back from the slab's
// front edge (row PF6819). `edges` picks the slab's front edge, the step's top edge over it, or
// both in one blend of size `s`. The front blend's band runs `s` in along the slab's top, so past
// the riser's foot where s > g: `wall_foot` "stop" (the default, scx's) keeps the material under
// the foot, the blend standing on the riser carried down; "cut_under" cuts the section whole.
//
// Expected, by the length, size 1, g < 1 (each edge cut as alone; tests/ext.rs):
//   stop       front chamfer g - g^2 / 2; top 1/2, or on a riser lower than 1 h - h^2 / 2;
//   cut_under  1/2 each, less what both take under a riser lower than 1.
// At the defaults (g 0.5, h 1.2) both chamfers take 60 (3/8 + 1/2) = 52.5 of 18000 + 2124.
// The pin has no such choice: its chamfer cuts under the foot, its round stops there.

describe("low_step_edges", "A slab's front edge and the top edge of a low step just behind it, blended together: stop at the riser's foot or cut under it");

let g = param("g", 0.5, #{ min: 0.1, max: 5.0, unit: "mm" });
let h = param("h", 1.2, #{ min: 0.5, max: 10.0, unit: "mm" });
let s = param("s", 1.0, #{ min: 0.1, max: 4.0, unit: "mm" });
let blend = choice("blend", "chamfer", ["none", "round", "chamfer"]);
let edges = choice("edges", "both", ["front", "top", "both"]);
let wall_foot = choice("wall_foot", "stop", ["stop", "cut_under"]);

let up = [0.0, 0.0, 1.0];
let out = [0.0, -1.0, 0.0];
let slab = box(frame([0.0, 0.0, -10.0], up, [1.0, 0.0, 0.0]), 60.0, 30.0, 10.0);
let step = box(frame([0.0, g, 0.0], up, [1.0, 0.0, 0.0]), 60.0, 30.0 - g, h);
let body = union(slab, step);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let front = meeting(slab, [0.0, 0.0, 0.0], up, [0.0, 0.0, 0.0], out);
    let top = meeting(step, [0.0, g, h], up, [0.0, g, h], out);
    let sel = if edges == "front" {
        [front]
    } else if edges == "top" {
        [top]
    } else {
        [front, top]
    };
    let opts = #{ wall_foot: wall_foot };
    let done = if blend == "round" { round(body, sel, s, opts) } else { chamfer(body, sel, s, opts) };
    expect(done, #{ check: "clean" });
    show(done);
}

sweep("step", #{ g: [0.2, 0.5, 0.9, 2.0], h: [0.8, 1.0, 1.2, 2.0, 10.0], wall_foot: ["stop", "cut_under"] });

gate(#{ blend: "none" });
gate(#{});
gate(#{ wall_foot: "cut_under" });
gate(#{ edges: "front" });
gate(#{ h: 2.0, blend: "round" });
