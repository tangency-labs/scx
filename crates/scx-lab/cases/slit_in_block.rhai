// Written for solidcorex. Apache-2.0.
// A long block (L along x, W across, H tall) with a slit cut down into its top along its length,
// at `e` from the side face y = 0, `w` wide and `d` deep: through (out of both end faces) or
// blind (its two ends `g` short of the end faces). The slit's rims (the top face's edges on the
// slit) are chamfered `s`. PF6259 (Brett 12-21, the chamfer runs-off family round option F,
// D95): sweep s across e, the thickness of the wall between the slit and the side face:
// - s < e: an ordinary chamfer, the wall keeps a strip of top face;
// - s = e: the chamfer's top foot is the block's side edge: the wall's top is a knife edge;
// - s > e: D59's plane runs on past the top face and cuts the side face, so the wall's top is
//   the chamfer's slanted face and the side face is lowered to H - (s - e);
// - through: the chamfers run off both end faces;
// - blind with s > g: the end rims' chamfers run off through the end faces.
// All planar: each level t (0..s) down from the top removes the slit's rectangle grown by t on
// every side and clipped by the block, less the slit itself; the volumes are exact, in the
// points' notes and in tests/slit_in_block.rs. The other wall (W - e - w) is kept thicker than
// any s, a blind slit at least 4 long (L >= 24, g <= 10) and the floor at least 2 thick (H >= 8,
// d <= 6).

describe("slit_in_block", "A slit along a long block near a side face, rims chamfered past the wall's thickness (D59 run-on) and off the end faces");

let L    = param("L", 60.0, #{ min: 24.0, max: 120.0, unit: "mm" });
let W    = param("W", 20.0, #{ min: 16.0, max: 40.0, unit: "mm" });
let H    = param("H", 10.0, #{ min: 8.0, max: 20.0, unit: "mm" });
let e    = param("e", 2.0, #{ min: 0.5, max: 5.0, unit: "mm" });
let w    = param("w", 3.0, #{ min: 1.0, max: 6.0, unit: "mm" });
let d    = param("d", 4.0, #{ min: 4.0, max: 6.0, unit: "mm" });
let s    = param("s", 1.0, #{ min: 0.1, max: 3.5, unit: "mm" });
let g    = param("g", 3.0, #{ min: 0.5, max: 10.0, unit: "mm" });
let ends = choice("ends", "through", ["through", "blind"]);
let blend = choice("blend", "chamfer", ["none", "chamfer"]);

let up = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
let block = box(up, L, W, H);
let slit = if ends == "through" {
    box(frame([-1.0, e, H - d], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), L + 2.0, w, d + 1.0)
} else {
    box(frame([g, e, H - d], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), L - 2.0 * g, w, d + 1.0)
};
let body = subtract(block, slit);
// the block's 6 faces with its top split in two by a through slit (one face with a hole round a
// blind one), the slit's walls and floor, and a blind slit's two ends
expect(body, #{ check: "clean", faces: if ends == "through" { 10 } else { 11 } });
show(body);

if blend == "chamfer" {
    let out = chamfer(body, between(face(block, "+z"), slit), s);
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("wall", #{ s: [0.5, 1.0, 1.5, 1.9, 2.0, 2.1, 2.5, 3.0, 3.5], ends: ["through", "blind"] });
sweep("ends", #{ g: [1.0, 2.0, 3.0, 4.0], s: [1.0, 2.5, 3.5], ends: ["blind"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ s: 2.0 });
gate(#{ s: 3.0 });
gate(#{ ends: "blind", s: 3.5 });
