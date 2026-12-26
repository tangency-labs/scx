// Written for solidcorex. Apache-2.0.
// A block 40 x 30 x 5 with a boss of radius 10.5 on its top whose axis stands over the block's
// front edge, so half the boss overhangs the front. The foot of the half on the block is
// rounded with radius r (PF6562, the shape of solidcraft #4174 in plain values).
//
// The boss's own seam ends where the foot does, on the front edge, and the round's contact on
// the top runs out along that edge there.
//
// Expected, for every r here (the round stays on the block's top): the block and the boss,
// 6000 + 30 pi R^2, and half a turn of the foot's section about the axis,
// pi (r^2 (R + r / 2) - (pi r^2 / 4 (R + r) - r^3 / 3)); 10 faces.
//
// With `inset` the axis stands that far behind the front edge and the boss runs down to the
// block's bottom, and with `front` the block's
// front edge either side of the boss is then rounded with that radius, those two edges alone
// (PF8645). Each runs on smoothly into the end of the foot's round, so its round ends square
// there, its ball rolled onto the foot's round just before: three more faces each. Volume by
// integration at r 2, inset 6, front 2: 16687.937316.

describe("boss_over_edge", "A boss standing over a block's front edge, the half of its foot on the block rounded: the boss's seam ends where the round does, and the front edge either side is rounded up to it");

let r = param("r", 2.0, #{ min: 0.25, max: 4.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round"]);
let inset = param("inset", 0.0, #{ min: 0.0, max: 8.0, unit: "mm" });
let front = param("front", 0.0, #{ min: 0.0, max: 4.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let block = box(frame([-20.0, 0.0, 0.0], up, across), 40.0, 30.0, 5.0);
let base = if inset > 0.0 { 0.0 } else { 5.0 };
let boss = cylinder(frame([0.0, inset, base], up, across), 10.5, 35.0 - base);
let body = union(block, boss);
expect(body, #{ check: "clean", faces: 9 });
show(body);

if blend == "round" {
    let out = round(body, between(face(block, "+z"), face(boss, "side")), r);
    expect(out, #{ check: "clean", faces: 10 });
    show(out);
    if front > 0.0 {
        let done = round(out, edges_at([[-19.0, 0.0, 5.0], [19.0, 0.0, 5.0]]), front);
        expect(done, #{ check: "clean", faces: 16 });
        show(done);
    }
}
gate(#{});
gate(#{ inset: 6.0, front: 2.0 });
