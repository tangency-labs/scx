// Written for solidcorex. Apache-2.0.
// A sphere of radius 25 less a bar of radius 15 along y, its axis `h` above the sphere's
// centre, and the edge where the two meet rounded by `r`. At h 10.1 the bar's top pokes out of
// the sphere, so the edge is one loop: round the opening on both sides and over the top
// through two knife tips, where the faces meet at about 4 degrees.
//
// Two seams end on the loop, the bar's at (15, +-17.26, 10.1) and the sphere's at `seam`
// degrees round z. Neither is an edge of the solid, so neither may change the round.
//
// Expected, h 10.1: the round is the solid's opening, every point a ball of radius r inside
// it can cover. Its volume, from the set of the balls' centres (Steiner's formula) and again by
// counting points within r of that set (no kernel in either):
//   r 2: 36554.028660   r 6: 29812.247815   r 6.5: 28411.181048
//   r 8: 22902.959115   r 10: 6709.740458
// A ball fits up to r 10.05, half the solid's thickness under the bar (25 + 10.1 - 15 = 20.1).
// Past it the solid holds no ball and there is nothing to build: a refusal.

describe("bar_through_sphere", "A sphere with a bar cut through it off centre: the loop where they meet, through two knife tips, rounded up to the largest ball that fits");

let r    = param("r", 6.0, #{ min: 0.5, max: 12.0, unit: "mm" });
let h    = param("h", 10.1, #{ min: 10.05, max: 14.0, unit: "mm" });
let seam = param("seam", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let blend = choice("blend", "round", ["none", "round"]);

let ball = sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [cos_deg(seam), sin_deg(seam), 0.0]), 25.0);
let bar = cylinder(frame([0.0, -30.0, h], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), 15.0, 60.0);
let body = subtract(ball, bar);
expect(body, #{ check: "clean" });
show(body);

if blend == "round" {
    let out = round(body, between(ball, bar), r);
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ r: [1.0, 2.0, 3.0, 3.7, 4.0, 5.0, 6.0, 6.25, 6.5, 6.7, 7.0, 8.0, 9.0, 10.0, 10.1] });
sweep("seam", #{ r: [2.0, 6.0, 8.0], seam: [0.0, 30.0, 45.0, 90.0, 180.0, 270.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{ r: 2.0 });
gate(#{});
gate(#{ r: 6.5 });
gate(#{ r: 8.0 });
gate(#{ r: 10.0 });
gate(#{ r: 10.1 });
