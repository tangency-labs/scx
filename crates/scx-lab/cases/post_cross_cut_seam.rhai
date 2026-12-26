// Written for solidcorex. Apache-2.0.
// A post (a cylinder of radius 10, height 20, on the z axis) cut across by a cylinder of
// radius `rc` along y whose axis passes through (off, *, 15); the cut's edges (between faces
// from the post and faces from the cut) are rounded or chamfered. The post's seam (the
// meridian through its frame's x axis) is turned `seam` degrees about z: at 0 it lies in the
// mirror plane y = 0 and ends on the cut's curved edge, which once split that edge's blend
// in two (PF5460).
//
// `tool` cuts instead with a slot (PF7089): 6 wide, from the post's axis outwards along +x, its
// floor at 14 (`rc` and `off` are then not used); its whole mouth is blended.
//
// The cylinder reaches above the post's top, so the edges taken are the curve on the post's wall
// and the straight edge across its top, meeting at two corners.
//
// `wall` = "ring" cuts four shallow slots into the wall below the cut, 90 degrees apart, each a
// plane chord 7.01 from the axis and 0.6 high, two at height 0.4 and two at 1.4. Every
// full-height line of the wall meets one, so the seam is in pieces wherever it is, and at some
// angles it can't be turned clear of the round (PF7082).
//
// `opening` puts another opening in the wall in the cut's place: a bore of radius 2 along x at
// height 12 ("bore"), or that bore with a second one, radius 1.5 at height 4, on the post's
// seam, which it cuts in two ("two_bores", PF7087). The bore's mouth is then blended; with the
// seam at 14 degrees and r 1 the blend's band runs across the seam. `rc` and `off` are the
// cross cut's alone, `tool` its shape.
// Expected: the volume does not depend on the seam, and scx's blend is split the same way at
// every seam (the pin as reference where it builds).

describe("post_cross_cut_seam", "A post cut across by a cylinder; the cut's edges blended, with the post's seam turned to every place along them");

let seam  = param("seam", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let rc    = param("rc", 10.0, #{ min: 6.0, max: 14.0, unit: "mm" });
let off   = param("off", 10.0, #{ min: 4.0, max: 14.0, unit: "mm" });
let r     = param("r", 2.0, #{ min: 0.25, max: 3.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
let tool  = choice("tool", "cylinder", ["cylinder", "slot"]);
let wall  = choice("wall", "plain", ["plain", "ring"]);
let opening = choice("opening", "cross_cut", ["cross_cut", "bore", "two_bores"]);

let post = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [cos_deg(seam), sin_deg(seam), 0.0]), 10.0, 20.0);
let cut  = if opening != "cross_cut" {
    cylinder(frame([5.0, 0.0, 12.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0, 20.0)
} else if tool == "slot" {
    box(frame([0.0, -3.0, 14.0], [0.0, 0.0, 1.0]), 40.0, 6.0, 20.0)
} else {
    cylinder(frame([off, -15.0, 15.0], [0.0, 1.0, 0.0]), rc, 30.0)
};
let stock = post;
if wall == "ring" {
    for k in 0..4 {
        let a = 56.0 + 90.0 * k;
        let c = cos_deg(a);
        let s = sin_deg(a);
        let z = if k % 2 == 0 { 0.4 } else { 1.4 };
        // from the chord plane outward, 24 long and centred on the direction `a`
        let slot = box(frame([7.01 * c + 12.0 * s, 7.01 * s - 12.0 * c, z], [0.0, 0.0, 1.0], [c, s, 0.0]), 10.0, 24.0, 0.6);
        stock = subtract(stock, slot);
    }
}
if opening == "two_bores" {
    let out = [cos_deg(seam), sin_deg(seam), 0.0];
    let from = [6.0 * out[0], 6.0 * out[1], 4.0];
    stock = subtract(stock, cylinder(frame(from, out), 1.5, 20.0));
}
let body = subtract(stock, cut);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(post, cut), r) } else { chamfer(body, between(post, cut), r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("seam", #{ seam: steps(0.0, 345.0, 24), r: [0.5, 2.0] });
sweep("ring", #{ wall: ["ring"], seam: [0.0, 83.0, 84.0, 85.0, 86.0, 87.0, 88.0, 90.0, 91.0, 93.0, 95.0, 97.0, 99.0, 100.0, 101.0, 104.0, 180.0, 256.0, 260.0, 265.0, 272.0, 274.0, 276.0, 277.0] });
sweep("shape", #{ rc: [8.0, 10.0, 12.0], off: [6.0, 10.0, 12.0], r: [1.0, 2.0], blend: ["round", "chamfer"] });
sweep("bores", #{ opening: ["bore", "two_bores"], seam: [0.0, 5.0, 11.0, 12.0, 14.0, 17.0, 30.0, 180.0], r: [0.5, 1.0], blend: ["round", "chamfer"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ seam: 90.0 });
gate(#{ seam: 180.0 });
gate(#{ blend: "chamfer", r: 1.0 });
gate(#{ wall: "ring", seam: 180.0 });
// the slot's whole mouth rounded, the seam clear of it and on its floor's edge
gate(#{ tool: "slot", r: 1.0, seam: 45.0 });
gate(#{ tool: "slot", r: 1.0 });
// the user's chamfer of the whole mouth
gate(#{ tool: "slot", blend: "chamfer", r: 2.2, seam: 45.0 });
gate(#{ opening: "two_bores", seam: 14.0, r: 1.0 });
