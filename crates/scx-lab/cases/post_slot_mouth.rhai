// Written for solidcorex. Apache-2.0.
// A post (a cylinder of radius 10, height 20, on the z axis) with a slot 6 wide from its axis outwards
// along +x, its floor at 14 (PF7089); the slot's whole mouth (the edges between faces from the post
// and faces from the slot) is rounded or chamfered. The post's seam is turned `seam` degrees about z.
// The `slot` tool of the case post_cross_cut_seam until row PF10852.
// Expected: the volume does not depend on the seam.

describe("post_slot_mouth", "A post with a slot from its axis outwards; the slot's whole mouth rounded or chamfered, with the post's seam turned to every place along it");

let seam  = param("seam", 45.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let r     = param("r", 1.0, #{ min: 0.25, max: 8.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let post = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [cos_deg(seam), sin_deg(seam), 0.0]), 10.0, 20.0);
let slot = box(frame([0.0, -3.0, 14.0], [0.0, 0.0, 1.0]), 40.0, 6.0, 20.0);
let body = subtract(post, slot);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(post, slot), r) } else { chamfer(body, between(post, slot), r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ seam: [0.0, 45.0], r: [0.5, 1.0, 2.0], blend: ["round", "chamfer"] });

// the whole mouth rounded, the seam clear of it and on its floor's edge
gate(#{});
gate(#{ seam: 0.0 });
// the user's chamfer of the whole mouth
gate(#{ blend: "chamfer", r: 2.2 });
// chamfered wider than the slot is deep: the walls are used up (PF12247)
gate(#{ blend: "chamfer", r: 7.0 });
