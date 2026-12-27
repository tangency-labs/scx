// Written for solidcorex. Apache-2.0.
// Cylinder B, of tunable radius and lean, united with a static cylinder A; the joint edges
// (between faces from A and faces from B, chosen by origin) rounded or chamfered.
//
// The dimensions are placeholders, those of crates/scx-boolean/tests/crossed_cylinders.rs
// (radius 1, length 6), until the real ones are given: A lies along x, centred on the
// origin; B starts on A's axis at the origin and leans from A's axis x (lean 0) towards z
// (lean 90, square to A), and ends 2 past A's wall along its own axis at every lean.
//
// `joint` end_on (PF9589, a user's design in its own size) stands them on end instead: A of radius 25
// from z 0 to 30, B from its top circle to the same circle 30 higher moved over by 30 / tan(lean),
// a loft (10 over at lean 71.565051). Their joint is A's whole top circle, and as B leans over it
// the edge is sharp outward on one side, inward on the other and smooth where it turns, at two
// points; the round `size` shrinks to nothing there. `rim` halves draws B's circles in two arcs that
// end at those two points, so each edge bends one way or the other; whole draws each as one circle, so one edge
// does both. `rb` has no part in it. The volume of the
// two is pi 25^2 60 at every lean.

describe("two_cylinders", "Cylinder B (tunable radius, lean) united with static cylinder A; joint rounded or chamfered");

let rb    = param("rb", 0.5, #{ min: 0.1, max: 1.0, unit: "mm" });     // rb = RA: walls tangent
let lean  = param("lean", 90.0, #{ min: 15.0, max: 90.0, unit: "deg" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
let size  = param("size", 0.1, #{ min: 0.01, max: 10.0, unit: "mm" });
let joint = choice("joint", "crossed", ["crossed", "end_on"]);
let rim   = choice("rim", "halves", ["halves", "whole"]);

const RA = 1.0;
const LA = 6.0;

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let a = if joint == "end_on" {
    cylinder(frame([0.0, 0.0, 0.0], up, across), 25.0, 30.0)
} else {
    cylinder(frame([-LA / 2.0, 0.0, 0.0], [1.0, 0.0, 0.0]), RA, LA)
};
let b = if joint == "end_on" {
    let circle = if rim == "halves" { disc([0.0, 0.0], 25.0, [0.0, 180.0]) } else { disc([0.0, 0.0], 25.0) };
    let over = 30.0 * cos_deg(lean) / sin_deg(lean);
    loft(frame([0.0, 0.0, 30.0], up, across), circle, frame([0.0, over, 60.0], up, across), circle)
} else {
    let lb = RA / sin_deg(lean) + 2.0;
    cylinder(frame([0.0, 0.0, 0.0], [cos_deg(lean), 0.0, sin_deg(lean)]), rb, lb)
};
let body = union(a, b);
if joint == "end_on" {
    expect(body, #{ check: "clean", volume: [pi() * 625.0 * 60.0, 0.0001] });
} else {
    expect(body, #{ check: "clean" });
}
show(body);

if blend != "none" {
    let out = if blend == "round" {
        round(body, between(a, b), size)
    } else {
        chamfer(body, between(a, b), size)
    };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{
    rb: steps(0.25, 1.0, 4),
    lean: steps(30.0, 90.0, 3),
    blend: ["none", "round", "chamfer"],
    size: [0.05, 0.1],
});

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ rb: 0.5, lean: 90.0, blend: "none" });
gate(#{ rb: 0.5, lean: 90.0, blend: "round", size: 0.1 });
gate(#{ rb: 0.5, lean: 60.0, blend: "chamfer", size: 0.1 });
