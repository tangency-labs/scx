// Written for solidcorex. Apache-2.0.
// Two cylinders end on (PF9589, a user's design in its own size): A of radius 25 stands from z 0 to 30,
// B on it from A's top circle to the same circle 30 higher moved over by 30 / tan(lean), a loft
// (10 over at lean 71.565051). The `end_on` joint of the case two_cylinders until row PF10852.
//
// Their joint is A's whole top circle, and as B leans over it the edge is sharp outward on one
// side, inward on the other and smooth where it turns, at two points; the round `size` shrinks to
// nothing there. `rim` halves draws B's circles in two arcs that end at those two points, so each
// edge bends one way or the other; whole draws each as one circle, so one edge does both. The
// volume of the two is pi 25^2 60 at every lean.

// The default is the two joined: solidcore refuses the round (the points hold it).
describe("cylinders_end_on", "A leaning cylinder standing on the end of an upright one of the same radius; the joint's edge, outward on one side and inward on the other, rounded or chamfered");

let lean  = param("lean", 71.56505117707799, #{ min: 15.0, max: 90.0, unit: "deg" });
let blend = choice("blend", "none", ["none", "round", "chamfer"]);
let size  = param("size", 5.0, #{ min: 0.01, max: 10.0, unit: "mm" });
let rim   = choice("rim", "halves", ["halves", "whole"]);

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let a = cylinder(frame([0.0, 0.0, 0.0], up, across), 25.0, 30.0);
let circle = if rim == "halves" { disc([0.0, 0.0], 25.0, [0.0, 180.0]) } else { disc([0.0, 0.0], 25.0) };
let over = 30.0 * cos_deg(lean) / sin_deg(lean);
let b = loft(frame([0.0, 0.0, 30.0], up, across), circle, frame([0.0, over, 60.0], up, across), circle);
let body = union(a, b);
expect(body, #{ check: "clean", volume: [pi() * 625.0 * 60.0, 0.0001] });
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

sweep("lean", #{ lean: [60.0, 71.56505117707799, 80.0], blend: ["round"], size: [1.0, 5.0], rim: ["halves", "whole"] });
gate(#{});
