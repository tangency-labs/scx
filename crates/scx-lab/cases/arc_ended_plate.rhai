// Written for solidcorex. Apache-2.0.
// A plate from y = 0 to 10 and up to x = `length`, 25 high, whose left side is an arc of more than
// half a turn through (0, 0) and (0, 10): it bulges out past both corners. The straight bottom
// edges beside it are chamfered or rounded (solidcraft#33590; row PF7421).
//
// The side turns outward from each corner, so a blend along the edge never meets the arc itself
// near the corner, and the bulge below y = 0 and above y = 10 stays whole. What closes a round inside
// the plate is the caller's `surface` (Brett, D120), as on the block on a log (a chamfer follows under either): `tangent`, scx's
// default, the arc's tangent plane at the corner, x = 5 y / c; `follow`, solidcore's only end, the
// arc's cylinder carried on past the corner the other way. Followed, what the blend takes is
//   int_0^s z(y) (length - right(y)) dy,   right(y) = -c + sqrt(r^2 - (y - 5)^2),
// z = s - y for a chamfer, s - sqrt(2 s y - y^2) for a round, and c^2 = r^2 - 25: smooth in the
// size. A kernel that runs the blend on to the arc's far side takes the bulge with it, a jump in
// the volume at some size (main did past s = 2.25).
//
// The plate is a box united with a cylinder, so `length` must pass the cylinder's far side.
//
// Expected: 6 faces, the arc's and five planes, and one more for each edge blended; the volume
// above (tests/arc_ended_plate.rs).

describe("arc_ended_plate", "Plate whose end is an arc of more than half a turn; the straight bottom edges beside it chamfered or rounded");

let s      = param("s", 3.0, #{ min: 0.1, max: 12.0, unit: "mm" });
let r      = param("r", 65.0 / 12.0, #{ min: 5.1, max: 20.0, unit: "mm" });   // the arc's radius
let length = param("length", 35.0, #{ min: 3.5, max: 1000.0, unit: "mm" });
let blend  = choice("blend", "chamfer", ["none", "chamfer", "round"]);
let edges  = choice("edges", "front", ["front", "both"]);

// what closes a round's end inside the plate; follow is solidcore's
let surface = choice("surface", "follow", ["tangent", "follow"]);

const W = 10.0;
const H = 25.0;

let up = [0.0, 0.0, 1.0];
let c = sqrt(r * r - 25.0);
let plate = box(frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]), length, W, H);
let end = cylinder(frame([-c, 5.0, 0.0], up, [1.0, 0.0, 0.0]), r, H);
if length <= r - c { throw "length must pass the cylinder's far side"; }
let body = union(plate, end);
expect(body, #{ check: "clean", faces: 6 });
show(body);

if blend != "none" {
    let front = between(face(plate, "-y"), face(plate, "-z"));
    let back = between(face(plate, "+y"), face(plate, "-z"));
    let picked = if edges == "both" { [front, back] } else { [front] };
    let out = if blend == "round" { round(body, picked, s, #{ surface: surface }) } else { chamfer(body, picked, s) };
    expect(out, #{ check: "clean", faces: 6 + picked.len() });
    show(out);
}

sweep("size", #{ s: [1.0, 2.0, 2.2, 2.3, 2.5, 3.0, 5.0, 7.0, 9.0], blend: ["chamfer", "round"] });
sweep("bulge", #{ r: [5.1, 5.5, 6.0, 8.0, 12.0], s: [2.0, 3.0, 4.0], blend: ["chamfer", "round"] });
sweep("ends", #{ surface: ["tangent", "follow"], s: [2.0, 3.0, 9.0], blend: ["round"] });

gate(#{});
gate(#{ blend: "round" });
gate(#{ s: 2.0, edges: "both" });
gate(#{ s: 4.8, edges: "both" });
