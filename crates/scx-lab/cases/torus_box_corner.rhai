// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick N (12-19, row PF5977; row PF5935). Uses the torus and one blend over
// several joints; the box is made of slabs so its upright edges have an origin.
//
// A torus (major 20, minor 5, on the z axis) less a 32 x 32 box centred on the axis: the box's
// corners (at radius 22.6) cut through the torus's outer half, leaving four arched pieces. At each cut
// corner the box's upright edge (concave) meets the curves where the box's faces cut the torus.
// Rounding those curves and the upright edges together: scx (gate 1093) builds a body the check refuses
// (SurfaceFlaw Crease, axis V, knot 0.5, on the corner patches), as in the design; the pin builds it
// (one corner, r 1: 7566.045733 mm3, 12 faces). At r 0.5 both build but differ by 0.024 mm3 (scx (gate 1093)
// 7583.893408 in 5.6 s, the pin 7583.869055 in 0.3 s). The curves alone (no upright edge) are built
// by both at r 0.5, up to half 16.8 (the mitre ends at 16.824; rows PF5935, PF11522).
// The box's upright edges alone (edges uprights, the default: a point both build valid) round to
// the same body on both, 7596.117233 mm3 at r 1, the faces split differently.
// One upright and one cut curve that meets it (edges one_curve, row PF7352): both
// build it at r 0.25 and 0.5. The pin's corner patch is folded at 0.75 and 1; scx refuses the corner by
// name there, but builds the NURBS twin at 0.75, its patch not folded.
// Expected: the pin as reference.

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point is gated beside it.
describe("torus_box_corner", "A torus with a box cut from its middle; the box corners' upright edges and cut curves rounded together");

let half  = param("half", 16.0, #{ min: 15.0, max: 17.5, unit: "mm" });
let r     = param("r", 1.0, #{ min: 0.25, max: 1.5, unit: "mm" });
let edges = choice("edges", "uprights", ["none", "uprights", "curves", "corner", "one_curve"]);

const L = 40.0;
let ring = torus(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 20.0, 5.0);
let bx = box(frame([-half, -L, -10.0], [0.0, 0.0, 1.0]), 2.0 * half, 2.0 * L, 20.0);
let by = box(frame([-L, -half, -10.0], [0.0, 0.0, 1.0]), 2.0 * L, 2.0 * half, 20.0);
let hole = intersect(bx, by);
let body = subtract(ring, hole);
expect(body, #{ check: "clean" });
show(body);

if edges != "none" {
    let out = if edges == "curves" {
        round(body, between(ring, hole), r)
    } else if edges == "uprights" {
        round(body, between(bx, by), r)
    } else if edges == "one_curve" {
        // the upright at (-half, half) and the upper curve on the wall x = -half that ends on it
        let wall = face(bx, "-x");
        let curve = on_side(between(ring, wall), [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        round(body, [curve, between(wall, face(by, "+y"))], r)
    } else {
        round(body, [between(ring, hole), between(bx, by)], r)
    };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ half: [15.5, 16.0, 17.0], r: [0.5, 1.0], edges: ["curves", "corner"] });

gate(#{ edges: "none" });
gate(#{ });
gate(#{ edges: "uprights", r: 0.5 });
gate(#{ edges: "curves", r: 0.5 });
gate(#{ edges: "corner" });
gate(#{ edges: "corner", r: 0.5 });
