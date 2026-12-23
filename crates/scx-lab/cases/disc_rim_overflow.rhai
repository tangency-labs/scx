// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick A (12-19, row PF5977; rows PF4981, PF4988, PF5931). Uses the blend
// options map's `overflow` (keep_edges, the default on both kernels, or roll_past).
//
// A disc (radius R, thickness h) with an optional "bite": a through cylinder of radius b centred ON the
// rim, at angle `at` from +x. The top rim is rounded with radius r; r > h is overflow: the ball no
// longer fits between the top and the side wall. Two overflow laws, both with closed forms (section
// of the round in the plane through the axis; expect/disc.py integrates them):
//   roll_past  the arc of radius r centred at (R - r, h - r), cut off by the bottom plane;
//   keep_edges the arc tangent to the top and passing through the bottom rim (R, 0), centre
//              (R - c, h - r), c = sqrt(r^2 - (r - h)^2).
// The bite is vertical, so the round and the bite commute: expected = (rounded disc) - (bite).
// The disc is a tall cylinder cut by a box, so the top face comes from the box: between(cyl, top)
// is the top rim alone (the bottom rim is the cylinder's own edge).

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point is gated beside it.
describe("disc_rim_overflow", "Disc's top rim rounded past its thickness (overflow), with a through bite on the rim");

let R    = param("R", 50.0, #{ min: 20.0, max: 80.0, unit: "mm" });
let h    = param("h", 20.0, #{ min: 5.0, max: 40.0, unit: "mm" });
let b    = param("b", 10.0, #{ min: 0.0, max: 20.0, unit: "mm" });      // 0: no bite
let at   = param("at", -8.34, #{ min: -180.0, max: 180.0, unit: "deg" });
let r    = param("r", 22.0, #{ min: 0.5, max: 40.0, unit: "mm" });
let overflow = choice("overflow", "keep_edges", ["roll_past", "keep_edges"]);
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let cyl = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), R, 2.0 * h);
let top = box(frame([-2.0 * R, -2.0 * R, -1.0], [0.0, 0.0, 1.0]), 4.0 * R, 4.0 * R, h + 1.0);
let disc = intersect(cyl, top);
let body = if b > 0.0 {
    let bite = cylinder(frame([R * cos_deg(at), R * sin_deg(at), -1.0], [0.0, 0.0, 1.0]), b, h + 2.0);
    subtract(disc, bite)
} else { disc };
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" {
        round(body, between(cyl, top), r, #{ overflow: overflow })
    } else {
        chamfer(body, between(cyl, top), r, #{ overflow: overflow })
    };
    expect(out, #{ check: "clean" });
    // Within the wall's height the blend is one face across the bite, with one seam, wherever the
    // bite and the wall's own seam stand (row PF7072): the top, the bottom, the wall, the bite and
    // the blend.
    if b > 0.0 && r < h { expect(out, #{ faces: 5, edges: 9, vertices: 6 }); }
    show(out);
}

sweep("grid", #{
    r: [5.0, 15.0, 19.9, 20.0, 22.0, 25.0, 30.0],
    b: [0.0, 2.0, 10.0, 20.0],
    at: [-8.34, 0.0, 90.0],
    overflow: ["roll_past", "keep_edges"],
});
sweep("thin", #{ h: [5.0, 10.0], r: [4.0, 6.0, 12.0, 20.0], b: [0.0, 10.0] });

gate(#{ blend: "none" });
gate(#{ overflow: "roll_past" });                   // the design: r 22, bite 10 at -8.34, roll past
gate(#{ });
gate(#{ b: 0.0, overflow: "roll_past" });
gate(#{ r: 30.0, overflow: "keep_edges" });
gate(#{ r: 5.0, overflow: "roll_past" });
