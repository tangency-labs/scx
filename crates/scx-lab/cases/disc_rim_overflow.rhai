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
// A second bite (turn2) takes the same volume again where the two do not meet.
// Row PF8550: where the bites' circles cross just inside the rim (R 50, b 10: turn2 from 22.957, where
// they meet on it, to 23.074, where they touch) a sliver of the disc is left between them, a second body.
// The disc is a tall cylinder cut by a box, so the top face comes from the box: between(cyl, top)
// is the top rim alone (the bottom rim is the cylinder's own edge).

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point, r 22, is gated beside it: solidcore refuses it since 0b976da3bc.
describe("disc_rim_overflow", "Disc's top rim rounded past its thickness (overflow), with a through bite on the rim");

let R    = param("R", 50.0, #{ min: 20.0, max: 80.0, unit: "mm" });
let h    = param("h", 20.0, #{ min: 5.0, max: 40.0, unit: "mm" });
let b    = param("b", 10.0, #{ min: 0.0, max: 20.0, unit: "mm" });      // 0: no bite
let at   = param("at", -8.34, #{ min: -180.0, max: 180.0, unit: "deg" });
let turn2 = param("turn2", 0.0, #{ min: 0.0, max: 180.0, unit: "deg" }); // a second bite this far round from the first; 0: none
let r    = param("r", 15.0, #{ min: 0.5, max: 40.0, unit: "mm" });
let overflow = choice("overflow", "keep_edges", ["roll_past", "keep_edges"]);
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let cyl = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), R, 2.0 * h);
let top = box(frame([-2.0 * R, -2.0 * R, -1.0], [0.0, 0.0, 1.0]), 4.0 * R, 4.0 * R, h + 1.0);
let disc = intersect(cyl, top);
let body = if b > 0.0 {
    let bite = cylinder(frame([R * cos_deg(at), R * sin_deg(at), -1.0], [0.0, 0.0, 1.0]), b, h + 2.0);
    subtract(disc, bite)
} else { disc };
// PF7105: a second bite, its own run of the rim between the two on either side.
let two = b > 0.0 && turn2 > 0.0;
let body = if two {
    let on = at + turn2;
    subtract(body, cylinder(frame([R * cos_deg(on), R * sin_deg(on), -1.0], [0.0, 0.0, 1.0]), b, h + 2.0))
} else { body };
expect(body, #{ check: "clean" });
show(body);
// How far apart the bites stand, and how deep the sliver between them is where their circles cross.
let between = 2.0 * R * sin_deg(turn2 / 2.0);
let apart = between >= 2.0 * b;
let deep = if two && !apart { R - R * cos_deg(turn2 / 2.0) - sqrt(b * b - between * between / 4.0) } else { 0.0 };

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
    // With two bites (row PF7105) the wall and the bottom rim are in two; so is the blend, by
    // each bite, unless its top rail passes inside both (r > b): then it is one face.
    // A blend of the bite's own size (row PF8629) has its top rail touch the bite's edge in one
    // point: the seam and the top's piece of that edge are gone.
    if b > 0.0 && r < h && !two && r != b { expect(out, #{ faces: 5, edges: 9, vertices: 6 }); }
    if b > 0.0 && r < h && !two && r == b { expect(out, #{ faces: 5, edges: 8, vertices: 5 }); }
    if two && apart && r < h && r > b { expect(out, #{ faces: 7, edges: 15, vertices: 10 }); }
    if two && apart && r < h && r == b { expect(out, #{ faces: 8, edges: 16, vertices: 10 }); }
    if two && apart && r < b { expect(out, #{ faces: 8, edges: 18, vertices: 12 }); }
    // A sliver (row PF8550) is a body of its own; a blend wider than it is deep takes its top whole.
    if deep > 0.0 && r > deep && r <= b && r < h { expect(out, #{ faces: 11, edges: 21, vertices: 14 }); }
    // Bites that overlap (row PF8692) are one opening: the wall, the bottom rim and a blend wider
    // than they are deep are whole again. Such a blend over a sliver (row PF8693) leaves the same
    // bodies' faces: a bottom, a wall, the blend and a face of each bite.
    if two && !apart && deep < 0.0 && r < h && r > b { expect(out, #{ faces: 6 }); }
    if deep > 0.0 && r < h && r > b { expect(out, #{ faces: 11 }); }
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
