// Written for solidcorex. Apache-2.0.
// Variable-radius rounds (row PF6354), from Brett's user cases 40 (a pocket floor's loop of
// four edges, 4 -> 6 -> 4) and 41 (a half-cylinder's top arc, 2 -> 3 -> 2), and the SolidCraft
// peer's case-lab proposal for them (12-21). Plain values only: no user design is needed.
//
// A round with a radius law is SolidCraft's `type: variable` fillet: the radius `r0` at the end
// of the picked edge (or open tangent chain of edges) nearest the `start` point, `r1` at the
// other end and, with `stations` three or four, `r_mid` at `t_mid` and `r_mid2` at `t_mid2`, `t` the
// share of the run from the start. `law` linear is straight between the stations (with a
// crease at each inner station: case 41's "bump" is that crease, and it is what linear asks
// for); smooth is a cubic through them with Catmull-Rom slopes, C1 at every station. Two
// stations are straight either way. Both kernels are handed SolidCraft's B-spline of it
// (scx-lab's `law` module).
//
// `shape` picks the family:
//   edge      a top edge, 40 long, between faces meeting at `angle`. `side` convex: at 90 the
//             box 40 x 20 x 10 (case 41's box edge, R41c), else a block whose front face leans
//             to make the angle; concave: the inside edge of a step, the floor and a wall
//             meeting at `angle` (the air's angle). The law starts at x = 0.
//   arc       a half-cylinder (radius 10, height 10, x >= 0) and its top arc from (0, -10, 10)
//             (case 41). `split` on: the cylinder's seam lies at (10, 0) and parts its wall
//             and the arc in two (the design's two edges); off: the seam lies in the half
//             cut away, one edge. The law must not depend on where the edges are cut.
//   chain     a plate 40 x 40 x 10 with its two front upright edges rounded 5 first, then the
//             front top line and its two arcs as one tangent chain, the law along the chain's
//             length. `start_end` a starts it at x = 0, b at x = 40: the same law from the
//             other end, the same body mirrored (equal volumes). `chain_end` cut takes the
//             plate behind y = 5 away, so a face ends the chain at each end; runs_on keeps it,
//             so the top rim runs on past both ends, smooth.
//   loop_out  the four top edges of a box 80 x 80 x 16 (convex);
//   loop_in   the four floor edges of a 50 x 50 pocket 10 deep in it (concave, case 40).
//             The loop has sharp corners, so it is not a tangent chain. `loop_law` whole is
//             SolidCraft's round since its decision 103: one law once round the loop by
//             length, from the corner at (+, +) anticlockwise about +z, each edge taking its
//             part in one blend, so both rounds at a corner have the same radius there (but
//             at the start, where the law's end meets its start). per_edge gives every tangent
//             chain of the loop (each edge, where its corners are sharp) the whole law to
//             itself, corner to corner, from its own end nearest that corner, all in one blend
//             too: a law with like ends makes the four corners alike, one of unlike ends lets
//             two rounds of unlike radii meet at a corner, the larger trimming the smaller, which
//             leaves a step at the corner's upright edge: what was asked, so no warning. With
//             `corners` rounded the loop's corners are rounded 8 first, so the loop is one
//             closed tangent chain, given the law in one round from the vertex nearest the
//             start (SolidCraft itself gives a closed chain's picked edge alone). `corners`
//             opposite rounds only those at (-, +) and (+, -), so the loop is two chains of
//             three edges, a sharp corner at each end; per_edge only, the first chain's law
//             from the corner (+, +), the second's from (-, -).
//   corner3   three edges meeting at a corner of a 40 cube (`side` convex) or at the inside
//             corner where an octant 20 on a side is cut from it (concave), all rounded in one
//             blend, each with its own law, `r0` at its far end to its own radius at the
//             corner: `corner_radii` equal (3, 3, 3), or unequal (2, 3, 4).
//   boss      half a tapered boss flush with a plate's side, its foot rounded, then the same boss
//             drawn 10 longer and joined (row PF8516): the tool's wall is the cone the round
//             leaves, touching it along the whole rail. A clean check and a face count, no rails.
//   corner2   two of those three edges rounded by one radius `r0`, no law, the third left sharp,
//             the corner asked set back (row PF8521, user case 48). The sharp edge ends short of
//             the corner and the two rounds run into each other past it, bending one way.
//
// The gate (edge, arc, chain) is the rails, not a volume: the ball of radius r(s) touches each
// face at the foot of its centre, so each rail lies r(s) / tan(angle / 2) from the edge at the
// same s for any law (`expect` rails). On the arc, r in from the rim on the top and r down
// the wall at the same polar angle. Every rail edge found is sampled at 32 points inside it, its
// ends left out, and each sample may miss the law by 1e-5 mm plus that edge's own recorded
// accuracy. That checks the samples: it does not certify that the rails cover the whole edge
// on both faces.
//
// The full gate is asked only where every ball of the law touches both faces: the largest
// setback over every span, a smooth law's peaks between its stations included (`law_most`),
// stays within the shorter of the two faces beside the edge. Else the point is held to the
// clean check alone and its report says why (`reduced`).
//
// loop_out, loop_in and corner3 are clean checks and pin comparisons only. Neither proves
// the law at a corner. The volumes of the loops and of corner3's equal radii are held to
// integrals apart from both kernels, but in tests/variable_fillets.rs, not here.
//
// Every point's body is also checked clean.

describe("variable_fillets", "Variable-radius rounds (user cases 40 and 41): a straight edge at several angles, a half-cylinder's arc, a tangent chain, a box's top loop and a pocket's floor loop, three edges at a corner; linear and smooth laws. The rails are sampled against the law on edges, arcs and chains; loops and corners are clean checks and pin comparisons only");

let shape   = choice("shape", "edge", ["edge", "arc", "chain", "loop_out", "loop_in", "corner3", "boss", "corner2"]);
let side    = choice("side", "convex", ["convex", "concave"]);
let angle   = param("angle", 90.0, #{ min: 45.0, max: 135.0, unit: "deg" });
let law     = choice("law", "linear", ["linear", "smooth"]);
let stations = choice("stations", "three", ["two", "three", "four"]);
let t_mid   = param("t_mid", 0.5, #{ min: 0.05, max: 0.95, unit: "" });
let t_mid2  = param("t_mid2", 0.75, #{ min: 0.05, max: 0.95, unit: "" });
let r0      = param("r0", 2.0, #{ min: 0.0, max: 25.0, unit: "mm" });
let r_mid   = param("r_mid", 3.0, #{ min: 0.0, max: 25.0, unit: "mm" });
let r_mid2  = param("r_mid2", 2.5, #{ min: 0.0, max: 25.0, unit: "mm" });
let r1      = param("r1", 2.0, #{ min: 0.0, max: 25.0, unit: "mm" });
let split   = choice("split", "on", ["on", "off"]);
let start_end = choice("start_end", "a", ["a", "b"]);
let chain_end = choice("chain_end", "cut", ["cut", "runs_on"]);
let loop_law = choice("loop_law", "whole", ["whole", "per_edge"]);
let corners = choice("corners", "sharp", ["sharp", "rounded", "opposite"]);
let corner_radii = choice("corner_radii", "equal", ["equal", "unequal"]);

// The stations after t 0.
let rest = if stations == "two" {
    [[1.0, r1]]
} else if stations == "three" {
    [[t_mid, r_mid], [1.0, r1]]
} else {
    if t_mid2 <= t_mid {
        throw `t_mid2 ${t_mid2} is not past t_mid ${t_mid}`;
    }
    [[t_mid, r_mid], [t_mid2, r_mid2], [1.0, r1]]
};
let smooth = law == "smooth";

const Z = [0.0, 0.0, 1.0];
const X = [1.0, 0.0, 0.0];

// The law's largest radius, over every span.
let most = law_most(r0, rest, smooth);

// Holds the round `out` to the clean check, and to its rails where every setback of the law,
// at most `reach`, stays within `room`, the length of the shorter face beside the edge. A law
// that just reaches the face's far edge is not held to them.
fn held(out, reach, room, path, angle) {
    if reach < room {
        expect(out, #{ check: "clean", rails: #{ path: path, angle: angle, tol: 1e-5 } });
    } else {
        expect(out, #{
            check: "clean",
            reduced: `clean check only, no rails: the law's largest setback ${reach} mm does not stay within the ${room} mm of face beside the edge`,
        });
    }
}

// Why the loops and the corners have no gate of their own.
const COMPARED = "clean check and pin comparison only: no independent proof of the law at the corners";

if shape == "edge" {
    let c = cos_deg(angle);
    let s = sin_deg(angle);
    // the plane through the edge (y 0, z 10) whose normal (0, -s, -c) points out of the
    // material (convex) or into the air (concave), and a box on that side of it
    let o = [-1.0, 30.0 * c, 10.0 - 30.0 * s];
    let n = [0.0, -s, -c];
    let body = ();
    let picks = ();
    if side == "convex" {
        if angle == 90.0 {
            body = box(frame([0.0, 0.0, 0.0], Z, X), 40.0, 20.0, 10.0);
            picks = between(face(body, "+z"), face(body, "-y"));
        } else {
            let stock = box(frame([0.0, -20.0, 0.0], Z, X), 40.0, 40.0, 10.0);
            let cut = box(frame(o, n, X), 42.0, 60.0, 30.0);
            body = subtract(stock, cut);
            picks = between(face(stock, "+z"), face(cut, "-z"));
        }
    } else {
        let stock = box(frame([0.0, -20.0, 0.0], Z, X), 40.0, 40.0, 20.0);
        let above = box(frame([-1.0, -21.0, 10.0], Z, X), 42.0, 42.0, 11.0);
        let beyond = box(frame(o, n, X), 42.0, 60.0, 40.0);
        body = subtract(stock, intersect(above, beyond));
        picks = between(face(above, "-z"), face(beyond, "-z"));
    }
    expect(body, #{ check: "clean" });
    show(body);
    let out = round(body, picks, r0, #{ law: rest, smooth: smooth, start: [0.0, 0.0, 10.0] });
    // the setback r / tan(angle / 2), against the leaning face, 10 high and so 10 / sin(angle)
    // long down its slope (the top, or the floor, is 20 wide: never the shorter from 45 to 135)
    held(out, most * (1.0 + c) / s, min(20.0, 10.0 / s), [#{ line: [[0.0, 0.0, 10.0], [40.0, 0.0, 10.0]] }], angle);
    show(out);
} else if shape == "arc" {
    let fx = if split == "on" { 1.0 } else { -1.0 };
    let cyl = cylinder(frame([0.0, 0.0, 0.0], Z, [fx, 0.0, 0.0]), 10.0, 10.0);
    let body = subtract(cyl, box(frame([-20.0, -20.0, -1.0], Z, X), 20.0, 40.0, 12.0));
    expect(body, #{ check: "clean" });
    show(body);
    let out = round(body, between(face(cyl, "+z"), face(cyl, "side")), r0, #{ law: rest, smooth: smooth, start: [0.0, -10.0, 10.0] });
    // 10 of wall, and 10 of top to the axis
    held(out, most, 10.0, [#{ arc: [[0.0, 0.0, 10.0], Z, [0.0, -10.0, 10.0], 180.0] }], 90.0);
    show(out);
} else if shape == "chain" {
    let plate = box(frame([0.0, 0.0, 0.0], Z, X), 40.0, 40.0, 10.0);
    let body = round(plate, [
        meeting(plate, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        meeting(plate, [40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ], 5.0);
    if chain_end == "cut" {
        body = subtract(body, box(frame([-1.0, 5.0, -1.0], Z, X), 42.0, 40.0, 12.0));
    }
    expect(body, #{ check: "clean" });
    show(body);
    let path = if start_end == "a" {
        [
            #{ arc: [[5.0, 5.0, 10.0], Z, [0.0, 5.0, 10.0], 90.0] },
            #{ line: [[5.0, 0.0, 10.0], [35.0, 0.0, 10.0]] },
            #{ arc: [[35.0, 5.0, 10.0], Z, [35.0, 0.0, 10.0], 90.0] },
        ]
    } else {
        [
            #{ arc: [[35.0, 5.0, 10.0], [0.0, 0.0, -1.0], [40.0, 5.0, 10.0], 90.0] },
            #{ line: [[35.0, 0.0, 10.0], [5.0, 0.0, 10.0]] },
            #{ arc: [[5.0, 5.0, 10.0], [0.0, 0.0, -1.0], [5.0, 0.0, 10.0], 90.0] },
        ]
    };
    let start = if start_end == "a" { [0.0, 5.0, 10.0] } else { [40.0, 5.0, 10.0] };
    // the front top line and both arcs: the round faces carry the front face's origin
    let out = round(body, between(face(plate, "+z"), face(plate, "-y")), r0, #{ law: rest, smooth: smooth, start: start });
    // the arcs' radius 5 is the room on the top there, and with `cut` the top is 5 deep behind
    // the front line too; a larger ball that only the front line meets is left to the reduced
    // check
    held(out, most, 5.0, path, 90.0);
    show(out);
} else if shape == "loop_out" || shape == "loop_in" {
    let body = box(frame([-40.0, -40.0, -8.0], Z, X), 80.0, 80.0, 16.0);
    // the loop's plane and half-width, and the corner the law starts nearest
    let z = 8.0;
    let h = 40.0;
    if shape == "loop_in" {
        body = subtract(body, box(frame([-25.0, -25.0, -2.0], Z, X), 50.0, 50.0, 10.0));
        z = -2.0;
        h = 25.0;
    }
    let start = [h, h, z];
    let sides = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]];
    if corners == "opposite" && loop_law != "per_edge" {
        throw "corners opposite goes with loop_law per_edge";
    }
    if corners != "sharp" {
        let upright = [];
        for i in if corners == "rounded" { [0, 1, 2, 3] } else { [0, 2] } {
            let a = sides[i];
            let b = sides[(i + 1) % 4];
            upright.push(meeting(body, [a[0] * h, a[1] * h, 0.0], a, [b[0] * h, b[1] * h, 0.0], b));
        }
        body = round(body, upright, 8.0);
    }
    expect(body, #{ check: "clean" });
    show(body);
    let out = body;
    if corners == "rounded" {
        out = round(body, in_plane(body, [0.0, 0.0, z], Z), r0, #{ law: rest, smooth: smooth, start: start });
    } else if corners == "opposite" {
        // a chain on each side of the diagonal from (-, -) to (+, +), where both have their ends:
        // the planes stand off it, clear of them
        let rim = in_plane(body, [0.0, 0.0, z], Z);
        let picks = [
            on_side(rim, [1.0, -1.0, 0.0], [-1.0, 1.0, 0.0]),
            on_side(rim, [-1.0, 1.0, 0.0], [1.0, -1.0, 0.0]),
        ];
        out = round(body, picks, r0, #{ law: rest, smooth: smooth, start: start, each: [#{}, #{ start: [-h, -h, z] }] });
    } else {
        let picks = [];
        for a in sides {
            picks.push(meeting(body, [0.0, 0.0, z], Z, [a[0] * h, a[1] * h, 0.0], a));
        }
        let whole = loop_law == "whole";
        out = round(body, picks, r0, #{ law: rest, smooth: smooth, start: start, along: whole, each: !whole });
    }
    expect(out, #{ check: "clean", reduced: COMPARED });
    show(out);
} else if shape == "boss" {
    let plate = box(frame([-30.0, -30.0, 0.0], Z, X), 60.0, 60.0, 10.0);
    let behind = box(frame([-40.0, -40.0, -5.0], Z, X), 80.0, 40.0, 60.0);
    let foot = frame([0.0, 0.0, 6.0], Z, X);
    let stands = tapered(foot, disc([0.0, 0.0], 12.0), 20.0, 5.0);
    let body = subtract(union(plate, stands), behind);
    expect(body, #{ check: "clean" });
    show(body);
    let rounded = round(body, between(plate, stands), r0, #{ law: rest, smooth: smooth, start: [12.0, 0.0, 10.0] });
    expect(rounded, #{ check: "clean", reduced: COMPARED });
    show(rounded);
    let out = union(rounded, subtract(tapered(foot, disc([0.0, 0.0], 12.0), 30.0, 5.0), behind));
    // the plate's six, the boss's wall and top, the round in two at the law's station
    expect(out, #{ check: "clean", faces: 10, reduced: COMPARED });
    show(out);
} else if shape == "corner2" {
    let body = box(frame([0.0, 0.0, 0.0], Z, X), 40.0, 40.0, 40.0);
    expect(body, #{ check: "clean" });
    show(body);
    let top = [40.0, 40.0, 40.0];
    let picks = [meeting(body, top, Z, top, X), meeting(body, top, Z, top, [0.0, 1.0, 0.0])];
    let out = round(body, picks, r0, #{ corner: "setback" });
    expect(out, #{ check: "clean" });
    show(out);
} else {
    let body = box(frame([0.0, 0.0, 0.0], Z, X), 40.0, 40.0, 40.0);
    // the corner and the far end of each edge from it, along x, y and z
    let k = 40.0;
    if side == "concave" {
        body = subtract(body, box(frame([20.0, 20.0, 20.0], Z, X), 21.0, 21.0, 21.0));
        k = 20.0;
    }
    expect(body, #{ check: "clean" });
    show(body);
    let far = if side == "convex" { 0.0 } else { 40.0 };
    let at = if corner_radii == "equal" { [3.0, 3.0, 3.0] } else { [2.0, 3.0, 4.0] };
    let picks = [];
    let laws = [];
    for i in 0..3 {
        // the two planes through the corner the edge along axis i lies in
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 0.0];
        a[(i + 1) % 3] = 1.0;
        b[(i + 2) % 3] = 1.0;
        let start = [k, k, k];
        start[i] = far;
        picks.push(meeting(body, [a[0] * k, a[1] * k, a[2] * k], a, [b[0] * k, b[1] * k, b[2] * k], b));
        laws.push(#{ law: [[1.0, at[i]]], start: start });
    }
    let out = round(body, picks, r0, #{ law: rest, smooth: false, start: [k, k, k], each: laws });
    expect(out, #{ check: "clean", reduced: COMPARED });
    show(out);
}

// The straight edge: the law's stations and its shape.
sweep("edge_laws", #{
    stations: ["three", "four"],
    t_mid: [0.25, 0.5, 0.7],
    law: ["linear", "smooth"],
});

// Steep laws and a law closing to a point, on the box edge, the step's inside edge and the arc.
sweep("ratios", #{
    shape: ["edge", "arc"],
    side: ["convex", "concave"],
    stations: ["two"],
    r0: [1.0],
    r1: [1.0, 2.0, 5.0, 20.0],
});

// The angle at a straight edge.
sweep("angles", #{
    side: ["convex", "concave"],
    angle: [60.0, 90.0, 120.0],
});

// The points proposed for pinning (cases/variable_fillets.points holds the test points).
gate(#{});
gate(#{ shape: "arc" });
gate(#{ shape: "arc", law: "smooth" });
gate(#{ shape: "chain" });
gate(#{ shape: "chain", start_end: "b" });
gate(#{ shape: "loop_in", r0: 4.0, r_mid: 6.0, r1: 4.0 });
gate(#{ shape: "loop_in", stations: "two", r0: 4.0, r1: 6.0 });
gate(#{ shape: "loop_in", loop_law: "per_edge", r0: 4.0, r_mid: 6.0, r1: 4.0 });
gate(#{ shape: "loop_in", loop_law: "per_edge", stations: "two", r0: 4.0, r1: 6.0 });
gate(#{ shape: "corner3", corner_radii: "unequal" });
gate(#{ shape: "corner2" });
