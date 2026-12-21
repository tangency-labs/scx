// Written for solidcorex. Apache-2.0.
// Two 20 mm cubes on the corner (0, 0, 0), the second turned about its centre (10, 10, 10) and
// the two joined. The turn is two 45 degree turns composed: its matrix is
// [[1/2, -1/sqrt2, 1/2], [1/2, 1/sqrt2, 1/2], [-1/sqrt2, 0, 1/sqrt2]], a turn of
// acos((sqrt2 - 1/2) / 2) = 62.79942961983808 degrees about (-1/2, 1/2 + 1/sqrt2, 1/2 + 1/sqrt2)
// (normalised). It is built here from that matrix, then turned a further `off` degrees about
// the same axis: at off 0 the turned cube's edges cross the fixed cube's edges at 10 points
// exactly (each a vertex of 8 edges: 4 cube-edge halves and 4 crossing edges); the second
// cube's corners all lie outside the first. An angle typed to 4 decimals (62.7994, off
// -2.96e-5) keeps 6 crossings exact and misses the other 4 by 2.373e-6 mm.
//
// `edges` picks what is rounded or chamfered: `concave` (the default) the 20 crossing edges,
// between faces of the two cubes, each an inside corner (`between(a, b)`; `concave(body)` picks
// the same 20); `convex` the other 44, the cubes' own edges (all 24 of them lie on the join
// whole, 480 mm: no cube edge enters the other cube, each crossed one is split there into
// 2 or 3), each a 90 degree outside corner; `both` all 64 (PF5994).
//
// Expected: the join is 40 faces, 64 edges and 26 vertices (below); its volume is
// 64000/3 - 8000 sqrt2 = 10019.624834349 at off 0 (the cubes' common part clipped exactly;
// tests/picks.rs), and changes only at second order in `off` (the turn is symmetric about off
// 0). The blended volume is continuous in `off`, the off 0 value its reference (the pin
// refuses every blend here: the corners where 4 rounds meet). scx: the round builds at off 0
// (180 faces, PF5995); at |off| 1e-6 to 2.96e-5 it is built but its check refuses InnerPoles
// on the 4 near-miss edges (PF5992); at 1e-4 it builds (PF5999: the join merges each near-miss
// pair into one vertex off the edges' lines, and the setback sections stand on the lines); at
// 1e-3 it is refused (blend_unrolled, PF6000).
// Convex, at off 0, s 1: scx's round builds, nurbs off (220 faces: 40 planes, 44 cylinders,
// 16 spheres at the cubes' corners, 120 NURBS patches at the crossings; volume 9915.13995, so
// 104.485 taken off against 100.330 for the two cubes rounded apart, 48 edges' ends at corners:
// 4.155 more over the 10 crossings, a mean of 0.415 each, of two classes: 8 where the edges'
// directions meet at |dot| 1/2, 10 (sqrt2 - 1) from each edge's middle, and 2 square
// crossings at the edges' middles; neither class's share is derived, a local section check per
// class is owed on PF6111); NURBS on it refuses
// blend_via_setback; its chamfer refuses blend_corner; the pin refuses both
// (CornerUnsupported). Both, at off 0, s 1: scx refuses the round (blend_setback_fill, NURBS on
// blend_via_setback) and the chamfer (blend_corner); the pin refuses them (NotSolidBecause,
// BlendFailed).
// Known: PF5992 (a near-miss crossing, off -2.96e-5: the blend built but the check refuses
// InnerPoles), PF5993 (the chamfer at the crossings, inside or outside: both kernels refuse),
// PF5994 (all 64 edges, `edges` both: both refuse), PF5995 (180 faces for 20 rounds).

describe("two_rotated_boxes", "Two cubes, one turned by two composed 45 degree turns so that edges cross edges, joined; the crossing edges blended");

let off   = param("off", 0.0, #{ min: -0.001, max: 0.001, unit: "deg" });
let s     = param("s", 1.0, #{ min: 0.25, max: 2.0, unit: "mm" });
let blend = choice("blend", "none", ["none", "round", "chamfer"]);
let edges = choice("edges", "concave", ["concave", "convex", "both"]);

let r = sqrt(0.5);
// the axis, normalised
let k0 = -0.5;
let k1 = 0.5 + r;
let kn = sqrt(k0 * k0 + 2.0 * k1 * k1);
let kx = k0 / kn;
let ky = k1 / kn;
let kz = k1 / kn;
let co = cos_deg(off);
let si = sin_deg(off);
// v turned `off` about the axis (Rodrigues); exact at off 0 (cos 1, sin 0)
fn turn(v, kx, ky, kz, co, si) {
    let kv = kx * v[0] + ky * v[1] + kz * v[2];
    [
        v[0] * co + (ky * v[2] - kz * v[1]) * si + kx * kv * (1.0 - co),
        v[1] * co + (kz * v[0] - kx * v[2]) * si + ky * kv * (1.0 - co),
        v[2] * co + (kx * v[1] - ky * v[0]) * si + kz * kv * (1.0 - co),
    ]
}
// the matrix's x and z columns, and its image of the corner's offset from the centre, -10 (1, 1, 1)
let ex = turn([0.5, 0.5, -r], kx, ky, kz, co, si);
let ez = turn([0.5, 0.5, r], kx, ky, kz, co, si);
let d  = turn([-10.0 * (1.0 - r), -10.0 * (1.0 + r), 0.0], kx, ky, kz, co, si);

let a = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 20.0, 20.0, 20.0);
let b = box(frame([10.0 + d[0], 10.0 + d[1], 10.0 + d[2]], ez, ex), 20.0, 20.0, 20.0);
let body = union(a, b);
// Turned off 0, 4 crossings miss by 0.0802 |off| mm (2.373e-6 at 2.96e-5): at |off| 1e-4
// (8e-6 mm) both kernels close them within tolerance, 40 / 64 / 26; at 1e-3 (8e-5 mm) each
// becomes two vertices (an edge through the other cube's two faces beside its edge) and the
// face pinched at it becomes one: 40 - 8 faces, 26 + 4 vertices, 64 - 4 edges.
if off * off <= 1e-8 {
    expect(body, #{ check: "clean", faces: 40, edges: 64, vertices: 26 });
} else if off * off >= 1e-6 {
    expect(body, #{ check: "clean", faces: 32, edges: 60, vertices: 30 });
} else {
    expect(body, #{ check: "clean" });
}
show(body);

if blend != "none" {
    // concave: the crossing edges, between the two cubes' faces; convex: the cubes' own
    // edges; both: every edge
    let sel = if edges == "concave" {
        between(a, b)
    } else if edges == "convex" {
        convex(body)
    } else {
        [convex(body), concave(body)]
    };
    let out = if blend == "round" { round(body, sel, s) } else { chamfer(body, sel, s) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("off", #{ off: [0.0, 1e-6, -1e-6, 1e-5, -1e-5, 2.96e-5, -2.96e-5, 1e-4, -1e-4, 1e-3, -1e-3], blend: ["none", "round"] });
sweep("size", #{ s: [0.25, 0.5, 1.0, 2.0], blend: ["round", "chamfer"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ off: -2.96e-5 });
gate(#{ off: 1e-3 });
gate(#{ blend: "round" });
gate(#{ blend: "round", s: 0.5 });
gate(#{ blend: "round", off: 1e-6 });
gate(#{ blend: "round", off: -2.96e-5 });
gate(#{ blend: "round", off: 1e-4 });
gate(#{ blend: "round", off: 1e-3 });
gate(#{ blend: "chamfer" });
gate(#{ blend: "round", edges: "convex" });
gate(#{ blend: "chamfer", edges: "convex" });
gate(#{ blend: "round", edges: "both" });
gate(#{ blend: "chamfer", edges: "both" });
