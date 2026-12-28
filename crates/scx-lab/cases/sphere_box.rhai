// Written for solidcorex. Apache-2.0.
// A box standing out of the top of a sphere, united with it, and some of its edges rounded in one
// blend: the junction loop (the edges between faces from the sphere and faces from the box), the
// box's four upright edges, or both, or both and the box's four top edges. The cases
// sphere_box_fillet (the junction loop, the sphere's seam crossing it at chosen places) and
// sphere_box_corner (Brett's case-lab pick B, row PF5932: a square box's own edges rounded with the
// junction, mixed 3-round corners) merged into this one (Brett 12-20); each of their test points is
// a test point here (sphere_box.points).
//
// Old links to the two cases do not redirect (the viewer has no case aliases). Their points here:
//   sphere_box_fillet/P (every P: face_mid, face_near_corner, corner, clear, union_only,
//     small_square_corner, seam_in_turn_round, face_mid_prove, and each P_nurbs)
//                                     -> sphere_box/P, the same parameters, edges junction;
//   sphere_box_corner/junction, vertical, both, all, both_small
//                                     -> sphere_box/edges_junction, edges_vertical, edges_both,
//                                        edges_all, edges_both_small: w = d = the old w,
//                                        rise = the old top - 10, sink 2, fillet = the old r,
//                                        angle 0, poles vertical.
//
// The sphere's seam meeting a blend has caused bugs before. The sphere's poles lie on its frame's z
// axis and its seam is the meridian through its frame's x axis (+x here). Where the seam meets the
// junction loop is set by two parameters:
//   angle   the box's turn about the vertical axis, 0 to 359 degrees (anticlockwise seen from
//           above). At 0 the box is square to x and the seam crosses the middle of its +x face;
//           the seam runs exactly through a vertical corner edge at 360 - atan2(d, w) degrees,
//           and crosses the +x face 90% of the way from the middle to a corner at
//           360 - atan2(0.9 d, w) degrees (the test points `corner` and `face_near_corner`
//           write these out for the default sizes);
//   poles   `vertical`: the sphere's poles vertical, the top pole inside the box; `horizontal`:
//           poles on y, so the seam lies in the plane z = 0, below the junction loop at every
//           size allowed, and no pole is near the box (the test point `clear`).
//
// The sphere is centred on the origin, radius 10. The box is centred on the vertical axis:
// `w` along its own x, `d` along its own y, its top `rise` above the sphere's top, its bottom
// `sink` below the lowest point of the junction (the sphere's height under the box's corners),
// so the bottom face lies wholly inside the sphere. sphere_box_corner's box (w x w, top 15,
// 2 below the junction) is w = d, rise 5, sink 2 here (the `edges_*` test points).
//
// `blend` is what the one blend does to the picked edges: `round` (the default; radius `fillet`) or
// `chamfer` (Brett 12-20; equal distances `fillet`), or `none`: the union alone.
// `edges` picks what the one blend takes:
//   junction  the junction loop (the default);
//   vertical  the box's 4 upright edges (they end on the sphere);
//   both      the two together: where an upright edge meets the sphere, one convex round meets
//             two concave ones (a mixed corner of 3 rounds);
//   all       both, and the box's 4 top edges.
// The edges are found by where they lie, the box turned or not: an upright edge is the one
// bounding the box's faces in two neighbouring side planes, a top edge one bounding its top face.
//
// `fillet_top` (PF5895) rounds the box's four top edges, radius `top_fillet`, on the box alone
// before the union: the junction loop then meets the box's sides as before, and with the top
// rounds dipping below the sphere (`top_fillet` > `rise`) it crosses their cylinders too. It is a
// separate step from `edges` = all, which blends the top edges in the same blend as the rest, so
// the two are not taken together: with both on the case refuses (a script error naming them).

// `base` (PF6656) is what the box stands on: the sphere (the default), or `slab`, a 24 x 24 x 5
// block whose flat top is the floor, at z = 0: the box from 0.9 `sink` below it (inside the slab at
// every `sink`) to `rise` above it. There a mixed corner is a torus in closed form, on stored planes
// and on their NURBS images alike.

// `later` (PF8727) rounds one upright edge alone with that radius, in a second blend after the first
// (0: none). It ends at the top of the mitre of the junction's two rounds and runs on smoothly there
// into an edge not picked, so its round ends square at that vertex. A radius whose ball reaches both
// sides' junction rounds before that end is refused by both kernels.

describe("sphere_box", "Box standing out of a sphere's top, united; the junction loop, the box's upright edges, both, or every edge rounded in one blend; the sphere's seam crossing the loop at chosen places");

let w      = param("w", 6.0, #{ min: 1.0, max: 18.0, unit: "mm" });
let d      = param("d", 4.0, #{ min: 1.0, max: 18.0, unit: "mm" });
let rise   = param("rise", 3.0, #{ min: 0.2, max: 10.0, unit: "mm" });
let sink   = param("sink", 1.0, #{ min: 0.2, max: 5.0, unit: "mm" });
let angle  = param("angle", 0.0, #{ min: 0.0, max: 359.0, unit: "deg" });
let poles  = choice("poles", "vertical", ["vertical", "horizontal"]);
let blend  = choice("blend", "round", ["none", "round", "chamfer"]);
let edges  = choice("edges", "junction", ["junction", "vertical", "both", "all"]);
let fillet = param("fillet", 1.0, #{ min: 0.1, max: 4.0, unit: "mm" });
let fillet_top = choice("fillet_top", "off", ["off", "on"]);
let top_fillet = param("top_fillet", 0.5, #{ min: 0.1, max: 3.0, unit: "mm" });
let later  = param("later", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });
let base   = choice("base", "sphere", ["sphere", "slab"]);

const R = 10.0;

// The box's corners must stay well inside the sphere's outline seen from above.
let hd = sqrt(w * w + d * d) / 2.0;
if hd > 0.95 * R {
    throw `the box's half-diagonal ${hd} reaches past 0.95 of the sphere's radius`;
}
// The top edges rounded twice: before the union and again in the blend.
if fillet_top == "on" && blend != "none" && edges == "all" {
    throw `fillet_top rounds the box's top edges before the union and edges "all" rounds them in the blend: choose one`;
}

// The turn of the box about the vertical axis, so that the seam (+x) meets the loop where
// `angle` says.
let turn = angle;

let s = if base == "slab" {
    box(frame([-12.0, -12.0, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 24.0, 24.0, 5.0)
} else if poles == "horizontal" {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), R)
} else {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R)
};

let c = cos_deg(turn);
let sn = sin_deg(turn);
let bottom = if base == "slab" { -0.9 * sink } else { sqrt(R * R - hd * hd) - sink };
let top = if base == "slab" { rise } else { R + rise };
// The box's corner at its own (-w/2, -d/2), turned.
let ox = -0.5 * w * c + 0.5 * d * sn;
let oy = -0.5 * w * sn - 0.5 * d * c;
let b = box(frame([ox, oy, bottom], [0.0, 0.0, 1.0], [c, sn, 0.0]), w, d, top - bottom);
if fillet_top == "on" {
    // exactly half the narrower side leaves an edge along the middle of the top, or a point on a square
    // box; more has no room
    if 2.0 * top_fillet > (if w < d { w } else { d }) {
        throw `the top fillet ${top_fillet} is more than half the box's narrower side`;
    }
    b = round(b, in_plane(b, [0.0, 0.0, top], [0.0, 0.0, 1.0]), top_fillet);
}

let body = union(s, b);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    // the box's side planes, each a point on it and its outward normal, going round
    let sides = [
        [[0.5 * w * c, 0.5 * w * sn, 0.0], [c, sn, 0.0]],
        [[-0.5 * d * sn, 0.5 * d * c, 0.0], [-sn, c, 0.0]],
        [[-0.5 * w * c, -0.5 * w * sn, 0.0], [-c, -sn, 0.0]],
        [[0.5 * d * sn, -0.5 * d * c, 0.0], [sn, -c, 0.0]],
    ];
    let upright = [];
    for i in 0..4 {
        let a = sides[i];
        let n = sides[(i + 1) % 4];
        upright.push(meeting(body, a[0], a[1], n[0], n[1]));
    }
    let picks = if edges == "junction" {
        between(s, b)
    } else if edges == "vertical" {
        upright
    } else if edges == "both" {
        [between(s, b)] + upright
    } else {
        [between(s, b)] + upright + [in_plane(body, [0.0, 0.0, top], [0.0, 0.0, 1.0])]
    };
    let out = if blend == "chamfer" { chamfer(body, picks, fillet) } else { round(body, picks, fillet) };
    expect(out, #{ check: "clean" });
    show(out);
    if later > 0.0 {
        let corner = [0.5 * (w * c - d * sn), 0.5 * (w * sn + d * c), top - 0.5];
        let done = round(out, edges_at([corner]), later);
        expect(done, #{ check: "clean" });
        show(done);
    }
}

// Square and oblong boxes, barely out and well clear, the seam crossing the loop at several
// turns, the poles both ways.
sweep("grid", #{
    w: [2.0, 8.0, 14.0],
    d: [2.0, 8.0],
    rise: [0.5, 4.0],
    angle: [0.0, 30.0, 90.0],
    poles: ["vertical", "horizontal"],
    fillet: [0.5, 1.5],
});

// Oblong boxes nearly the sphere's width.
sweep("wide", #{
    w: [18.0],
    d: [1.0, 3.0],
    rise: [0.5, 4.0],
    angle: [0.0, 45.0, 90.0],
    poles: ["vertical", "horizontal"],
    fillet: [0.5],
});

// sphere_box_corner's grid (square boxes 6, 10 and 12 wide, rise 5, sink 2, every `edges`), the
// oblong boxes between them too.
sweep("edges", #{
    w: [6.0, 10.0, 12.0],
    d: [6.0, 10.0, 12.0],
    rise: [5.0],
    sink: [2.0],
    fillet: [1.0, 2.0, 3.0],
    edges: ["junction", "vertical", "both", "all"],
});

// sphere_box_corner's tall boxes (its top 12 and 20).
sweep("tall", #{
    w: [10.0],
    d: [10.0],
    rise: [2.0, 10.0],
    sink: [2.0],
    fillet: [0.5, 2.0],
    edges: ["both"],
});

// Turned boxes with several edges rounded (new with the merge), the seam crossing the loop
// mid-face and near a corner.
sweep("turned", #{
    angle: [30.0, 45.0, 329.03624346792645],
    poles: ["vertical", "horizontal"],
    fillet: [0.5, 1.0],
    edges: ["vertical", "both", "all"],
});

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ angle: 329.03624346792645 });
gate(#{ angle: 326.30993247402023 });
gate(#{ poles: "horizontal" });
gate(#{ w: 4.0, d: 4.0, angle: 315.0, fillet: 0.5 });
gate(#{ fillet_top: "on" });
gate(#{ later: 0.5 });
gate(#{ nurbs: "on" });
gate(#{ w: 10.0, d: 10.0, rise: 5.0, sink: 2.0, fillet: 3.0 });
gate(#{ w: 10.0, d: 10.0, rise: 5.0, sink: 2.0, fillet: 3.0, edges: "vertical" });
gate(#{ w: 10.0, d: 10.0, rise: 5.0, sink: 2.0, fillet: 3.0, edges: "both" });
gate(#{ w: 10.0, d: 10.0, rise: 5.0, sink: 2.0, fillet: 3.0, edges: "all" });
gate(#{ w: 6.0, d: 6.0, rise: 5.0, sink: 2.0, fillet: 1.0, edges: "both" });
// a turned square box with every edge rounded: the pin builds it with the poles horizontal, its
// volume moving with the turn and the poles (bug:pin-sphere-box-all-edges-volume-moves-with-seam)
gate(#{ w: 10.0, d: 10.0, rise: 5.0, sink: 2.0, fillet: 3.0, angle: 30.0, poles: "horizontal", edges: "all" });
// chamfers (Brett 12-20): the upright edges (both kernels at the closed form), the junction loop
// (PF6101; both at their own chamfer law's derived volume), the square box's upright edges (both
// at the closed form, the pin since c72e97cac7)
gate(#{ blend: "chamfer", edges: "vertical" });
gate(#{ blend: "chamfer" });
gate(#{ w: 10.0, d: 10.0, rise: 5.0, sink: 2.0, fillet: 3.0, blend: "chamfer", edges: "vertical" });
// the box on a flat floor (PF6656), its junction and upright edges rounded: with room, and with 4e-5
// left of each side between the uprights' rounds
gate(#{ base: "slab", w: 6.0, d: 6.0, rise: 8.0, edges: "both" });
gate(#{ base: "slab", w: 6.0, d: 6.0, rise: 8.0, edges: "both", fillet: 2.99998 });
