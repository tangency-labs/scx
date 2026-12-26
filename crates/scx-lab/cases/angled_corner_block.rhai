// Written for solidcorex. Apache-2.0.
// A 50 x 50 x 30 block with one vertical edge at the origin.
// That edge is blended (corner), the corner is cut back by two leaning planes, the edge the two
// planes meet in is blended (cut), and a vertical through hole is drilled at the corner; the two
// vertical edges where it breaks out through the block's sides or their blend are blended (side),
// then its upper rim (hole). From the SolidCraft design "Filleted Corner Block" (box, fillet,
// split and remove twice, fillet, cylinder cut), mirrored so that its corner is the origin; the
// defaults are that design.
//
// The two cut planes are walls of one tapered solid, `keep`, so one intersection makes both
// cuts. `keep` ends at the block's height and the box stands 1 taller, so every face the hole's
// upper rim can lie on (the cuts, their blend, the top) comes from `keep`, wherever the hole is.
//
// The cut: at the top the planes' lines leave the point (C, C), C = (25 + 6 sqrt 3) / 4, running
// 3 along one side per 1 towards it, so they meet the sides 4 C = 35.392 from the corner. The
// planes lean `cut_angle` from the vertical: t lower down each line has moved t tan(cut_angle)
// square to itself, and the point they meet in sqrt(10) / 4 of that along x and along y. The
// design's angle is asin(1 / sqrt 6) = 24.095 degrees (the edge between the planes then leans
// atan(1 / 2) = 26.565 degrees).
//
// `top` blends the cuts' two top edges at `top_size` before the edge between the cuts, whose
// smaller round then runs on along the mitre of those two (PF8694); `together` asks both
// rounds in one blend, after the hole.

describe("angled_corner_block", "Angled corner block: a block's corner blended, cut back by two leaning planes whose shared edge is blended, with a hole through the corner");

// in the order the steps run
let corner      = choice("corner", "round", ["none", "round", "chamfer"]);
let corner_size = param("corner_size", 15.0, #{ min: 0.5, max: 20.0, unit: "mm" });
let flat        = choice("flat", "none", ["none", "ridge", "one_plane"]);  // the corner's chamfer only
let cut_angle   = param("cut_angle", 24.094842552110705, #{ min: 5.0, max: 45.0, unit: "deg" });
let top         = choice("top", "none", ["none", "round", "chamfer"]);  // the cuts' top edges, before cut
let top_size    = param("top_size", 8.0, #{ min: 0.5, max: 10.0, unit: "mm" });
let together    = choice("together", "no", ["no", "yes"]);  // top and cut, both rounds, in one blend
let cut         = choice("cut", "round", ["none", "round", "chamfer"]);
let cut_size    = param("cut_size", 15.0, #{ min: 0.5, max: 20.0, unit: "mm" });
let hole_d      = param("hole_d", 18.0, #{ min: 2.0, max: 30.0, unit: "mm" });
let hole_pos    = param("hole_pos", 0.0, #{ min: 0.0, max: 25.0, unit: "mm" });  // in from both sides
let side        = choice("side", "none", ["none", "round", "chamfer"]);
let side_size   = param("side_size", 2.0, #{ min: 0.1, max: 5.0, unit: "mm" });
let hole        = choice("hole", "none", ["none", "round", "chamfer"]);
let hole_size   = param("hole_size", 1.0, #{ min: 0.1, max: 5.0, unit: "mm" });

let blend = |how, body, edges, size| if how == "round" { round(body, edges, size) } else { chamfer(body, edges, size) };

let up = [0.0, 0.0, 1.0];
let height = 30.0;
let block = box(frame([0.0, 0.0, 0.0], up), 50.0, 50.0, height + 1.0);
let body = block;
if corner != "none" {
    body = blend.call(corner, body, between(face(block, "-x"), face(block, "-y")), corner_size);
}

// Both edges of the corner's chamfer (`corner` "chamfer", else not used) chamfered at its size `c`
// again, which together is wider than the flat, c sqrt 2 (PF8849): "ridge" leaves each standing alone,
// the two meeting in a ridge, as the pin does whatever is asked; "one_plane" puts one plane in the
// flat's place, 2 c back along each side. Off the block's section the ridge takes, past the flat's
// c^2 / 2, two triangles of c^2 / (2 sqrt 2) less the one they share, (2 c - c sqrt 2) wide with its
// sides at 22.5 degrees; the plane takes (2 c)^2 / 2 in all.
if flat != "none" && corner == "chamfer" {
    let c = corner_size;
    let across = [-1.0, -1.0, 0.0];
    let edges = [meeting(body, [0.0, c, 0.0], [-1.0, 0.0, 0.0], [0.0, c, 0.0], across),
                 meeting(body, [c, 0.0, 0.0], [0.0, -1.0, 0.0], [c, 0.0, 0.0], across)];
    body = chamfer(body, edges, c, #{ one_plane: flat == "one_plane" });
    let twice = 2.0 * c - c * sqrt(2.0);
    let off = if flat == "one_plane" { 2.0 * c * c } else {
        c * c / 2.0 + c * c / sqrt(2.0) - twice * twice * (sqrt(2.0) - 1.0) / 4.0
    };
    expect(body, #{ check: "clean", faces: if flat == "one_plane" { 7 } else { 8 }, volume: [(2500.0 - off) * (height + 1.0), 0.000001] });
    show(body);
}

// `keep`'s section 1 below the block: (q, q) where the cut planes meet, the rest far outside
let c = (25.0 + 6.0 * sqrt(3.0)) / 4.0;
let lean = sin_deg(cut_angle) / cos_deg(cut_angle);
let q = c - (height + 1.0) * lean * sqrt(10.0) / 4.0;
let far = 300.0;
let keep = tapered(frame([0.0, 0.0, -1.0], up),
    polygon([[q, q], [q + 3.0 * far, q - far], [q + 3.0 * far, q + 3.0 * far], [q - far, q + 3.0 * far]]),
    height + 1.0, cut_angle);
body = intersect(body, keep);
// the planes' outward normals: (-1, -3) and (-3, -1) in plan, leaning up by cut_angle
let on = [c, c, height];
let nz = sqrt(10.0) * lean;
let wall_edge = meeting(keep, on, [-1.0, -3.0, nz], on, [-3.0, -1.0, nz]);
let edges = [wall_edge];
let one_blend = together == "yes" && top == "round" && cut == "round";
if top != "none" && !one_blend {
    // the cuts' top edges blended first; the cut's blend then runs on along the mitre they
    // leave above the planes' edge, picked at its middle (PF8694)
    body = blend.call(top, body, [meeting(keep, on, [-1.0, -3.0, nz], on, up), meeting(keep, on, [-3.0, -1.0, nz], on, up)], top_size);
    // from the corner, `side` along x and along y and `down`, to the mitre's middle
    let half = (90.0 - cut_angle) / 2.0;
    let back = top_size * sin_deg(half) / cos_deg(half);
    let side = 0.0;
    let down = 0.0;
    if top == "round" {
        // the balls' centre is `back` in from the edge and `top_size` down; the mitre's middle
        // is halfway between the wall's normal and the vertical
        side = back - top_size * sin_deg(half);
        down = top_size - top_size * cos_deg(half);
    } else {
        // the middle of the feet, the size along the top and the size down the wall
        side = top_size * (1.0 - sin_deg(cut_angle)) / 2.0;
        down = top_size * cos_deg(cut_angle) / 2.0;
    }
    let s = side * sqrt(10.0) / 4.0;
    edges = [wall_edge, edges_at([[c + s, c + s, height - down]])];
}
let drill = cylinder(frame([hole_pos, hole_pos, -1.0], up), hole_d / 2.0, height + 2.0);
if one_blend {
    // the wall's edge alone is picked: its round runs on along the mitre by itself. The hole
    // is drilled first, so that the rounds are the last operation, whose input `nurbs` converts
    let rim = [meeting(keep, on, [-1.0, -3.0, nz], on, up), meeting(keep, on, [-3.0, -1.0, nz], on, up)];
    body = round(subtract(body, drill), [rim[0], rim[1], wall_edge], [top_size, top_size, cut_size]);
} else {
    if cut != "none" {
        body = blend.call(cut, body, edges, cut_size);
    }
    body = subtract(body, drill);
}
if side != "none" {
    // the corner's blend descends from both sides, so its edges on the hole are in both picks
    body = blend.call(side, body, [between(face(block, "-x"), drill), between(face(block, "-y"), drill)], side_size);
}
if hole != "none" {
    body = blend.call(hole, body, between(keep, drill), hole_size);
}
expect(body, #{ check: "clean" });
show(body);

// corner_size 10: a corner chamfered 15 is cut back past the default hole, which then has no rim
sweep("features", #{ corner_size: [10.0], corner: ["none", "round", "chamfer"], cut: ["none", "round", "chamfer"], hole: ["none", "round", "chamfer"], cut_size: [5.0, 15.0] });
sweep("flat", #{ corner: ["chamfer"], corner_size: [0.5, 5.0, 15.0, 20.0], flat: ["ridge", "one_plane"], cut: ["none"] });
sweep("hole", #{ hole_d: [6.0, 18.0], hole_pos: [0.0, 5.0, 10.0, 20.0], hole: ["none", "round", "chamfer"] });
sweep("side", #{ side: ["round", "chamfer"], side_size: [0.5, 1.0, 2.0], hole: ["none", "round", "chamfer"], corner_size: [10.0, 15.0] });
sweep("angle", #{ cut_angle: [10.0, 24.094842552110705, 35.0, 45.0], cut: ["none", "round", "chamfer"], cut_size: [5.0, 15.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ corner: "none", cut: "none" });
gate(#{ hole: "round" });
gate(#{ side: "round" });
gate(#{ side: "round", hole: "round" });
gate(#{ side: "chamfer" });
gate(#{ hole_pos: 20.0, hole: "chamfer" });
