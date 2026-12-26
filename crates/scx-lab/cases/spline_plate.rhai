// Written for solidcorex. Apache-2.0.
// A plate 40 by 20 and 10 thick with one side a fitted spline, the top edge of that side
// rounded, and the outline of the flat top that is left pulled up by 10 and joined.
// - `side`: the spline from (40, 20) back to (0, 20) through (80/3, 30), (40/3, 30) (`arch`) or
//   (80/3, 10), (40/3, 30) (`s`). The side is not square to the end walls, so the round's
//   contact line on the top runs on straight past an end of the spline until it meets the end
//   wall: past both ends on `arch`, past one on `s`.
// - `round`: a constant radius, a constant chord or a curvature-continuous round of `size`.
// - `sides` both: the front is the same spline moved down by 20, and rounded too.
// - `tool`: `joined`, the outline's extrusion joined to the plate; `alone`, the extrusion;
//   `none`, the rounded plate.
// - `end`: with no tool, edges of the end wall x = 40 rounded too, by `end_size`: its `top` edge,
//   or the `chain`, the top edge with the end arc of the side's round and the upright under it.
//
// Expected, from geometry alone. The body has one face for each side drawn, for the two caps
// and for each round: the straight end of a contact line is a stretch of one edge, so the wall
// over it is one smooth face, without a line down it where nothing bends. The plate has 6 faces
// and a round one more: 7 (8 with both). The tool has 6. Joined on the flat top, the plate's
// top goes, the tool's bottom goes, and each end wall goes on up as one face with the tool's
// (both lie in x = 0 or x = 40), as does a front that is not rounded: 7 + 6 - 2 - 3 = 8, and with
// both sides rounded 8 + 6 - 2 - 2 = 10.
//
// The volumes integrate the outline moved in by o along its normal, run on straight past the
// spline's ends (Gauss, 24 points a piece); at depth d under the top a ball of radius r moves it
// by o = r - sqrt(r^2 - (r - d)^2). A chord c is the ball r = c / sqrt 2 (the faces meet square).
// The curvature round's flat top is the ball's. Its own volume is not derived here: a section of
// equal area does not sweep an equal volume along a curved side.
//   side  sides  r   flat top        rounded plate    joined
//   arch  one    1   1050.142795481  10965.629909903  21467.057864709
//   arch  one    2   1002.267280133  10935.084632829  20957.757434157
//   arch  one    3    953.951808935  10884.021182410  20423.539271760
//   arch  both   2    611.133745545   7918.939315290  14030.276770737
//   s     one    1    740.681763944   7987.270224509  15394.087863951
//   s     one    2    681.361430299   7949.080748620  14762.695051609
//   s     one    3    622.033658469   7885.430774838  14105.767359523
//   s     both   2    562.722860598   7898.161497239  13525.390103217
//   arch  one    chord 2  1030.365483313  10955.458799027  21259.113632154
//   s     one    chord 2   716.110957975   7974.540429486  15135.650009232
//
// The end of the `arch` rounded too (row PF7913). `top`: at each height the side moved in by its
// round, cut at 40 - o of the end's. `chain` at the side's radius: the upright's corner rounded
// first, then the outline moved in; narrower: the farthest a ball of the end's round reaches,
// its centre a quarter turn of 2 - r about the centre curve of the side's. One face more for
// `top`, three for `chain`.
//   end    1               1.9             2
//   top    10931.104571    10920.267388    10918.619372
//   chain                  10919.541919    10917.831527
//
// Known: PF7546 (the NURBS form's join keeps faces the plain one does not). At size 3 on `s`
// solidcore gives the straight end of the contact line a face of its own, 9 faces for 8. The join
// on a curvature round, whose flat top touches the round with equal curvature, builds since PF7660.

describe("spline_plate", "A plate with a spline side, its top edge rounded, the flat top's outline pulled up and joined");

let side  = choice("side", "arch", ["arch", "s"]);
let kind  = choice("round", "constant", ["constant", "chord", "curvature"]);
let size  = param("size", 2.0, #{ min: 0.1, max: 4.0, unit: "mm" });
let sides = choice("sides", "one", ["one", "both"]);
let tool  = choice("tool", "joined", ["joined", "alone", "none"]);
let end   = choice("end", "sharp", ["sharp", "top", "chain"]);
let end_size = param("end_size", 2.0, #{ min: 0.1, max: 4.0, unit: "mm" });

let a = 40.0 / 3.0;
let b = 80.0 / 3.0;
let low = if side == "arch" { 30.0 } else { 10.0 };
let back = [[b, low], [a, 30.0]];
let front = if sides == "both" { [[a, 10.0], [b, low - 20.0]] } else { [] };
let outline = spline_sides([[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], [0.0, 20.0]], [front, [], back, []]);
let up = [0.0, 0.0, 1.0];
let plate = extruded(frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]), outline, 10.0);

// the back's top edge is the one wholly past y = 5, the front's the one wholly before y = 15
let top = in_plane(plate, [0.0, 0.0, 10.0], up);
let edges = [on_side(top, [0.0, 5.0, 10.0], [0.0, 1.0, 0.0])];
if sides == "both" {
    edges.push(on_side(top, [0.0, 15.0, 10.0], [0.0, -1.0, 0.0]));
}
let rounded = if kind == "constant" {
    round(plate, edges, size)
} else if kind == "chord" {
    chord_round(plate, edges, size)
} else {
    curvature_round(plate, edges, size)
};
if tool == "none" && end != "sharp" {
    let wall = in_plane(rounded, [40.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let picked = [on_side(wall, [40.0, 0.0, 9.0], up)];
    if end == "chain" {
        picked.push(on_side(wall, [40.0, 15.0, 0.0], [0.0, 1.0, 0.0]));
    }
    let out = round(rounded, picked, end_size);
    let sides_drawn = if sides == "both" { 8 } else { 7 };
    expect(out, #{ check: "clean", faces: sides_drawn + if end == "chain" { 3 } else { 1 } });
    show(out);
} else if tool == "none" {
    expect(rounded, #{ check: "clean", faces: if sides == "both" { 8 } else { 7 } });
    show(rounded);
} else {
    let raised = raised(rounded, [0.0, 0.0, 10.0], up, 10.0);
    if tool == "alone" {
        expect(raised, #{ check: "clean", faces: 6 });
        show(raised);
    } else {
        let out = union(rounded, raised);
        expect(out, #{ check: "clean", faces: if sides == "both" { 10 } else { 8 } });
        show(out);
    }
}

sweep("size", #{ side: ["arch", "s"], round: ["constant", "chord", "curvature"], size: [1.0, 2.0, 3.0] });
sweep("both", #{ side: ["arch", "s"], round: ["constant", "chord", "curvature"], sides: ["both"], tool: ["none", "alone", "joined"] });
sweep("end", #{ tool: ["none"], end: ["top", "chain"], end_size: [1.0, 1.9, 2.0] });
