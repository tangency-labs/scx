// Written for solidcorex. Apache-2.0.
// A shallow flared dish: a loft through four level squares on guide rails up its corners, its
// middle starting level (PF7396).
//
// The squares are centred on the z axis at heights z(k) = rise (k/3)^3, k = 0..3, the first
// 10 mm half-side; each corner stands 10 mm from the corner below, so the loft's parameter is
// 0, 1/3, 2/3, 1 and its middle rises as rise v^3: at the first section it stands still, and
// the loft has no direction of its own there. The sections' planes say which way they face,
// and the next section which way up.
//
//   rise   the last square's height (mm). At 0.5 and 0.9 scx found no direction at the first
//          section and refused the loft; at 5 it built.
//   rails  how many corners have a rail, a polyline through that corner of every section, in
//          the order (-,-), (+,+), (+,-), (-,+). solidcore refuses one and two.
//   wires  how a section is drawn: pieces, its four sides; nurbs, one NURBS curve round it.
//   down   on: the sections given last to first, so the middle stands still at the last one.
//   top, bot  the radius of a round on the edges of the last square and of the first, in that
//          order, 0 for none (as in concave_square_loft; PF8142).
//
// Truth with four rails: a station is a square on a level plane with its corners on the rails,
// so the solid is three frustums stacked,
//   V = sum over k of dz (A(k) + A(k+1) + sqrt(A(k) A(k+1))) / 3, A = (2 h)^2:
// 1320.001268 at rise 0.5, 2375.066214 at 0.9, 12965.669411 at 5. The rails are polylines that turn at
// the two rims between the frustums, and so do the walls, each cut into three faces there (PF10626;
// one smooth wall before, 2.50 mm3 off at rise 0.5). solidcore keeps one smooth wall a side, which
// rounds the rims within the loft's tolerance (1e-4 of its size, some 9e-3 mm): 2.19 mm3 off.
//
// Rounds, truth: between plane walls a level section stays a square, 2 w(z) wide, w the wall's
// profile with its rounds, so what they take off is the integral of 4 (wall^2 - w^2) over z:
//   rise 5    top 0.5 (28 degrees)      159.145458     bot 1 (178.5 degrees)  0.0000599
//   rise 0.5  top 0.1 (2.85 degrees)     88.367952   (solidcore refuses, bug:round-on-a-knife-edge-refused)
//
// Counts: each side makes three walls and two caps close them, 14 faces, 28 edges, however a
// section is drawn: one nurbs curve round it is cut at the square's corners (solidcore 6 and 12).
// At a low rise a rim whose rails turn by an angle a runs smooth where 10 a / 8, about what a smooth
// curve through it would leave the 10 mm either side by, is within the loft's tolerance (1e-4 of the
// size of the rails' box): four walls and eight edges fewer for each. On four rails both
// rims do up to a rise of 0.158, the first alone up to 0.317. The volume is then the frustums' within that
// tolerance over the walls, which run all but level.

describe("dish_loft_rails", "Shallow dish lofted through four level squares on corner rails, its middle starting level");

let rise  = param("rise", 0.5, #{ min: 0.05, max: 12.0, unit: "mm" });
let rails = param("rails", 4.0, #{ min: 1.0, max: 4.0 });
let wires = choice("wires", "pieces", ["pieces", "nurbs"]);
let down  = choice("down", "off", ["off", "on"]);
let top   = param("top", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });
let bot   = param("bot", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let ahead = [1.0, 0.0, 0.0];
let z = [];
let h = [10.0];
for k in 0..4 {
    let v = k / 3.0;
    z.push(rise * v * v * v);
    if k > 0 {
        let dz = z[k] - z[k - 1];
        h.push(h[k - 1] + sqrt((100.0 - dz * dz) / 2.0));
    }
}

let frames = [];
let squares = [];
let corners = [[-1.0, -1.0], [1.0, 1.0], [1.0, -1.0], [-1.0, 1.0]];
let guides = [];
for c in 0..4 {
    if c < rails { guides.push([]); }
}
for i in 0..4 {
    let k = if down == "on" { 3 - i } else { i };
    let s = h[k];
    frames.push(frame([0.0, 0.0, z[k]], up, ahead));
    squares.push(polygon([[-s, -s], [s, -s], [s, s], [-s, s]]));
    for c in 0..guides.len() {
        guides[c].push([corners[c][0] * s, corners[c][1] * s, z[k]]);
    }
}

let body = rail_loft(frames, squares, guides, #{ wires: wires });
expect(body, #{ check: "clean" });
let wide = h[3] * 2.0 * sqrt(2.0);
if rails < 2.0 { wide = (h[3] - h[0]) * sqrt(2.0); }
let tol = 0.0001 * sqrt(wide * wide + rise * rise);
let cut = 0;
for k in 0..2 {
    let turn = asin((z[k + 2] - z[k + 1]) / 10.0) - asin((z[k + 1] - z[k]) / 10.0);
    if 10.0 * turn / 8.0 > tol { cut += 1; }
}
expect(body, #{ faces: 6 + 4 * cut, edges: 12 + 8 * cut });
let v = 0.0;
for k in 0..3 {
    let a = 4.0 * h[k] * h[k];
    let b = 4.0 * h[k + 1] * h[k + 1];
    v += (z[k + 1] - z[k]) * (a + b + 4.0 * h[k] * h[k + 1]) / 3.0;
}
let near = if cut == 2 { 1e-6 } else { 4.0 * tol * (h[3] * h[3] - h[0] * h[0]) };
expect(body, #{ volume: [v, near] });
show(body);

if top > 0.0 || bot > 0.0 {
    let out = body;
    if top > 0.0 {
        out = round(out, in_plane(out, [0.0, 0.0, z[3]], up), top);
        expect(out, #{ check: "clean" });
    }
    if bot > 0.0 {
        out = round(out, in_plane(out, [0.0, 0.0, 0.0], up), bot);
        expect(out, #{ check: "clean" });
    }
    show(out);
}

sweep("rise", #{ rise: [0.05, 0.1, 0.2, 0.5, 0.9, 1.1, 2.0, 5.0], rails: [3.0, 4.0], wires: ["pieces", "nurbs"] });
sweep("rails", #{ rails: [1.0, 2.0, 3.0, 4.0], rise: [0.5, 5.0], down: ["off", "on"] });
sweep("rims", #{ top: [0.0, 0.5, 1.0], bot: [0.0, 1.0, 2.0], rise: [5.0, 12.0] });

gate(#{});
gate(#{ rise: 0.9 });
gate(#{ rise: 0.1 });                                 // both rims run smooth
gate(#{ rise: 0.2 });                                 // the first alone
gate(#{ rise: 5.0 });
gate(#{ down: "on" });
gate(#{ wires: "nurbs" });
gate(#{ wires: "nurbs", rise: 5.0 });
gate(#{ rise: 5.0, top: 0.5, bot: 1.0 });            // both rims rounded (PF8142)
