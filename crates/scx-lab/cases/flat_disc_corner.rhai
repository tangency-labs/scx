// Written for solidcorex. Apache-2.0.
// Row PF6565 (t2 review 1221zzYV): a set-back corner beside a cylinder, and where the cylinder
// was drawn from.
//
// A disc (radius R, thickness h) with a flat at x = c. The flat's two uprights, its top edge and
// the top's rim are rounded with one radius r, and the two corners where the three meet are set
// back s along each edge and filled. The fill leaves an edge on the cylinder at each corner.
//
// The disc is cut from a cylinder that starts `drawn` below its bottom, never at it: with the
// cylinder's own bottom left on, `between(cyl, past)` would pick the flat's bottom edge as well.
// The solid before the round is the same for every `drawn`, so the rounded one must be too. solidcore's follows the
// cylinder's origin (docs/12 cylinder-spring-follows-its-origin): its edge there moves 0.03 mm for
// 100 mm and its volume by up to 0.13 mm3 a corner, 2334.004770101 with the
// origin at the middle height of the corners' edges (z 8). The kernel's own test (scx-blend curved_setback
// a_set_back_corner_does_not_follow_its_cylinder_s_origin) compares the drawings of one body.
//
// The patch is a free shape (row PF8801): scx's has one degree at every setback, solidcore's the
// least it certifies. So a clean body smooth all round the corner is expected, no volume.

describe("flat_disc_corner", "Disc with a flat, its rim, the flat's top edge and both uprights rounded, the two corners set back");

let R     = param("R", 10.0, #{ min: 5.0, max: 40.0, unit: "mm" });
let h     = param("h", 10.0, #{ min: 5.0, max: 40.0, unit: "mm" });
let c     = param("c", 4.0, #{ min: -4.0, max: 4.0, unit: "mm" });
let r     = param("r", 1.0, #{ min: 0.1, max: 3.0, unit: "mm" });
let s     = param("s", 3.0, #{ min: 0.5, max: 6.0, unit: "mm" });
let drawn = param("drawn", 1.0, #{ min: 1.0, max: 1000.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round"]);

let up    = [0.0, 0.0, 1.0];
let cyl   = cylinder(frame([0.0, 0.0, -drawn], up), R, drawn + h + 1.0);
let above = box(frame([-2.0 * R, -2.0 * R, h], up), 4.0 * R, 4.0 * R, 2.0);
let past  = box(frame([c, -2.0 * R, -1.0], up), 2.0 * R, 4.0 * R, h + 3.0);
let tall  = subtract(cyl, above);
let below = box(frame([-2.0 * R, -2.0 * R, -drawn - 1.0], up), 4.0 * R, 4.0 * R, drawn + 1.0);
let disc  = subtract(tall, below);
let body  = subtract(disc, past);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let edges = [between(cyl, past), between(cyl, above), between(above, past)];
    let out = round(body, edges, r, #{ setback: s });
    let at = [c, sqrt(R * R - c * c), h];
    expect(out, #{ check: "clean", smooth: #{ near: at, within: s + r, angle: 0.5 } });
    show(out);
}

sweep("grid", #{ c: [-4.0, 0.0, 2.0, 4.0], r: [0.5, 1.0, 2.0], s: [2.0, 3.0, 4.0] });
sweep("drawn", #{ drawn: [1.0, 10.0, 100.0, 1000.0] });

gate(#{ blend: "none" });
gate(#{ });
gate(#{ drawn: 100.0 });
gate(#{ c: -4.0 });
gate(#{ r: 2.0, s: 4.0 });
